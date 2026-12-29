#include "julia/fingerprints.h"

#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "jlcxx/array.hpp"
#include "Molecule_Lib/molecule.h"
#include "Utilities/GFP_Tools/gfp_context.h"

namespace {
struct Settings {
  std::shared_ptr<gfp_context::GFPContext> context = std::make_shared<gfp_context::GFPContext>();
  std::string protocol;
};
struct Fingerprint {
  std::shared_ptr<Settings> settings;
  gfp_context::GFPFingerprint value;
  explicit Fingerprint(std::shared_ptr<Settings> s) : settings(std::move(s)) {}
};
struct Collection {
  std::shared_ptr<Settings> settings;
  gfp_context::GFPList values;
  explicit Collection(std::shared_ptr<Settings> s)
      : settings(std::move(s)), values(settings->context) {}
};

class Generator {
 private:
  std::shared_ptr<Settings> _settings = std::make_shared<Settings>();
  bool _ready = false;
  int64_t _error_row = 0;

 public:
  Generator(int kind, int radius, const std::string& atom_type, int width,
            bool preprocess, bool hydrogens) {
    if (kind == 1) {
      _ready = _settings->context->BuildStandard(preprocess);
      _settings->protocol = "standard";
    } else {
      auto spec = kind == 2 ? gfp_context::GFPGeneratorSpec::ECFingerprint(radius, IWString(atom_type)) :
                              gfp_context::GFPGeneratorSpec::FormulaFingerprint(hydrogens);
      spec.set_fixed_width(width);
      _ready = _settings->context->BuildFromSpecs({spec}, preprocess);
      _settings->protocol = spec.Repr();
    }
    // Context component tags do not encode preprocessing. Keep that policy in
    // compatibility checks too, so different preparation protocols cannot mix.
    _settings->protocol += preprocess ? ":preprocess=1" : ":preprocess=0";
  }
  bool Ready() const { return _ready; }
  int64_t ErrorRow() const { return _error_row; }

  jl_value_t* One(Molecule& molecule) {
    _error_row = 0;
    if (!_ready || molecule.empty()) {
      _error_row = 1;
      return jl_nothing;
    }
    auto result = std::make_unique<Fingerprint>(_settings);
    if (!_settings->context->Fingerprint(molecule, result->value)) {
      _error_row = 1;
      return jl_nothing;
    }
    return jlcxx::julia_owned(result.release()).value;
  }

  jl_value_t* Many(jl_value_t* molecules) {
    _error_row = 0;
    if (!_ready || !jl_is_array(molecules)) return jl_nothing;
    auto* input = reinterpret_cast<jl_array_t*>(molecules);
    if (jl_array_ndims(input) != 1 || jl_array_len(input) > std::numeric_limits<int>::max()) return jl_nothing;
    auto result = std::make_unique<Collection>(_settings);
    result->values.Reserve(jl_array_len(input));
    for (size_t i = 0; i < jl_array_len(input); ++i) {
      Molecule& molecule = jlcxx::unbox<Molecule&>(jl_array_ptr_ref(input, i));
      if (molecule.empty() || !result->values.Add(molecule, false)) {
        _error_row = i + 1;
        return jl_nothing;
      }
    }
    return jlcxx::julia_owned(result.release()).value;
  }
};

bool Compatible(const Settings& a, const Settings& b) {
  return a.protocol == b.protocol && a.context->context_hash() == b.context->context_hash();
}

float Distance(const Fingerprint& a, const Fingerprint& b) {
  if (!Compatible(*a.settings, *b.settings)) return std::numeric_limits<float>::quiet_NaN();
  return a.settings->context->Distance(a.value, b.value);
}
float RowDistance(const Collection& collection, int i, int j) {
  if (i < 0 || j < 0 || i >= collection.values.size() || j >= collection.values.size()) {
    return std::numeric_limits<float>::quiet_NaN();
  }
  return collection.values.Distance(i, j);
}

jl_value_t* Distances(const Fingerprint& query, const Collection& collection) {
  if (!Compatible(*query.settings, *collection.settings)) return jl_nothing;
  jlcxx::Array<float> output(collection.values.size());
  auto* data = jlcxx::jlcxx_array_data<float>(output.wrapped());
  for (int i = 0; i < collection.values.size(); ++i) data[i] = collection.values.Distance(query.value, i);
  return reinterpret_cast<jl_value_t*>(output.wrapped());
}
jl_value_t* RowDistances(const Collection& collection, int query) {
  if (query < 0 || query >= collection.values.size()) return jl_nothing;
  jlcxx::Array<float> output(collection.values.size());
  auto* data = jlcxx::jlcxx_array_data<float>(output.wrapped());
  for (int i = 0; i < collection.values.size(); ++i) data[i] = collection.values.Distance(query, i);
  return reinterpret_cast<jl_value_t*>(output.wrapped());
}

jl_value_t* Neighbours(const std::vector<gfp_context::NearestNeighbour>& neighbours) {
  jl_value_t* indices = nullptr;
  jl_value_t* distances = nullptr;
  jl_value_t* type = nullptr;
  jl_value_t* output = nullptr;
  JL_GC_PUSH4(&indices, &distances, &type, &output);
  type = jl_apply_array_type(reinterpret_cast<jl_value_t*>(jl_long_type), 1);
  auto* index_array = jl_alloc_array_1d(type, neighbours.size());
  indices = reinterpret_cast<jl_value_t*>(index_array);
  type = jl_apply_array_type(reinterpret_cast<jl_value_t*>(jl_float32_type), 1);
  auto* distance_array = jl_alloc_array_1d(type, neighbours.size());
  distances = reinterpret_cast<jl_value_t*>(distance_array);
  auto* rows = jlcxx::jlcxx_array_data<intptr_t>(index_array);
  auto* values = jlcxx::jlcxx_array_data<float>(distance_array);
  for (size_t i = 0; i < neighbours.size(); ++i) {
    rows[i] = neighbours[i].index + 1;  // Julia collection positions are one-based.
    values[i] = neighbours[i].distance;
  }
  jl_value_t* types[] = {jl_typeof(indices), jl_typeof(distances)};
  type = reinterpret_cast<jl_value_t*>(jl_apply_tuple_type_v(types, 2));
  jl_value_t* fields[] = {indices, distances};
  output = jl_new_structv(reinterpret_cast<jl_datatype_t*>(type), fields, 2);
  JL_GC_POP();
  return output;
}

jl_value_t* Nearest(const Fingerprint& query, const Collection& collection, int k) {
  if (!Compatible(*query.settings, *collection.settings)) return jl_nothing;
  return Neighbours(collection.values.NearestNeighbours(query.value, k));
}
jl_value_t* RowNearest(const Collection& collection, int query, int k) {
  return Neighbours(collection.values.NearestNeighbours(query, k));
}
}  // namespace

void BindJuliaFingerprints(jlcxx::Module& mod) {
  mod.add_type<Generator>("_NativeFingerprintGenerator")
      .constructor<int, int, const std::string&, int, bool, bool>();
  mod.add_type<Fingerprint>("_NativeFingerprint");
  mod.add_type<Collection>("_NativeFingerprintCollection");
  mod.method("_fingerprint_ready", [](const Generator& g) { return g.Ready(); });
  mod.method("_fingerprint_error_row", [](const Generator& g) { return g.ErrorRow(); });
  mod.method("_fingerprint_one", [](Generator& g, Molecule& m) { return g.One(m); });
  mod.method("_fingerprint_many", [](Generator& g, jl_value_t* m) { return g.Many(m); });
  mod.method("_fingerprint_size", [](const Collection& c) { return c.values.size(); });
  mod.method("_fingerprint_distance", &Distance);
  mod.method("_fingerprint_row_distance", &RowDistance);
  mod.method("_fingerprint_distances", &Distances);
  mod.method("_fingerprint_row_distances", &RowDistances);
  mod.method("_fingerprint_nearest", &Nearest);
  mod.method("_fingerprint_row_nearest", &RowNearest);
}
