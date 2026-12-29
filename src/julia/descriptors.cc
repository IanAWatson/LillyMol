#include "julia/descriptors.h"

#include <memory>
#include <string>
#include <vector>

#include "jlcxx/array.hpp"
#include "Molecule_Lib/molecule.h"
#include "Molecule_Tools/iwdescr_lib.h"

namespace {
class Calculator {
 private:
  IWDescr _engine;
  bool _ready;
  std::vector<int> _columns;
  std::vector<float> _scratch;
  int64_t _error_row = 0;

  bool Compute(Molecule& molecule, bool preserve) {
    if (molecule.empty()) return false;
    if (preserve) {
      Molecule copy(molecule);
      return _engine.Process(copy, _scratch.data());
    }
    return _engine.Process(molecule, _scratch.data());
  }

 public:
  explicit Calculator(jlcxx::ArrayRef<const char*> groups) {
    std::vector<std::string> directives;
    for (const char* group : groups) directives.emplace_back(group);
    _ready = _engine.InitialiseGroups(directives);
    if (_ready) {
      for (int i = 0; i < _engine.number_descriptors(); ++i) {
        if (_engine.descriptor_active(i)) _columns.push_back(i);
      }
      _scratch.resize(_engine.number_descriptors());
    }
  }
  bool Ready() const { return _ready; }
  size_t Size() const { return _columns.size(); }
  int64_t ErrorRow() const { return _error_row; }

  jl_value_t* Names() const {
    jl_value_t* type = nullptr;
    jl_value_t* output = nullptr;
    JL_GC_PUSH2(&type, &output);
    type = jl_apply_array_type(reinterpret_cast<jl_value_t*>(jl_string_type), 1);
    auto* array = jl_alloc_array_1d(type, _columns.size());
    output = reinterpret_cast<jl_value_t*>(array);
    for (size_t i = 0; i < _columns.size(); ++i) {
      const IWString& name = _engine.descriptor_name(_columns[i]);
      jl_array_ptr_set(array, i, jl_pchar_to_string(name.rawchars(), name.length()));
    }
    JL_GC_POP();
    return output;
  }

  jl_value_t* One(Molecule& molecule, bool preserve) {
    _error_row = 0;
    if (!_ready || !Compute(molecule, preserve)) {
      _error_row = 1;
      return jl_nothing;
    }
    jlcxx::Array<float> output(_columns.size());
    auto* data = jlcxx::jlcxx_array_data<float>(output.wrapped());
    for (size_t j = 0; j < _columns.size(); ++j) data[j] = _scratch[_columns[j]];
    return reinterpret_cast<jl_value_t*>(output.wrapped());
  }

  jl_value_t* Many(jl_value_t* molecules, bool preserve) {
    _error_row = 0;
    if (!_ready || !jl_is_array(molecules)) return jl_nothing;
    auto* input = reinterpret_cast<jl_array_t*>(molecules);
    if (jl_array_ndims(input) != 1) return jl_nothing;
    const size_t rows = jl_array_len(input);
    jl_value_t* type = nullptr;
    jl_value_t* output = nullptr;
    JL_GC_PUSH2(&type, &output);
    type = jl_apply_array_type(reinterpret_cast<jl_value_t*>(jl_float32_type), 2);
    auto* array = jl_alloc_array_2d(type, rows, _columns.size());
    output = reinterpret_cast<jl_value_t*>(array);
    auto* data = jlcxx::jlcxx_array_data<float>(array);
    for (size_t i = 0; i < rows; ++i) {
      Molecule& molecule = jlcxx::unbox<Molecule&>(jl_array_ptr_ref(input, i));
      if (!Compute(molecule, preserve)) {
        _error_row = i + 1;
        output = jl_nothing;
        break;
      }
      // Julia matrices are column-major: molecules occupy rows, features columns.
      for (size_t j = 0; j < _columns.size(); ++j) {
        data[i + j * rows] = _scratch[_columns[j]];
      }
    }
    JL_GC_POP();
    return output;
  }
};
}  // namespace

void BindJuliaDescriptors(jlcxx::Module& mod) {
  mod.add_type<Calculator>("_NativeDescriptorCalculator").constructor<jlcxx::ArrayRef<const char*>>();
  mod.method("_descriptor_ready", [](const Calculator& c) { return c.Ready(); });
  mod.method("_descriptor_count", [](const Calculator& c) { return c.Size(); });
  mod.method("_descriptor_error_row", [](const Calculator& c) { return c.ErrorRow(); });
  mod.method("_descriptor_names", [](const Calculator& c) { return c.Names(); });
  mod.method("_descriptor_one", [](Calculator& c, Molecule& m, bool preserve) { return c.One(m, preserve); });
  mod.method("_descriptor_many", [](Calculator& c, jl_value_t* mols, bool preserve) { return c.Many(mols, preserve); });
}
