#include "julia/substructure.h"

#include <cstdint>
#include <memory>
#include <string>

#include "jlcxx/array.hpp"
#include "Molecule_Lib/molecule.h"
#include "Molecule_Lib/substructure.h"

namespace {

// Keep the previous valid query if parsing fails. No query objects are copied.
class Query {
 private:
  std::unique_ptr<Substructure_Query> _query;
  bool _override_unique = false;
  bool _unique = false;
  int _max_matches = 0;  // No override until explicitly requested.

 public:
  bool Ready() const { return _query != nullptr; }

  bool Build(const std::string& text, bool proto) {
    if (text.empty()) {
      return false;
    }
    auto candidate = std::make_unique<Substructure_Query>();
    const bool ok = proto ? candidate->ReadProto(IWString(text)) : candidate->CreateFromSmarts(text);
    if (!ok || candidate->number_elements() == 0) {
      return false;
    }
    if (_override_unique) {
      candidate->set_find_unique_embeddings_only(_unique);
    }
    if (_max_matches > 0) {
      candidate->set_max_matches_to_find(_max_matches);
    }
    _query.swap(candidate);
    return true;
  }

  void Unique(bool enabled) {
    _override_unique = true;
    _unique = enabled;
    if (_query) {
      _query->set_find_unique_embeddings_only(enabled);
    }
  }

  void MaxMatches(int count) {
    _max_matches = count;
    if (_query) {
      _query->set_max_matches_to_find(count);
    }
  }

  int Count(Molecule& molecule) {
    return _query ? _query->substructure_search(&molecule) : 0;
  }

  int Search(Molecule& molecule, Substructure_Results& results) {
    results.reset();
    return _query ? _query->substructure_search(molecule, results) : 0;
  }
};

jl_value_t* Embedding(const Substructure_Results& results, int index) {
  if (index < 0 || static_cast<uint32_t>(index) >= results.number_embeddings()) {
    return jl_nothing;
  }
  const Set_of_Atoms& embedding = *results.embedding(index);
  jlcxx::Array<intptr_t> result(embedding.number_elements());
  auto* data = jlcxx::jlcxx_array_data<intptr_t>(result.wrapped());
  for (int i = 0; i < embedding.number_elements(); ++i) {
    data[i] = embedding[i];  // Zero-based atom identifiers, unchanged.
  }
  return reinterpret_cast<jl_value_t*>(result.wrapped());
}

jl_value_t* Embeddings(const Substructure_Results& results) {
  jl_value_t* inner_type = nullptr;
  jl_value_t* outer_type = nullptr;
  jl_value_t* output = nullptr;
  JL_GC_PUSH3(&inner_type, &outer_type, &output);
  inner_type = jl_apply_array_type(reinterpret_cast<jl_value_t*>(jl_long_type), 1);
  outer_type = jl_apply_array_type(inner_type, 1);
  auto* array = jl_alloc_array_1d(outer_type, results.number_embeddings());
  output = reinterpret_cast<jl_value_t*>(array);
  for (uint32_t i = 0; i < results.number_embeddings(); ++i) {
    // No allocation between returning the new embedding and rooting it in array.
    jl_array_ptr_set(array, i, Embedding(results, i));
  }
  JL_GC_POP();
  return output;
}

}  // namespace

void BindJuliaSubstructure(jlcxx::Module& mod) {
  mod.add_type<Query>("_NativeQuery").constructor<>();
  mod.add_type<Substructure_Results>("_NativeResults").constructor<>();
  mod.method("_query_ready", [](const Query& query) { return query.Ready(); });
  mod.method("_query_build", [](Query& query, const std::string& text, bool proto) {
    return query.Build(text, proto);
  });
  mod.method("_query_unique", [](Query& query, bool enabled) { query.Unique(enabled); });
  mod.method("_query_max", [](Query& query, int count) { query.MaxMatches(count); });
  mod.method("_query_count", [](Query& query, Molecule& molecule) { return query.Count(molecule); });
  mod.method("_query_search", [](Query& query, Molecule& molecule, Substructure_Results& results) {
    return query.Search(molecule, results);
  });
  mod.method("_results_count", [](const Substructure_Results& results) {
    return results.number_embeddings();
  });
  mod.method("_results_hits", [](const Substructure_Results& results) { return results.hits_found(); });
  mod.method("_results_reset", [](Substructure_Results& results) { results.reset(); });
  mod.method("_results_embedding", &Embedding);
  mod.method("_results_embeddings", &Embeddings);
}
