#include "julia/reactions.h"

#include <memory>
#include <string>
#include <vector>

#include "google/protobuf/text_format.h"
#include "jlcxx/array.hpp"
#include "Foundational/iwmisc/proto_support.h"
#include "Foundational/iwstring/iw_stl_hash_set.h"
#include "Molecule_Lib/iwreaction.h"

namespace {
// Supplied reagents are copies owned by the reaction, only for this call.
// The native removal method preserves the definition's fixed reagents.
class ReagentCleanup {
 private:
  IWReaction& _reaction;
 public:
  explicit ReagentCleanup(IWReaction& reaction) : _reaction(reaction) {}
  ~ReagentCleanup() { _reaction.remove_all_reagents(); }
  ReagentCleanup(const ReagentCleanup&) = delete;
  ReagentCleanup& operator=(const ReagentCleanup&) = delete;
};

class Reaction {
 private:
  std::unique_ptr<IWReaction> _reaction;
  // BuildProto does not serialize every native reaction directive. Retain the
  // accepted definition so exporting cannot silently lose stereochemistry.
  std::unique_ptr<ReactionProto::Reaction> _definition;
  int _unique;  // -1 preserves the definition's setting.
  int _max_matches = 0;  // Zero means no explicit override.
  int _one_per_start = -1;
  int _repair_kekule = -1;
  int _reachable = -1;
  std::string _error;
  int64_t _error_row = 0;

  bool _invalid_embedding = false;
  bool _argument_error = false;

  void ApplyOverrides(IWReaction& reaction, ReactionProto::Reaction& definition) const {
    // Matching policies remain separate from the exportable definition, just
    // like the constructor's unique_embeddings option. Chemistry flags are
    // supported directly by the proto and must reflect explicit setters.
    if (_unique >= 0) reaction.set_find_unique_embeddings_only(_unique);
    if (_max_matches > 0) reaction.set_max_matches_to_find(_max_matches);
    if (_one_per_start >= 0) reaction.set_one_embedding_per_start_atom(_one_per_start);
    if (_repair_kekule >= 0) {
      reaction.set_find_kekule_forms_for_bad_valence(_repair_kekule);
      definition.set_find_kekule_forms_for_bad_valence(_repair_kekule);
    }
    if (_reachable >= 0) {
      reaction.set_reachable_product_semantics(_reachable);
      definition.set_reachable_product_semantics(_reachable);
    }
  }

  // 1: ready; 0: no admitted reagent match; -1: invalid call.
  int Attach(jl_value_t* reagents) {
    if (!jl_is_array(reagents)) {
      _argument_error = true;
      _error = "Reagents must be an array";
      return -1;
    }
    auto* input = reinterpret_cast<jl_array_t*>(reagents);
    if (jl_array_ndims(input) != 1 || jl_array_len(input) != static_cast<size_t>(Required())) {
      _argument_error = true;
      _error = "Wrong number of external sidechain reagents";
      return -1;
    }
    size_t row = 0;
    for (int i = 0; i < _reaction->number_sidechains(); ++i) {
      if (_reaction->sidechain(i)->has_fixed_reagent()) continue;
      Molecule& molecule = jlcxx::unbox<Molecule&>(jl_array_ptr_ref(input, row++));
      if (molecule.empty()) {
        _argument_error = true;
        _error = "Supplied reagent molecule is empty";
        return -1;
      }
      Sidechain_Match_Conditions smc;
      if (_definition->sidechain(i).has_match_conditions()) {
        smc.ConstructFromProto(_definition->sidechain(i).match_conditions());
      }
      // Enumerate admitted matches; do not silently choose the first one.
      smc.set_make_new_reagent_for_each_hit(1);
      smc.set_ignore_not_reacting(0);
      smc.set_issue_sidechain_no_match_warnings(0);
      if (!_reaction->add_sidechain_reagent(i, molecule, smc) ||
          _reaction->sidechain(i)->number_reagents() == 0) return 0;
    }
    return 1;
  }

  bool GenerateAt(Molecule& molecule, const Set_of_Atoms& embedding,
                  bool deduplicate, IWString_STL_Hash_Set& seen,
                  std::vector<std::unique_ptr<Molecule>>& products, int limit) {
    if (limit == 0) return true;
    // Every product starts from the original scaffold, never a prior product.
    Reaction_Iterator iter;
    if (_reaction->number_sidechains() > 0) iter.initialise(*_reaction);
    do {
      auto product = std::make_unique<Molecule>();
      const int ok = _reaction->number_sidechains() > 0 ?
          _reaction->perform_reaction(&molecule, &embedding, iter, *product) :
          _reaction->perform_reaction(&molecule, &embedding, *product);
      if (!ok) return false;
      bool keep = true;
      if (deduplicate) {
        keep = seen.insert(product->unique_smiles()).second;
        // unique_smiles shares the ordinary SMILES cache and omits atom maps.
        product->invalidate_smiles();
      }
      if (keep) products.push_back(std::move(product));
      if (limit >= 0 && products.size() >= static_cast<size_t>(limit)) return true;
      if (_reaction->number_sidechains() == 0) break;
      iter++;
    } while (iter.active());
    return true;
  }

  bool Generate(Molecule& molecule, bool deduplicate,
                std::vector<std::unique_ptr<Molecule>>& products, int limit) {
    if (!_reaction || molecule.empty()) {
      _error = "Reaction is not initialised or input molecule is empty";
      return false;
    }
    if (limit == 0) return true;
    Substructure_Results matches;
    if (!_reaction->substructure_search(molecule, matches)) return true;
    IWString_STL_Hash_Set seen;
    for (uint32_t i = 0; i < matches.number_embeddings(); ++i) {
      if (limit >= 0 && products.size() >= static_cast<size_t>(limit)) break;
      if (!GenerateAt(molecule, *matches.embedding(i), deduplicate, seen, products, limit)) {
        _error = "Native reaction failed at embedding " + std::to_string(i + 1);
        return false;
      }
    }
    return true;
  }

  static jl_value_t* Box(std::vector<std::unique_ptr<Molecule>>& products) {
    jl_value_t* output = nullptr;
    jl_value_t* boxed = nullptr;
    jl_value_t* type = nullptr;
    JL_GC_PUSH3(&output, &boxed, &type);
    type = jl_apply_array_type(reinterpret_cast<jl_value_t*>(jlcxx::julia_type<Molecule>()), 1);
    auto* array = jl_alloc_array_1d(type, products.size());
    output = reinterpret_cast<jl_value_t*>(array);
    for (size_t i = 0; i < products.size(); ++i) {
      boxed = jlcxx::julia_owned(products[i].release()).value;
      jl_array_ptr_set(array, i, boxed);
    }
    JL_GC_POP();
    return output;
  }

 public:
  explicit Reaction(int unique) : _unique(unique) {}
  const std::string& Error() const { return _error; }
  int64_t ErrorRow() const { return _error_row; }
  std::string Name() const { return _reaction ? _reaction->comment().AsString() : ""; }

  void Unique(bool enabled) {
    _unique = enabled;
    _reaction->set_find_unique_embeddings_only(enabled);
  }
  void MaxMatches(int count) {
    _max_matches = count;
    _reaction->set_max_matches_to_find(count);
  }
  void OnePerStart(bool enabled) {
    _one_per_start = enabled;
    _reaction->set_one_embedding_per_start_atom(enabled);
  }
  void RepairKekule(bool enabled) {
    _repair_kekule = enabled;
    _reaction->set_find_kekule_forms_for_bad_valence(enabled);
    _definition->set_find_kekule_forms_for_bad_valence(enabled);
  }
  void Reachable(bool enabled) {
    _reachable = enabled;
    _reaction->set_reachable_product_semantics(enabled);
    _definition->set_reachable_product_semantics(enabled);
  }
  bool Reachable() const { return _reaction->reachable_product_semantics(); }

  int Sidechains() const { return _reaction->number_sidechains(); }
  int Required() const { return _reaction->number_sidechains_requiring_reagents(); }

  bool ArgumentError() const { return _argument_error; }

  bool InvalidEmbedding() const { return _invalid_embedding; }

  int Search(Molecule& molecule, Substructure_Results& results) {
    results.reset();
    if (!_reaction || molecule.empty()) return 0;
    return _reaction->substructure_search(molecule, results);
  }

  jl_value_t* Selected(Molecule& molecule, jlcxx::ArrayRef<int32_t> selected,
                       bool deduplicate, jl_value_t* reagents, int limit) {
    _error.clear();
    _error_row = 0;
    _argument_error = false;
    _invalid_embedding = false;
    Substructure_Results matches;
    const Set_of_Atoms* match = nullptr;
    if (Search(molecule, matches) > 0) {
      for (uint32_t i = 0; i < matches.number_embeddings(); ++i) {
        const Set_of_Atoms& candidate = *matches.embedding(i);
        if (candidate.size() != selected.size()) continue;
        bool same = true;
        for (int j = 0; j < candidate.number_elements(); ++j) {
          if (candidate[j] != selected[j]) {
            same = false;
            break;
          }
        }
        if (same) {
          match = &candidate;
          break;
        }
      }
    }
    if (!match) {
      _invalid_embedding = true;
      _error = "Embedding is not a current scaffold match for this reaction and molecule";
      return jl_nothing;
    }
    ReagentCleanup cleanup(*_reaction);
    const int ready = Attach(reagents);
    if (ready < 0) return jl_nothing;
    IWString_STL_Hash_Set seen;
    std::vector<std::unique_ptr<Molecule>> products;
    if (ready > 0 && !GenerateAt(molecule, *match, deduplicate, seen, products, limit)) {
      _error = "Native reaction failed at the selected embedding";
      return jl_nothing;
    }
    return Box(products);
  }

  bool Read(const std::string& filename) {
    _error.clear();
    IWString fname(filename);
    auto proto = iwmisc::ReadTextProtoCommentsOK<ReactionProto::Reaction>(fname);
    if (!proto) {
      _error = "Cannot read reaction textproto: " + filename;
      return false;
    }
    return Initialise(std::move(*proto), fname);
  }

  bool BuildFromText(const std::string& text, const std::string& filename) {
    _error.clear();
    ReactionProto::Reaction proto;
    if (!google::protobuf::TextFormat::ParseFromString(text, &proto)) {
      _error = "Cannot parse reaction textproto";
      return false;
    }
    return Initialise(std::move(proto), IWString(filename));
  }

  bool BuildSmirks(const std::string& text) {
    _error.clear();
    const size_t separator = text.find(">>");
    if (separator == std::string::npos || separator == 0 || separator + 2 >= text.size() ||
        text.find_first_not_of(" \t\n\r", 0) >= separator ||
        text.find_first_not_of(" \t\n\r", separator + 2) == std::string::npos ||
        text.find('\0') != std::string::npos || text.starts_with("F:")) {
      _error = "SMIRKS must be inline reactants>>products with nonempty sides";
      return false;
    }
    auto candidate = std::make_unique<IWReaction>();
    const_IWSubstring smirks(text.data(), text.size());
    if (!candidate->construct_from_smirks(smirks)) {
      _error = "Cannot construct reaction from SMIRKS";
      return false;
    }
    auto definition = std::make_unique<ReactionProto::Reaction>();
    if (!candidate->BuildProto(*definition)) {
      _error = "Cannot export the SMIRKS-derived reaction definition";
      return false;
    }
    ApplyOverrides(*candidate, *definition);
    _reaction.swap(candidate);
    _definition.swap(definition);
    return true;
  }

  int InPlace(Molecule& molecule, jl_value_t* reagents) {
    _error.clear();
    _argument_error = false;
    if (molecule.empty()) {
      _argument_error = true;
      _error = "Input molecule is empty";
      return -1;
    }
    ReagentCleanup cleanup(*_reaction);
    const int ready = Attach(reagents);
    if (ready <= 0) return ready;
    for (const auto* sidechain : _reaction->sidechains()) {
      if (sidechain->number_reagents() != 1) {
        _argument_error = true;
        _error = "In-place application requires exactly one prepared reagent embedding per sidechain";
        return -1;
      }
    }
    return _reaction->in_place_transformations(molecule);
  }

  jl_value_t* ToTextProto() {
    _error.clear();
    std::string text;
    if (!_definition || !google::protobuf::TextFormat::PrintToString(*_definition, &text)) {
      _error = "Cannot export reaction definition";
      return jl_nothing;
    }
    return jl_pchar_to_string(text.data(), text.size());
  }

 private:
  bool Initialise(ReactionProto::Reaction&& proto, const IWString& filename) {
    if (!proto.has_scaffold() ||
        (proto.scaffold().smarts_size() == 0 && proto.scaffold().query_size() == 0 &&
         proto.scaffold().query_file_size() == 0)) {
      _error = "Reaction must specify a scaffold query";
      return false;
    }
    for (const auto& sidechain : proto.sidechain()) {
      if (sidechain.reagent_size() == 0 && sidechain.smarts_size() == 0 &&
          sidechain.query_size() == 0 && sidechain.query_file_size() == 0) {
        _error = "External sidechain must specify a query";
        return false;
      }
    }
    auto candidate = std::make_unique<IWReaction>();
    Sidechain_Match_Conditions smc;
    if (!candidate->ConstructFromProto(proto, filename, smc)) {
      _error = "Cannot construct reaction: " + filename.AsString();
      return false;
    }
    for (int i = 0; i < candidate->number_sidechains(); ++i) {
      if (proto.sidechain(i).reagent_size() > 0 && candidate->sidechain(i)->number_reagents() == 0) {
        _error = "Reaction sidechain has no usable fixed reagent";
        return false;
      }
    }
    ApplyOverrides(*candidate, proto);
    auto definition = std::make_unique<ReactionProto::Reaction>(std::move(proto));
    _reaction.swap(candidate);
    _definition.swap(definition);
    return true;
  }

 public:

  jl_value_t* One(Molecule& molecule, bool deduplicate, jl_value_t* reagents, int limit) {
    _error.clear();
    _error_row = 0;
    _argument_error = false;
    if (molecule.empty()) {
      _error = "Input molecule is empty";
      return jl_nothing;
    }
    ReagentCleanup cleanup(*_reaction);
    const int ready = Attach(reagents);
    if (ready < 0) return jl_nothing;
    std::vector<std::unique_ptr<Molecule>> products;
    if (ready > 0 && !Generate(molecule, deduplicate, products, limit)) {
      _error_row = 1;
      return jl_nothing;
    }
    return Box(products);
  }

  jl_value_t* Many(jl_value_t* molecules, bool deduplicate, jl_value_t* reagents, int limit,
                   bool paired) {
    _error.clear();
    _error_row = 0;
    _argument_error = false;
    if (!jl_is_array(molecules)) return jl_nothing;
    auto* input = reinterpret_cast<jl_array_t*>(molecules);
    if (jl_array_ndims(input) != 1) return jl_nothing;
    ReagentCleanup cleanup(*_reaction);
    auto* sets = paired ? reinterpret_cast<jl_array_t*>(reagents) : nullptr;
    if (paired && (!jl_is_array(reagents) || jl_array_ndims(sets) != 1 ||
                   jl_array_len(sets) != jl_array_len(input))) {
      _error = "Paired reagent rows must match the number of scaffolds";
      return jl_nothing;
    }
    const int shared_ready = paired ? 1 : Attach(reagents);
    if (shared_ready < 0) return jl_nothing;
    jl_value_t* type = nullptr;
    jl_value_t* output = nullptr;
    jl_value_t* row = nullptr;
    JL_GC_PUSH3(&type, &output, &row);
    type = jl_apply_array_type(reinterpret_cast<jl_value_t*>(jlcxx::julia_type<Molecule>()), 1);
    type = jl_apply_array_type(type, 1);
    auto* array = jl_alloc_array_1d(type, jl_array_len(input));
    output = reinterpret_cast<jl_value_t*>(array);
    for (size_t i = 0; i < jl_array_len(input); ++i) {
      Molecule& molecule = jlcxx::unbox<Molecule&>(jl_array_ptr_ref(input, i));
      int ready = shared_ready;
      if (paired) {
        _reaction->remove_all_reagents();
        ready = Attach(jl_array_ptr_ref(sets, i));
      }
      std::vector<std::unique_ptr<Molecule>> products;
      if (ready < 0 || molecule.empty() || (ready > 0 && !Generate(molecule, deduplicate, products, limit))) {
        if (molecule.empty()) _error = "Input molecule is empty";
        _error_row = i + 1;
        output = jl_nothing;
        break;
      }
      if (paired) _reaction->remove_all_reagents();
      row = Box(products);
      jl_array_ptr_set(array, i, row);
    }
    JL_GC_POP();
    return output;
  }
};
}  // namespace

void BindJuliaReactions(jlcxx::Module& mod) {
  mod.add_type<Reaction>("_NativeReaction").constructor<int>();
  mod.method("_reaction_count", [](Reaction& r, Molecule& m) {
    Substructure_Results results;
    return r.Search(m, results);
  });
  mod.method("_reaction_search", [](Reaction& r, Molecule& m, Substructure_Results& results) {
    return r.Search(m, results);
  });
  mod.method("_reaction_selected", [](Reaction& r, Molecule& m, jlcxx::ArrayRef<int32_t> e, bool dedup, jl_value_t* reagents, int limit) {
    return r.Selected(m, e, dedup, reagents, limit);
  });
  mod.method("_reaction_invalid_embedding", [](const Reaction& r) { return r.InvalidEmbedding(); });
  mod.method("_reaction_unique", [](Reaction& r, bool v) { r.Unique(v); });
  mod.method("_reaction_max_matches", [](Reaction& r, int n) { r.MaxMatches(n); });
  mod.method("_reaction_one_per_start", [](Reaction& r, bool v) { r.OnePerStart(v); });
  mod.method("_reaction_repair_kekule", [](Reaction& r, bool v) { r.RepairKekule(v); });
  mod.method("_reaction_set_reachable", [](Reaction& r, bool v) { r.Reachable(v); });
  mod.method("_reaction_reachable", [](const Reaction& r) { return r.Reachable(); });
  mod.method("_reaction_argument_error", [](const Reaction& r) { return r.ArgumentError(); });
  mod.method("_reaction_build_smirks", [](Reaction& r, const std::string& t) { return r.BuildSmirks(t); });
  mod.method("_reaction_in_place", [](Reaction& r, Molecule& m, jl_value_t* reagents) {
    return r.InPlace(m, reagents);
  });
  mod.method("_reaction_read", [](Reaction& r, const std::string& f) { return r.Read(f); });
  mod.method("_reaction_build_text", [](Reaction& r, const std::string& t, const std::string& f) {
    return r.BuildFromText(t, f);
  });
  mod.method("_reaction_to_textproto", [](Reaction& r) { return r.ToTextProto(); });
  mod.method("_reaction_name", [](const Reaction& r) { return r.Name(); });
  mod.method("_reaction_error", [](const Reaction& r) { return r.Error(); });
  mod.method("_reaction_error_row", [](const Reaction& r) { return r.ErrorRow(); });
  mod.method("_reaction_sidechains", [](const Reaction& r) { return r.Sidechains(); });
  mod.method("_reaction_required", [](const Reaction& r) { return r.Required(); });
  mod.method("_reaction_one", [](Reaction& r, Molecule& m, bool dedup, jl_value_t* reagents, int limit) {
    return r.One(m, dedup, reagents, limit);
  });
  mod.method("_reaction_many", [](Reaction& r, jl_value_t* m, bool dedup, jl_value_t* reagents, int limit, bool paired) {
    return r.Many(m, dedup, reagents, limit, paired);
  });
}
