#ifndef MOLECULE_TOOLS_MAKE_THESE_MOLECULES_LIB_H_
#define MOLECULE_TOOLS_MAKE_THESE_MOLECULES_LIB_H_

#include <memory>
#include <vector>

#include "Foundational/iwstring/iwstring.h"

#include "Molecule_Lib/iwmtypes.h"
#include "Molecule_Lib/molecule.h"

class Chemical_Standardisation;

namespace make_these_molecules {

// Copied into the generator at construction. Cached reagent embeddings depend
// on these choices, so the generator does not expose mutable options.
class Options {
 private:
  bool _reduce_reagents_to_largest_fragment = false;
  bool _reduce_products_to_largest_fragment = false;
  bool _remove_product_isotopes = false;
  bool _take_first_match = false;
  bool _allow_nonmatching_reagents = false;
  IWString _component_separator = " + ";

 public:
  bool
  reduce_reagents_to_largest_fragment() const {
    return _reduce_reagents_to_largest_fragment;
  }

  void
  set_reduce_reagents_to_largest_fragment(bool s) {
    _reduce_reagents_to_largest_fragment = s;
  }

  bool
  reduce_products_to_largest_fragment() const {
    return _reduce_products_to_largest_fragment;
  }

  void
  set_reduce_products_to_largest_fragment(bool s) {
    _reduce_products_to_largest_fragment = s;
  }

  bool
  remove_product_isotopes() const {
    return _remove_product_isotopes;
  }

  void
  set_remove_product_isotopes(bool s) {
    _remove_product_isotopes = s;
  }

  bool
  take_first_match() const {
    return _take_first_match;
  }

  void
  set_take_first_match(bool s) {
    _take_first_match = s;
  }

  bool
  allow_nonmatching_reagents() const {
    return _allow_nonmatching_reagents;
  }

  void
  set_allow_nonmatching_reagents(bool s) {
    _allow_nonmatching_reagents = s;
  }

  const IWString&
  component_separator() const {
    return _component_separator;
  }

  void
  set_component_separator(const IWString& s) {
    _component_separator = s;
  }
};

enum class ReactionFormat { kLegacy, kTextProto };

enum class Status {
  kSuccess,
  kNotReady,
  kIncorrectReagentCount,
  kUnknownReagent,
  kReagentDoesNotMatch,
  kReactionFailed,
};

// No molecule is copied when this result is returned. Failed generation can
// leave partial intermediates internally, but never returns a partial product.
struct GenerationResult {
  Status _status = Status::kNotReady;
  std::unique_ptr<Molecule> _product;
  IWString _message;
};

// Owns reactions, reagent molecules, and cached embeddings. Repeated requests
// are independent; no product deduplication is performed. One generator must
// not be used concurrently: reaction sites temporarily borrow selected reagents.
// This class does not set global aromaticity, element or reaction-name options.
class Generator {
 private:
  class Impl;
  std::unique_ptr<Impl> _impl;

 public:
  explicit Generator(const Options& options = Options());
  ~Generator();
  Generator(const Generator&) = delete;
  Generator& operator=(const Generator&) = delete;

  // Optional: transfer ownership of a configured standardizer before loading
  // reagents. The default is no standardization. Rejects changes once ready.
  bool SetStandardisation(std::unique_ptr<Chemical_Standardisation> standardisation);

  // Read once. A failed read leaves the generator available for another attempt.
  // Library callers can use multi-sidechain reactions at any step; restrictions
  // imposed by CLI -s are deliberately handled by the CLI.
  bool ReadReactions(const std::vector<IWString>& filenames, ReactionFormat format);
  bool ReadReagents(const std::vector<IWString>& filenames,
                    FileType input_type = FILE_TYPE_INVALID);

  GenerationResult Make(const std::vector<IWString>& reagent_ids,
                        const IWString& name_stem = IWString());

  bool ready() const;
  int number_reactions() const;
  int number_sidechains(int reaction) const;
  // Includes scaffold set 0. Available as soon as reactions are loaded.
  int number_reagent_sets() const;
  // Returns -1 for an invalid index or before reagents have been loaded.
  int number_reagents(int reagent_set) const;
  // Setup diagnostics only; Make returns its diagnostic in GenerationResult.
  const IWString& last_error() const;
};

}  // namespace make_these_molecules

#endif  // MOLECULE_TOOLS_MAKE_THESE_MOLECULES_LIB_H_
