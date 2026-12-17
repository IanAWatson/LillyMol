#ifndef MOLECULE_TOOLS_BDB_SUBSTITUENT_IDENTIFICATION_LIB_H_
#define MOLECULE_TOOLS_BDB_SUBSTITUENT_IDENTIFICATION_LIB_H_

#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "Molecule_Lib/molecule.h"

struct SubstituentReplacement {
  Molecule molecule;
  std::string smiles;
  std::string name;
  std::string donor;
  uint32_t radius = 0;
  uint32_t examples = 0;
  std::string fragment_lost;
  std::string fragment_added;
  std::string context_smarts;
};

// References are valid only for the duration of the callback. Unlike the normal
// generation API, this reports distinct explanations even for identical products.
struct SubstituentReplacementEvent {
  Molecule& molecule;
  uint32_t radius;
  uint32_t bit;
  std::string fragment_lost;
  std::string fragment_added;
  std::string context_smarts;
};
using SubstituentReplacementCallback =
    std::function<void(const SubstituentReplacementEvent&)>;

struct SubstituentAnalysisGeneration {
  uint32_t generated = 0;
  // Conservative: true if the cap was reached, even if no further products exist.
  bool limit_reached = false;
};

// A directed replacement in one fixed-radius context. Fragment SMILES retain
// isotope 1 on their attachment atom; H denotes implicit hydrogen.
struct ContextualTransformation {
  uint32_t id;
  uint32_t bit;
  std::string from_fragment;
  std::string to_fragment;
};
struct ContextualProduct {
  Molecule& molecule;  // Valid only during the callback.
  uint32_t transformation_id;
};
using ContextualProductCallback = std::function<void(const ContextualProduct&)>;

class SubstituentIdentification;

class SubstituentIdentificationLookup {
 public:
  SubstituentIdentificationLookup();
  ~SubstituentIdentificationLookup();

  SubstituentIdentificationLookup(const SubstituentIdentificationLookup&) = delete;
  SubstituentIdentificationLookup& operator=(const SubstituentIdentificationLookup&) = delete;

  bool AddDatabase(const std::string& dbname);
  // Optional donor bit-to-SMARTS database, opened read-only.
  bool OpenContextSmartsDatabase(const std::string& dbname);
  void close();
  // Select exactly one radius, after opening the database. No smaller-radius fallback.
  bool SetExactRadius(int radius);
  bool SetAtomTyping(const std::string& specification);
  // Database-independent generation using saved, directed context rules. Prepare
  // after setting atom typing/aromaticity. A parent must be connected, preprocessed
  // and non-isotopic. Each callback product has exactly one change; duplicates
  // and alternative explanations are deliberately left to the caller.
  bool SetContextualTransformations(int radius,
                                   const std::vector<ContextualTransformation>& rules);
  int GenerateContextualProducts(const Molecule& parent,
                                 const ContextualProductCallback& callback);
  // Streaming analysis: no product-level deduplication or donor-name exclusion.
  // The callback must not retain or modify the product molecule.
  int AnalyseReplacements(Molecule& m, const SubstituentReplacementCallback& callback,
                          SubstituentAnalysisGeneration& statistics);
  bool AddQueryFromSmarts(const std::string& smarts);
  void set_default_new_molecule_starting_points(int s);
  void set_min_shell_radius(int s);
  void set_only_produce_molecules_at_biggest_radius(int s);
  void set_break_molecule_at_first_two_matched_atoms(int s);
  void set_matched_atoms_to_process(int s);
  void set_min_substituent_size(int s);
  void set_max_substituent_size(int s);
  // Compare completed products with the original parent, including ring,
  // aromatic and hydrogen-bearing atom categories. Unset by default.
  void set_max_formula_difference(uint32_t s);
  void set_max_atoms_in_product(int s);
  void set_min_examples_needed_for_addition(uint32_t s);
  void set_max_molecules_per_input_molecule(uint32_t s);
  void set_remove_isotopes_from_product(int s);
  void set_write_fragments_added(int s);

  int GenerateReplacements(Molecule& m, std::vector<SubstituentReplacement>& results);
  std::vector<SubstituentReplacement> GenerateReplacements(Molecule& m);

 private:
  std::unique_ptr<SubstituentIdentification> _impl;
};

int SubstituentIdentificationMain(int argc, char** argv);

#endif  // MOLECULE_TOOLS_BDB_SUBSTITUENT_IDENTIFICATION_LIB_H_
