//  Apply a set of reactions to input molecules.

#include <filesystem>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <optional>
#include <string>

#include "Foundational/iwmisc/misc.h"
#include "Foundational/cmdline/cmdline.h"
#include "Foundational/data_source/tfdatarecord.h"
#include "Foundational/iwmisc/proto_support.h"
#include "Foundational/iwstring/iw_stl_hash_set.h"
#include "Molecule_Lib/aromatic.h"
#include "Molecule_Lib/istream_and_type.h"
#include "Molecule_Lib/iwreaction.h"
#include "Molecule_Lib/molecule.h"
#include "Molecule_Lib/output.h"
#include "Molecule_Lib/rwsubstructure.h"
#include "Molecule_Lib/standardise.h"
#include "Molecule_Lib/substructure.h"
#include "Molecule_Lib/target.h"

#ifdef BUILD_BAZEL
#include "Molecule_Tools/multiple_reactions.pb.h"
#else
#include "multiple_reactions.pb.h"
#endif

namespace apply_multiple_reactions {

using std::cerr;
namespace fs = std::filesystem;

void
Usage(int rc)
{
// clang-format off
#if defined(GIT_HASH) && defined(TODAY)
  cerr << __FILE__ << " compiled " << TODAY << " git hash " << GIT_HASH << '\n';
#else
  cerr << __FILE__ << " compiled " << __DATE__ << " " << __TIME__ << '\n';
#endif
  // clang-format on
  // clang-format off
  cerr << R"(Apply a set of reactions. Reactions are applied separately, by default generating multiple products.
Only in place transformations are applied, so there can be no externally specified sidechains. Fixed reagents are OK.

 -C <fname>        textproto containing multiple_reactions.Options proto.
 -R <rxn>          specify one or more reactions.
 -R F:<fname>      reaction filenames, relative to this list; shell variables expanded.
                   Blank lines and lines starting with # are ignored.
 -R TFDATA:<fname> file containing serialised ReactionProto::Reaction protos.
 -G <rxn>          one or more old format reactions.
 -r <recursion>    number of recursive invocations (def 0).
 -z i              ignore molecules not matching any queries.
 -z w              write unchanged molecules not matching reactions (also implies -z i).
 -S <fname>        file name stem for output.
 -V <fname>        write products with bad valence to <fname>.
 -V drop           discard products with bad valence - no writing.
 -p                write starting molecule in addition to products.
 -b                repeatedly apply each reaction to its own copy; write the final product.
 -x .              apply all reactions to the starting molecule, generating 1 product. No recursion.
 -x rmat           force re-searching after every transformation in cumulative mode.
                   Atom removals/replacements automatically select re-searching with -x .
 -a                append reaction names to products.
 -g ...            chemical standardisation options.
 -i <type>         input file type (otherwise inferred from the filename).
 -q                do NOT warn about no substructure matches - useful with the `-z w` option.
 -J ...            other options, enter '-J help' for info.
 -c                remove chirality.
 -l                strip to largest fragment.
 -o <type>         specify output type(s).
 -v                verbose output.
)";

  ::exit(rc);
}

class MultipleReactions {
 private:

  int _verbose;

  int _molecules_read;

  int _reduce_to_largest_fragment;

  int _remove_chirality;

  resizable_array_p<IWReaction> _rxn;
  //  Keep track of how many times each reaction matches
  extending_resizable_array<int> _rxn_matched;

  //  We keep track of how many of the reactions match each molecule.
  extending_resizable_array<int> _reactions_matching;

  // A molecule may generate products if none of the reactions match,
  // or it it only produces duplicate products.
  int _molecules_not_generating_products;

  // By default, reactions are applied separately, generating a new
  // product for each reaction.
  // Alternatively, we can apply all reactions to the molecule, generating
  // just one product.
  int _apply_all_reactions;

  // By default, we use in_place_transformation for all reactions.
  // But if there are reactions that have multiple sidechains, we need
  // to do those reactions via an iterator
  int _perform_reactions_via_iterator;

  //  Used to keep identify duplicates.
  IW_STL_Hash_Set _seen;

  //  The number of duplicates we identify;
  int _duplicates_discarded;

  // If reading sidechains from a proto config file.
  Sidechain_Match_Conditions _smc;

  int _append_reaction_name_to_product;

  IWString _append_if_changed;

  // If any of our reactions contain atom removals, we need to re-do
  // the substructure search after every change.
  int _reaction_contains_atom_removals;

  // The first match to a reaction might mess up the molecule to the point
  // where matches found are no longer valid.
  int _re_search_each_scaffold_hit;

  Chemical_Standardisation _chemical_standardisation;

  // When a molecule does not match any of the reactions do we write a message
  // or not.
  int _warn_no_reaction_match;

  // We can optionally discard molecules with bad valences.
  int _discard_bad_valence;
  IWString _bad_valence_fname;
  IWString_and_File_Descriptor _stream_for_bad_valence;
  int _bad_valence_detected;

  //  private functions.

  // Reading old format reactions. Minimally supported.
  int ReadReactionOldFormat(IWString& fname);
  int ReadReactionOldFormat(iwstring_data_source& input, const IWString& fname);

  // Read proto forms.
  int ReadReaction(IWString& fname, const Sidechain_Match_Conditions& smc,
                   const IWString& containing_file = IWString());
  int ReadFileOfReactions(IWString& fname,
                          const Sidechain_Match_Conditions& smc);
  int ReadFileOfReactions(const IWString& fname, iwstring_data_source& input,
                          const Sidechain_Match_Conditions& smc);

  int ReadTfDataReactions(IWString& fname,
                          const Sidechain_Match_Conditions& smc);
  int ReadTfDataReactions(iw_tf_data_record::TFDataReader& input, const IWString& reaction_file,
                          const Sidechain_Match_Conditions& smc);

  int ReadProtoConfig(IWString& fname,
                          const Sidechain_Match_Conditions& smc);
  int ReadReaction(const multiple_reactions::ReactionAndSidechains& proto,
                   const IWString& config_file, const Sidechain_Match_Conditions& smc);

  int Process(Molecule& m, Molecule_to_Match& target, IWReaction& rxn,
              resizable_array_p<Molecule>& result);

  int Process(Molecule& m, const Set_of_Atoms& embedding, IWReaction& rxn,
              resizable_array_p<Molecule>& result);
  int ProcessReSearch(Molecule& m, IWReaction& rxn,
                      resizable_array_p<Molecule>& result);
  int ProcessAllReactionsApplied(Molecule& m, resizable_array_p<Molecule>& result);
  int ApplyRepeatedly(Molecule& m, IWReaction& rxn);
  int StoreProduct(std::unique_ptr<Molecule> product,
                   resizable_array_p<Molecule>& results, bool check_duplicates);

  int ViaIterator(Molecule& m, resizable_array_p<Molecule>& results);

  int IsDuplicate(Molecule& m);
  void MaybeAppendRxnName(const IWString& rxnname, Molecule& product);

 public:

  MultipleReactions();

  int Initialise(Command_Line& cl);

  int Preprocess(Molecule& m);

  // Negative: processing failed; zero: no queries matched; positive: number
  // of matching reactions, even when their products are duplicates or invalid.
  int Process(Molecule& m, resizable_array_p<Molecule>& result);

  void MaybeAppendChanged(Molecule& parent, Molecule& product) const;

  int Report(std::ostream& output) const;
  int CheckBadValenceOutput(const Command_Line& cl, const Molecule_Output_Object& output,
                            const IWString& stem) const;
  int OpenBadValenceOutput();
  int CloseBadValenceOutput();
};

MultipleReactions::MultipleReactions()
{
  _verbose = 0;
  _molecules_read = 0;
  _reduce_to_largest_fragment = 0;
  _remove_chirality = 0;
  _duplicates_discarded = 0;
  _molecules_not_generating_products = 0;
  _append_reaction_name_to_product = 0;
  _perform_reactions_via_iterator = 0;
  _apply_all_reactions = 0;
  _reaction_contains_atom_removals = 0;
  _discard_bad_valence = 0;
  _bad_valence_detected = 0;
  _re_search_each_scaffold_hit = 0;
  _warn_no_reaction_match = 1;
}

void
DisplayDashJQualifiers(int rc) {
  std::cerr << R"(The following options are recognisde
 -J appchanged=<str> append <str> verbatim to changed product names, once at output
 -J noschmsg    do NOT write warning messages about no sidechain substructure matches
  )";

  std::exit(rc);
}

int
MultipleReactions::Initialise(Command_Line& cl)
{
  set_copy_name_in_molecule_copy_constructor(1);

  _verbose = cl.option_count('v');

  if (cl.option_present('c')) {
    _remove_chirality = 1;
    if (_verbose) {
      cerr << "Will remove chirality from input molecules\n";
    }
  }

  if (cl.option_present('g')) {
    if (!_chemical_standardisation.construct_from_command_line(cl, _verbose > 1, 'g')) {
      cerr << "Cannot initialise chemical standardisation\n";
      return 0;
    }
  }

  if (cl.option_present('l')) {
    _reduce_to_largest_fragment = 1;
    if (_verbose) {
      cerr << "Will reduce molecules to largest fragment\n";
    }
  }

  if (cl.option_present('R')) {
  } else if (cl.option_present('G')) {
  } else if (cl.option_present('C')) {
  } else {
    cerr << "Must specify one or more reactions via the -R option\n";
    return 0;
  }

  if (cl.option_present('J')) {
    const_IWSubstring j;
    for (int i = 0; cl.value('J', j, i); ++i) {
      if (j == "noschmsg") {
        _smc.set_issue_sidechain_no_match_warnings(0);
        if (_verbose) {
          cerr << "Will NOT warn about no sidechain query matches\n";
        }
      } else if (j.starts_with("appchanged=")) {
        j.remove_leading_chars(11);
        _append_if_changed = j;
      } else if (j == "help") {
        DisplayDashJQualifiers(0);
      } else {
        cerr << "Unrecognised -J qualifier '" << j << "'\n";
        DisplayDashJQualifiers(1);
        return 0;
      }
    }
  }

  const Sidechain_Match_Conditions& smc = _smc;

  if (cl.option_present('R')) {
    IWString fname;
    for (int i = 0; cl.value('R', fname, i); ++i) {
      if (fname.starts_with("F:")) {
        fname.remove_leading_chars(2);
        if (!ReadFileOfReactions(fname, smc)) {
          cerr << "Cannot read reactions from '" << fname << "'\n";
          return 0;
        }
      }
      else if (fname.starts_with("TFDATA:")) {
        fname.remove_leading_chars(7);
        if (! ReadTfDataReactions(fname, smc)) {
          cerr << "Cannot read TFDataRecord file '" << fname << "'\n";
          return 0;
        }
      }
      else {
        if (!ReadReaction(fname, smc)) {
          cerr << "Cannot read reaction '" << fname << "'\n";
          return 0;
        }
      }
    }
  }

  if (cl.option_present('G')) {
    IWString fname;
    for (int i = 0; cl.value('G', fname, i); ++i) {
      if (! ReadReactionOldFormat(fname)) {
        cerr << "Cannot read old style reaction '" << fname << "'\n";
        return 0;
      }
    }
  }

  if (cl.option_present('C')) {
    IWString fname = cl.string_value('C');
    if (! ReadProtoConfig(fname, smc)) {
      cerr << "Cannot read proto config file '" << fname << "'\n";
      return 0;
    }
  }

  if (_rxn.empty()) {
    cerr << "No reactions were loaded\n";
    return 0;
  }
  for (IWReaction* rxn : _rxn) {
    rxn->set_find_unique_embeddings_only(1);
    for (const Sidechain_Reaction_Site* site : rxn->sidechains()) {
      if (site->number_reagents() == 0) {
        cerr << "Reaction '" << rxn->name() << "' has a sidechain without reagents\n";
        return 0;
      }
      if (site->number_reagents() > 1) {
        _perform_reactions_via_iterator = 1;
      }
    }
  }

  if (cl.option_present('a')) {
    _append_reaction_name_to_product = 1;
    if (_verbose) {
      cerr << "Will append the reaction name to the product\n";
    }
  }

  if (cl.option_present('V')) {
    _discard_bad_valence = 1;
    IWString fname = cl.string_value('V');
    if (fname == "drop") {
    } else {
      if (! fname.ends_with(".smi")) {
        fname << ".smi";
      }
      _bad_valence_fname = fname;
      if (_verbose) {
        cerr << "Will write bad valence molecules to '" << fname << "'\n";
      }
    }
  }

  if (cl.option_present('b')) {
    _re_search_each_scaffold_hit = 1;
    if (_verbose) {
      cerr << "Will sequentially perform substructure searches\n";
    }
  }

  if (cl.option_present('x')) {
    IWString x;
    for (int i = 0; cl.value('x', x, i); ++i) {
      if (x == '.') {
        _apply_all_reactions = 1;
      } else if (x == "rmat") {
        _reaction_contains_atom_removals = 1;
        _apply_all_reactions = 1;
      } else {
        cerr << "Unrecognised -x qualifier '" << x << "'\n";
        return 0;
      }
    }

    if (_verbose) {
      cerr << "Will apply all reactions to the starting molecule, generating 1 product\n";
    }
  }

  if (cl.option_present('q')) {
    _warn_no_reaction_match = 0;
    if (_verbose) {
      cerr << "Will NOT warn of substructure mismatches\n";
    }
  }


  if (_perform_reactions_via_iterator && (_apply_all_reactions || _re_search_each_scaffold_hit)) {
    cerr << "Multiple sidechain reagents cannot be combined with -x or -b\n";
    return 0;
  }
  int recursion = 0;
  if (_apply_all_reactions && cl.option_present('r') && cl.value('r', recursion) && recursion > 0) {
    cerr << "Cumulative mode (-x) cannot be combined with recursion (-r)\n";
    return 0;
  }

  return 1;
}

std::optional<IWString>
ReactionFileName(const IWString& name, const IWString& containing_file = IWString()) {
  auto expanded = name.ExpandEnvironmentVariables();
  if (!expanded) {
    cerr << "Cannot expand environment variables in '" << name << "'\n";
    return std::nullopt;
  }
  fs::path path(expanded->null_terminated_chars());
  if (!path.is_absolute() && !containing_file.empty()) {
    path = fs::path(std::string(containing_file.data(), containing_file.length())).parent_path() / path;
  }
  return IWString(path.lexically_normal().string());
}

int
MultipleReactions::ReadFileOfReactions(IWString& fname,
                          const Sidechain_Match_Conditions& smc) {
  auto resolved = ReactionFileName(fname);
  if (!resolved) {
    return 0;
  }
  fname = *resolved;
  iwstring_data_source input(fname);
  if (!input.good()) {
    cerr << "MultipleReactions::ReadFileOfReactions:cannot open '" << fname << "'\n";
    return 0;
  }

  return ReadFileOfReactions(fname, input, smc);
}

int
MultipleReactions::ReadFileOfReactions(const IWString& fname, iwstring_data_source& input,
                          const Sidechain_Match_Conditions& smc) {
  IWString buffer;
  while (input.next_record(buffer)) {
    buffer.strip_leading_blanks();
    buffer.strip_trailing_blanks();
    if (buffer.empty() || buffer.starts_with('#')) {
      continue;
    }
    IWString reaction_file(buffer);
    if (!ReadReaction(reaction_file, smc, fname)) {
      cerr << "Cannot read reaction '" << buffer << "' from " << fname << '\n';
      return 0;
    }
  }
  return input.good();
}

int
MultipleReactions::ReadReaction(IWString& fname,
                        const Sidechain_Match_Conditions& smc,
                        const IWString& containing_file)
{
  auto resolved = ReactionFileName(fname, containing_file);
  if (!resolved) {
    return 0;
  }
  fname = *resolved;
  std::optional<ReactionProto::Reaction> maybe_rxn =
      iwmisc::ReadTextProto<ReactionProto::Reaction>(fname);
  if (!maybe_rxn) {
    cerr << "MultipleReactions::ReadTextProto:cannot open '" << fname << "'\n";
    return 0;
  }

  std::unique_ptr<IWReaction> r = std::make_unique<IWReaction>();
  if (!r->ConstructFromProto(*maybe_rxn, fname, smc)) {
    cerr << "MultipleReactions::ReadReaction:cannot parse '" << maybe_rxn->ShortDebugString()
         << '\n';
    return 0;
  }

  _rxn << r.release();

  return 1;
}

int
MultipleReactions::ReadReactionOldFormat(IWString& fname)
{
  auto resolved = ReactionFileName(fname);
  if (!resolved) {
    return 0;
  }
  fname = *resolved;
  iwstring_data_source input(fname);
  if (! input.good()) {
    cerr << "MultipleReactions::ReadReactionOldFormat:cannot open '" << fname << "'\n";
    return 0;
  }

  return ReadReactionOldFormat(input, fname);
}

int
MultipleReactions::ReadReactionOldFormat(iwstring_data_source& input,
                        const IWString& fname) {

  std::unique_ptr<IWReaction> r = std::make_unique<IWReaction>();
  if (r->do_read(input, _smc)) {
    _rxn << r.release();
    return 1;
  }

  cerr << "MultipleReactions::ReadReactionOldFormat:cannot read reaction\n";
  return 0;
}

int
MultipleReactions::ReadTfDataReactions(IWString& fname,
                          const Sidechain_Match_Conditions& smc) {
  auto resolved = ReactionFileName(fname);
  if (!resolved) {
    return 0;
  }
  fname = *resolved;
  iw_tf_data_record::TFDataReader input(fname);
  if (! input.good()) {
    cerr << "MultipleReactions::ReadTfDataReactions:cannot open '" << fname << "'\n";
    return 0;
  }

  return ReadTfDataReactions(input, fname, smc);
}

int
MultipleReactions::ReadTfDataReactions(iw_tf_data_record::TFDataReader& input,
                          const IWString& reaction_file,
                          const Sidechain_Match_Conditions& smc) {
  while (true) {
    std::optional<const_IWSubstring> data = input.Next();
    if (! data) {
      return input.good();
    }

    ReactionProto::Reaction proto;
    if (! proto.ParseFromArray(data->data(), data->length())) {
      cerr << "MultipleReactions::ReadTfDataReactions:cannot decode\n";
      return 0;
    }

    std::unique_ptr<IWReaction> rxn = std::make_unique<IWReaction>();
    if (! rxn->ConstructFromProto(proto, reaction_file, smc)) {
      cerr << "MultipleReactions::ReadTfDataReactions:invalid proto " << 
              proto.ShortDebugString();
      return 0;
    }

    _rxn << rxn.release();
  }

  return _rxn.size();
}

int
MultipleReactions::ReadProtoConfig(IWString& fname,
                          const Sidechain_Match_Conditions& smc) {
  auto resolved = ReactionFileName(fname);
  if (!resolved) {
    return 0;
  }
  fname = *resolved;
  std::optional<multiple_reactions::Options> proto = 
     iwmisc::ReadTextProto<multiple_reactions::Options>(fname);
  if (! proto) {
    cerr << "MultipleReactions::ReadProtoConfig:cannot read '" << fname << "'\n";
    return 0;
  }

  for (const auto& rxn : proto->rxn()) {
    if (! ReadReaction(rxn, fname, smc)) {
      cerr << "MultipleReactions::ReadProtoConfig:cannot parse " << rxn.ShortDebugString() << '\n';
      return 0;
    }
  }

  _apply_all_reactions = proto->apply_all_reactions_to_reagent();
  _reaction_contains_atom_removals = proto->reaction_contains_atom_removals();

  return 1;
}

int
MultipleReactions::ReadReaction(const multiple_reactions::ReactionAndSidechains& proto,
                          const IWString& config_file, const Sidechain_Match_Conditions& smc) {
  if (proto.has_proto_reaction_file()) {
  } else if (proto.has_legacy_reaction_file()) {
  } else {
    cerr << "MultipleReactions::ReadReaction:no reaction specified\n";
    return 0;
  }

  std::unique_ptr<IWReaction> rxn = std::make_unique<IWReaction>();
  if (proto.has_proto_reaction_file()) {
    auto resolved = ReactionFileName(IWString(proto.proto_reaction_file()), config_file);
    if (!resolved) {
      return 0;
    }
    IWString fname = *resolved;
    std::unique_ptr<ReactionProto::Reaction> proto = 
                iwmisc::ReadTextProtoPtr<ReactionProto::Reaction>(fname);
    if (! proto) {
      cerr << "MultipleReactions::ReadReaction:cannot read textproto '" << fname << "'\n";
      return 0;
    }
    if (! rxn->ConstructFromProto(*proto, fname, smc)) {
      cerr << "MultipleReactions::ReadReaction:cannot build reaction from '" << fname << "'\n";
      return 0;
    }
  } else if (proto.has_legacy_reaction_file()) {
    auto resolved = ReactionFileName(IWString(proto.legacy_reaction_file()), config_file);
    if (!resolved) {
      return 0;
    }
    IWString fname = *resolved;
    if (! rxn->do_read(fname, _smc)) {
      cerr << "MultipleReactions::ReadReaction:cannot read msi file '" << fname << "'\n";
      return 0;
    }
  }

  assert(rxn);

  if (proto.sidechain_file_size() == 0) {
    _rxn << rxn.release();
    return 1;
  }

  if (rxn->number_sidechains() == 0) {
    cerr << "MultipleReactions::ReadReaction:no sidechains in reaction, but sidechain file specified\n";
    return 0;
  }

  // In index into proto.sidechain_file()
  int ndx = 0;
  for (int i = 0; i < rxn->number_sidechains(); i++) {
    Sidechain_Reaction_Site* s = rxn->sidechain(i);

    if (s->number_reagents() > 0) {
      continue;
    }

    if (ndx >= proto.sidechain_file_size()) {
      cerr << "Too few sidechain files for reaction '" << rxn->name() << "'\n";
      return 0;
    }
    auto resolved = ReactionFileName(IWString(proto.sidechain_file(ndx)), config_file);
    if (!resolved) {
      return 0;
    }
    IWString fname = *resolved;
    ++ndx;
    if (! s->add_reagents(fname, FILE_TYPE_SMI, smc)) {
      cerr << "MultipleReactions::ReadReaction:cannot read sidechain '" << fname << "'\n";
      return 0;
    }
  }

  if (ndx != proto.sidechain_file_size()) {
    cerr << "MultipleReactions::ReadReaction:size mismatch between sidechains " << ndx << '\n';
    return 0;
  }

  _rxn << rxn.release();

  return 1;
}

int
MultipleReactions::Preprocess(Molecule& m)
{
  if (_reduce_to_largest_fragment) {
    m.reduce_to_largest_fragment_carefully();
  }

  if (_chemical_standardisation.active()) {
    _chemical_standardisation.process(m);
  }

  if (_remove_chirality) {
    m.remove_all_chiral_centres();
  }

  if (m.empty()) {
    return 0;
  }

  return 1;
}

int
MultipleReactions::Process(Molecule& m, resizable_array_p<Molecule>& results) {
  ++_molecules_read;
  _seen.insert(m.unique_smiles());
  const int initial_size = results.number_elements();
  int matches = 0;
  if (_apply_all_reactions) {
    matches = ProcessAllReactionsApplied(m, results);
  } else if (_perform_reactions_via_iterator) {
    matches = ViaIterator(m, results);
  } else {
    Molecule_to_Match target(&m);
    for (int i = 0; i < _rxn.number_elements(); ++i) {
      const int rc = Process(m, target, *_rxn[i], results);
      if (rc < 0) {
        return -1;
      }
      if (rc > 0) {
        ++_rxn_matched[i];
        ++matches;
      }
    }
  }
  if (matches < 0) {
    return -1;
  }
  ++_reactions_matching[matches];
  if (results.number_elements() == initial_size) {
    ++_molecules_not_generating_products;
  }
  if (matches == 0 && _warn_no_reaction_match) {
    cerr << "No reactions match '" << m.name() << "'\n";
  }
  return matches;
}

int
MultipleReactions::Process(Molecule& m, Molecule_to_Match& target, IWReaction& rxn,
                           resizable_array_p<Molecule>& result)
{
  if (_re_search_each_scaffold_hit) {
    return ProcessReSearch(m, rxn, result);
  }

  Substructure_Results sresults;
  const int nhits = rxn.substructure_search(target, sresults);
  if (_verbose > 1) {
    cerr << nhits << " hits to " << rxn.name() << " in " << m.name() << '\n';
  }

  if (nhits == 0) {
    return 0;
  }

  int rc = 0;
  for (const Set_of_Atoms* e : sresults.embeddings()) {
    if (Process(m, *e, rxn, result) < 0) {
      return -1;
    }
    ++rc;
  }

#ifdef DEBUG_PROCESS
  cerr << "From " << nhits << " rc " << rc << '\n';
#endif
  return rc;
}

// Re-search after each transformation; never reuse indices after removals.
int
MultipleReactions::ApplyRepeatedly(Molecule& m, IWReaction& rxn) {
  constexpr int kMaxTransformations = 100;
  IW_STL_Hash_Set visited;
  visited.insert(m.unique_smiles());
  for (int count = 0; ; ++count) {
    Substructure_Results matches;
    if (!rxn.substructure_search(m, matches)) {
      return count;
    }
    if (count == kMaxTransformations) {
      cerr << "Reaction '" << rxn.name() << "' exceeded " << kMaxTransformations
           << " transformations on '" << m.name() << "'\n";
      return -1;
    }
    if (!rxn.in_place_transformation(m, matches.embedding(0))) {
      cerr << "Reaction '" << rxn.name() << "' failed on '" << m.name() << "'\n";
      return -1;
    }
    if (!visited.insert(m.unique_smiles()).second) {
      cerr << "Reaction '" << rxn.name() << "' made no progress or cycled on '"
           << m.name() << "'\n";
      return -1;
    }
  }
}

int
MultipleReactions::ProcessAllReactionsApplied(Molecule& m,
                                             resizable_array_p<Molecule>& results) {
  auto product = std::make_unique<Molecule>(m);
  int matched_rules = 0;
  for (int i = 0; i < _rxn.number_elements(); ++i) {
    IWReaction& rxn = *_rxn[i];
    bool rescan = _reaction_contains_atom_removals || _re_search_each_scaffold_hit ||
                  rxn.will_remove_atoms() || rxn.number_atom_replacements();
    for (const Sidechain_Reaction_Site* site : rxn.sidechains()) {
      rescan = rescan || site->will_remove_atoms() || site->number_atom_replacements();
    }
    int hits = 0;
    if (rescan) {
      hits = ApplyRepeatedly(*product, rxn);
      if (hits < 0) {
        return -1;
      }
    } else {
      Substructure_Results matches;
      hits = rxn.substructure_search(*product, matches);
      for (const Set_of_Atoms* embedding : matches.embeddings()) {
        if (!rxn.in_place_transformation(*product, embedding)) {
          cerr << "Reaction '" << rxn.name() << "' failed on '" << m.name() << "'\n";
          return -1;
        }
      }
    }
    if (hits) {
      ++matched_rules;
      ++_rxn_matched[i];
      MaybeAppendRxnName(rxn.name(), *product);
    }
  }
  // Cumulative mode preserves one record per reacting input, including inputs
  // that converge to the same product. Ordinary enumeration retains its global
  // duplicate suppression.
  if (matched_rules && StoreProduct(std::move(product), results, false) < 0) {
    return -1;
  }
  return matched_rules;
}

int
MultipleReactions::ProcessReSearch(Molecule& m, IWReaction& rxn,
                                   resizable_array_p<Molecule>& results) {
  auto product = std::make_unique<Molecule>(m);
  const int applied = ApplyRepeatedly(*product, rxn);
  if (applied <= 0) {
    return applied;
  }
  MaybeAppendRxnName(rxn.name(), *product);
  return StoreProduct(std::move(product), results, true) < 0 ? -1 : applied;
}

int
MultipleReactions::Process(Molecule& m, const Set_of_Atoms& embedding, IWReaction& rxn,
                           resizable_array_p<Molecule>& results) {
  auto product = std::make_unique<Molecule>(m);
  if (!rxn.in_place_transformation(*product, &embedding)) {
    cerr << "Reaction '" << rxn.name() << "' failed on '" << m.name() << "'\n";
    return -1;
  }
  MaybeAppendRxnName(rxn.name(), *product);
  return StoreProduct(std::move(product), results, true) < 0 ? -1 : 1;
}

int
MultipleReactions::StoreProduct(std::unique_ptr<Molecule> product,
                                resizable_array_p<Molecule>& results, bool check_duplicates) {
  if (_discard_bad_valence && !product->valence_ok()) {
    ++_bad_valence_detected;
    if (_stream_for_bad_valence.active()) {
      _stream_for_bad_valence << product->smiles() << ' ' << product->name() << '\n';
      if (!_stream_for_bad_valence.write_if_buffer_holds_more_than(32768)) {
        return -1;
      }
    }
    return 0;
  }
  if (check_duplicates && IsDuplicate(*product)) {
    return 0;
  }
  results << product.release();
  return 1;
}

void
MultipleReactions::MaybeAppendRxnName(const IWString& rxnname, Molecule& product)
{
  if (!_append_reaction_name_to_product) {
    return;
  }

  IWString new_name(product.name());
  new_name << " %% " << rxnname;
  product.set_name(new_name);
}

// Defer name marking until output so recursive products acquire the suffix once.
void
MultipleReactions::MaybeAppendChanged(Molecule& parent, Molecule& product) const {
  if (_append_if_changed.empty() || parent.unique_smiles() == product.unique_smiles()) {
    return;
  }
  IWString name(product.name());
  name << _append_if_changed;
  product.set_name(name);
}

int
MultipleReactions::IsDuplicate(Molecule& m)
{
  const IWString& usmi = m.unique_smiles();
  const auto iter = _seen.find(usmi);
  //  if we have seen it before, return now.
  if (iter != _seen.end()) {
    ++_duplicates_discarded;
    return 1;
  }

  _seen.insert(usmi);
  //  Have not seen it before.
  return 0;
}

int
MultipleReactions::ViaIterator(Molecule& m, resizable_array_p<Molecule>& results) {
  Molecule_to_Match target(&m);
  int matched_rules = 0;
  for (int i = 0; i < _rxn.number_elements(); ++i) {
    IWReaction& rxn = *_rxn[i];
    if (rxn.number_sidechains() == 0) {
      const int rc = Process(m, target, rxn, results);
      if (rc < 0) {
        return -1;
      }
      if (rc) {
        ++matched_rules;
        ++_rxn_matched[i];
      }
      continue;
    }
    Substructure_Results matches;
    if (!rxn.substructure_search(target, matches)) {
      continue;
    }
    ++matched_rules;
    ++_rxn_matched[i];
    Reaction_Iterator iter;
    iter.initialise(rxn);
    for (const Set_of_Atoms* embedding : matches.embeddings()) {
      for (iter.reset(); iter.active(); iter++) {
        auto product = std::make_unique<Molecule>();
        if (!rxn.perform_reaction(&m, embedding, iter, *product)) {
          cerr << "Reaction '" << rxn.name() << "' failed on '" << m.name() << "'\n";
          return -1;
        }
        MaybeAppendRxnName(rxn.name(), *product);
        if (StoreProduct(std::move(product), results, true) < 0) {
          return -1;
        }
      }
    }
  }
  return matched_rules;
}

int
MultipleReactions::Report(std::ostream& output) const
{
  output << "MultipleReactions:read " << _molecules_read << " molecules\n";
  if (_molecules_read == 0) {
    return 1;
  }

  output << "Discarded " << _duplicates_discarded << " duplicates\n";
  output << _molecules_not_generating_products << " molecules did not generate any products\n";

  if (_discard_bad_valence) {
    output << "Discarded " << _bad_valence_detected << " products with bad valence\n";
  }

  for (int i = 0; i < _reactions_matching.number_elements(); ++i) {
    if (_reactions_matching[i]) {
      output << _reactions_matching[i] << " molecules matched " << i << " reactions\n";
    }
  }

  int istop = _rxn_matched.number_elements();
  if (istop > _rxn.number_elements()) {
    istop = _rxn.number_elements();
  }
  for (int i = 0; i < istop; ++i) {
    output << _rxn_matched[i] << " molecules matched " << _rxn[i]->name() << '\n';
  }

  return 1;
}

//  Options for the main program.
struct Options {
  int verbose;

  int write_starting_molecule;

  int ignore_molecules_not_matching_reactions;
  int write_molecules_not_reacting;

  int molecules_read;
  int molecules_not_reacting;

  int recursion_depth;

  extending_resizable_array<int> products_generated;

  FileType _input_type;

 public:

  Options();

  int Initialise(Command_Line& cl);

  int Report(std::ostream& output) const;

  FileType input_type() const {
    return _input_type;
  }
};

Options::Options()
{
  verbose = 0;
  write_starting_molecule = 0;
  ignore_molecules_not_matching_reactions = 0;
  write_molecules_not_reacting = 0;

  recursion_depth = 0;

  molecules_read = 0;
  molecules_not_reacting = 0;

  _input_type = FILE_TYPE_INVALID;
}

int
Options::Initialise(Command_Line& cl)
{
  verbose = cl.option_count('v');

  if (cl.option_present('p')) {
    write_starting_molecule = 1;
    if (verbose) {
      cerr << "Will write the starting molecule\n";
    }
  }

  if (cl.option_present('z')) {
    IWString z;
    for (int i = 0; cl.value('z', z, i); ++i) {
      if (z == 'i') {
        ignore_molecules_not_matching_reactions = 1;
      }
      else if (z == 'w') {
        write_molecules_not_reacting = 1;
        ignore_molecules_not_matching_reactions = 1;
      }
      else {
        cerr << "Options::Initialise:unrecognized -z qualifier '" << z << "'\n";
        return 0;
      }
    }
  }

  if (cl.option_present('r')) {
    if (!cl.value('r', recursion_depth) || recursion_depth < 0) {
      cerr << "option_present::Initialise:the recursion depth (-r) option must be a whole number\n";
      return 0;
    }
    if (verbose) {
      cerr << "Will recurse " << recursion_depth << " times\n";
    }
  }

  if (cl.option_present('i')) {
    if (!process_input_type(cl, _input_type)) {
      return 0;
    }
  } else if (cl.number_elements() == 1 && strcmp("-", cl[0]) == 0) {
    _input_type = FILE_TYPE_SMI;
  } else if (!all_files_recognised_by_suffix(cl)) {
    cerr << "Cannot discern all file types, use the -i option\n";
    return 0;
  }

  return 1;
}

int
Options::Report(std::ostream& output) const
{
  output << "Options:read " << molecules_read << " molecules\n";
  output << molecules_not_reacting << " molecules matched no reactions\n";
  for (int i = 0; i < products_generated.number_elements(); ++i) {
    if (products_generated[i]) {
      output << products_generated[i] << " molecules generated " << i << " products\n";
    }
  }

  return 1;
}

int
ApplyMultipleReactions(MultipleReactions& many_reactions, Options& options, Molecule& m,
                       int recursion_depth, resizable_array_p<Molecule>& results) {
  const int first = results.number_elements();
  const int matched = many_reactions.Process(m, results);
  if (matched < 0) {
    return 0;
  }
  const int end = results.number_elements();
  if (recursion_depth == 0) {
    if (matched == 0) {
      ++options.molecules_not_reacting;
      ++options.products_generated[0];
      if (!options.ignore_molecules_not_matching_reactions) {
        cerr << "No reactions matched '" << m.name() << "'; use -z i to skip or -z w to write it\n";
        return 0;
      }
      if (options.write_molecules_not_reacting) {
        results << new Molecule(m);
      }
      return 1;
    }
  }
  if (recursion_depth < options.recursion_depth) {
    // Only visit newly generated products, not the accumulated prefix. Each
    // child owns its recursive range, so siblings are never visited twice.
    for (int i = first; i < end; ++i) {
      if (!ApplyMultipleReactions(many_reactions, options, *results[i], recursion_depth + 1, results)) {
        return 0;
      }
    }
  }
  if (recursion_depth == 0) {
    ++options.products_generated[results.number_elements() - first];
  }
  return 1;
}

//  Write the results of transformations.
int
DoOutput(const MultipleReactions& reactions, const Options& options, Molecule& m, resizable_array_p<Molecule>& results,
         Molecule_Output_Object& output)
{
  if (options.write_starting_molecule) {
    // unique_smiles() leaves a map-free form in the SMILES cache, and smiles()
    // returns that cache. Invalidate so the atom map numbers are written.
    m.invalidate_smiles();
    if (!output.write(m)) {
      return 0;
    }
  }

  for (Molecule* r : results) {
    // -p already writes the unchanged parent when -z w also applies.
    if (options.write_starting_molecule && r->unique_smiles() == m.unique_smiles()) {
      continue;
    }
    reactions.MaybeAppendChanged(m, *r);
    // The duplicate check and MaybeAppendChanged call unique_smiles(), which
    // leaves a map-free form in the cache. See AGENTS.md.
    r->invalidate_smiles();
    if (!output.write(*r)) {
      return 0;
    }
  }

  return 1;
}

int
ApplyMultipleReactions(MultipleReactions& many_reactions, Options& options,
                       data_source_and_type<Molecule>& input, Molecule_Output_Object& output)
{
  Molecule* m;
  while ((m = input.next_molecule()) != nullptr) {
    std::unique_ptr<Molecule> free_m(m);

    if (!many_reactions.Preprocess(*m)) {
      return 0;
    }

    ++options.molecules_read;

    resizable_array_p<Molecule> results;
    if (!ApplyMultipleReactions(many_reactions, options, *m, 0, results)) {
      return 0;
    }

    if (!DoOutput(many_reactions, options, *m, results, output)) {
      return 0;
    }
  }

  return input.good() && !input.stopped_because_of_error();
}

int
ApplyMultipleReactions(MultipleReactions& many_reactions, Options& options, const char* fname,
                       Molecule_Output_Object& output)
{
  FileType input_type = options.input_type();
  if (input_type == FILE_TYPE_INVALID) {
    input_type = discern_file_type_from_name(fname);
  }

  data_source_and_type<Molecule> input(input_type, fname);
  if (!input.ok()) {
    cerr << "Cannot open '" << fname << "'\n";
    return 0;
  }

  if (options.verbose > 1) {
    input.set_verbose(1);
  }


  return ApplyMultipleReactions(many_reactions, options, input, output);
}

int
MultipleReactions::CheckBadValenceOutput(const Command_Line& cl,
                                        const Molecule_Output_Object& output,
                                        const IWString& stem) const {
  if (_bad_valence_fname.empty()) {
    return 1;
  }
  auto different = [this](const IWString& other) {
    auto same = iwmisc::SameFile(_bad_valence_fname, other);
    if (!same || *same) {
      cerr << "Bad-valence output '" << _bad_valence_fname << "' conflicts with or cannot be compared to '"
           << other << "'\n";
      return false;
    }
    return true;
  };
  for (const char* fname : cl) {
    if (strcmp(fname, "-") != 0 && !different(IWString(fname))) {
      return 0;
    }
  }
  if (stem != "-") {
    for (FileType type : output.output_types()) {
      IWString fname;
      create_file_with_appropriate_name(stem, fname, type, 1);
      if (!different(fname)) {
        return 0;
      }
    }
  }
  return 1;
}

int
MultipleReactions::OpenBadValenceOutput() {
  return _bad_valence_fname.empty() || _stream_for_bad_valence.open(_bad_valence_fname);
}

int
MultipleReactions::CloseBadValenceOutput() {
  return !_stream_for_bad_valence.active() || _stream_for_bad_valence.close();
}

int
FinishOutput(MultipleReactions& reactions, Molecule_Output_Object& output) {
  const int good = output.do_close();
  const int bad_good = reactions.CloseBadValenceOutput();
  if (!good || !bad_good) {
    cerr << "Failed writing reaction products\n";
  }
  return good && bad_good;
}

int
Main(int argc, char** argv)
{
  Command_Line cl(argc, argv, "vE:A:i:g:lcR:S:o:az:pr:V:bG:x:J:C:q");
  if (cl.unrecognised_options_encountered()) {
    cerr << "unrecognised_options_encountered\n";
    Usage(1);
  }

  DisplayDashHelpIfRequested(cl, 'J', DisplayDashJQualifiers);

  const int verbose = cl.option_count('v');

  if (!process_standard_aromaticity_options(cl, verbose, 'A')) {
    cerr << "Cannot process aromaticity options\n";
    return 1;
  }

  if (!process_elements(cl, verbose, 'E')) {
    cerr << "Cannot process standard elements options (-E)\n";
    return 1;
  }

  MultipleReactions many_reactions;
  if (!many_reactions.Initialise(cl)) {
    cerr << "Cannot initialise options\n";
    Usage(1);
  }

  if (cl.empty()) {
    cerr << "Insufficient arguments\n";
    Usage(1);
  }

  Options options;
  if (!options.Initialise(cl)) {
    Usage(1);
  }

  Molecule_Output_Object output;
  if (cl.option_present('o')) {
    if (!output.determine_output_types(cl, 'o')) {
      cerr << "Cannot determing output type(s) (-o)\n";
      return 1;
    }
  }
  else {
    output.add_output_type(FILE_TYPE_SMI);
  }

  if (!cl.option_present('S')) {
    cerr << "Must specify output file name stem via the -S option\n";
    return 1;
  }

  if (cl.option_present('S')) {
    IWString fname = cl.string_value('S');
    if (output.would_overwrite_input_files(cl, fname)) {
      cerr << "Cannot overwrite input file(s) '" << fname << "'\n";
      return 1;
    }

    if (!many_reactions.CheckBadValenceOutput(cl, output, fname)) {
      return 1;
    }
    if (!output.new_stem(fname)) {
      cerr << "Cannot open output file (-S) '" << fname << "'\n";
      return 1;
    }

    if (verbose) {
      cerr << "Output written to '" << fname << "'\n";
    }
  }

  if (!many_reactions.OpenBadValenceOutput()) {
    cerr << "Cannot open bad-valence output\n";
    return 1;
  }
  for (const char* fname : cl) {
    if (!ApplyMultipleReactions(many_reactions, options, fname, output)) {
      cerr << "Fatal error processing '" << fname << "'\n";
      return 1;
    }
  }

  if (!FinishOutput(many_reactions, output)) {
    return 1;
  }

  if (verbose) {
    options.Report(cerr);
    many_reactions.Report(cerr);
    cerr << "Write " << output.molecules_written() << " molecules\n";
  }

  return 0;
}

}  //  namespace apply_multiple_reactions

int
main(int argc, char** argv)
{
  int rc = apply_multiple_reactions::Main(argc, argv);

  return rc;
}
