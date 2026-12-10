/*
  Make specific molecules from a combinatorially derived set
*/

#include <stdlib.h>

#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "google/protobuf/text_format.h"

#include "Foundational/cmdline/cmdline.h"
#include "Foundational/iwmisc/misc.h"
#include "Foundational/iwstring/iw_stl_hash_map.h"

#include "Molecule_Lib/aromatic.h"
#include "Molecule_Lib/istream_and_type.h"
#include "Molecule_Lib/iwreaction.h"
#include "Molecule_Lib/molecule.h"
#include "Molecule_Lib/output.h"
#include "Molecule_Lib/standardise.h"

#ifdef BUILD_BAZEL
#include "Molecule_Tools/make_these_molecules.pb.h"
#else
#include "make_these_molecules.pb.h"
#endif

using std::cerr;

const char* prog_name = nullptr;

/*
  A set of reagents is just a set of molecules that can be retrieved by name
*/

typedef IW_STL_Hash_Map<IWString, Molecule_and_Embedding*> ID_to_Molecule;

class Set_of_Reagents : public ID_to_Molecule {
 private:
  IWString _fname;

 public:
  ~Set_of_Reagents();

  const IWString&
  fname() const {
    return _fname;
  }

  int read_reagents(const char*, FileType, int largest_fragment,
                    Chemical_Standardisation& standardisation);
  int read_reagents(data_source_and_type<Molecule_and_Embedding>&, int largest_fragment,
                    Chemical_Standardisation& standardisation);

  int
  number_reagents() const {
    return size();
  }

  Molecule_and_Embedding* operator[](const IWString&) const;

  int ensure_sidechains_match_reaction_queries(Reaction_Site& q, const IWString& rname,
                                               int take_first_of_multiple_matches,
                                               int ok_no_match);
};

Set_of_Reagents::~Set_of_Reagents() {
  for (auto i : *this) {
    delete i.second;
  }

  return;
}

int
Set_of_Reagents::read_reagents(const char* fname, FileType input_type,
                               int largest_fragment,
                               Chemical_Standardisation& standardisation) {
  data_source_and_type<Molecule_and_Embedding> input(input_type, fname);

  if (!input.good()) {
    cerr << "Set_of_Reagents::read_reagents:cannot open '" << fname << "'\n";
    return 0;
  }

  _fname = fname;

  return read_reagents(input, largest_fragment, standardisation);
}

int
Set_of_Reagents::read_reagents(data_source_and_type<Molecule_and_Embedding>& input,
                               int largest_fragment,
                               Chemical_Standardisation& standardisation) {
  while (std::unique_ptr<Molecule_and_Embedding> m{input.next_molecule()}) {
    if (largest_fragment) {
      m->reduce_to_largest_fragment_carefully();
    }
    if (standardisation.active()) {
      standardisation.process(*m);
    }

    const_IWSubstring token;
    int pos = 0;
    if (!m->name().nextword(token, pos)) {
      cerr << "Set_of_Reagents::read_reagents:missing identifier in '" << _fname << "'\n";
      return 0;
    }
    const IWString id(token);
    if (!emplace(id, m.get()).second) {
      cerr << "Set_of_Reagents::read_reagents:duplicate identifier '" << id << "' in '"
           << _fname << "'\n";
      return 0;
    }
    m.release();
  }

  if (input.stopped_because_of_error()) {
    cerr << "Set_of_Reagents::read_reagents:error reading '" << _fname << "'\n";
    return 0;
  }
  return size();
}

Molecule_and_Embedding*
Set_of_Reagents::operator[](const IWString& s) const {
  const auto f = ID_to_Molecule::find(s);

  if (f == ID_to_Molecule::end()) {
    return nullptr;
  }

  return (*f).second;
}

// Do substructure search `q` into each of our regents and store the embeddings.
// If ok_no_match is true, then it is OK to leave some Molecule_and_Embedding's
// that we own with no embedding. They will be ignored during subsequent processing.

int
Set_of_Reagents::ensure_sidechains_match_reaction_queries(
    Reaction_Site& q, const IWString& rname, int take_first_of_multiple_matches,
    int ok_no_match) {
  int number_ok = 0;
  int number_failed = 0;

  for (auto i : *this) {
    Molecule_and_Embedding* m = i.second;

    Substructure_Results sresults;

    const int nhits = q.substructure_search(m, sresults);

    if (1 == nhits) {  // great
      m->set_embedding(*(sresults.embedding(0)));
      ++number_ok;
    } else if (0 == nhits) {
      cerr << "No hits to reaction '" << rname << "' in reagent " << m->smiles() << ' '
           << m->name() << "', only matched "
           << sresults.max_query_atoms_matched_in_search() << " atoms\n";
      cerr << m->smiles() << '\n';
      ++number_failed;
    } else if (take_first_of_multiple_matches) {
      m->set_embedding(*(sresults.embedding(0)));
      ++number_ok;
    } else {
      cerr << nhits << " hits to '" << rname << "' in reagent '" << m->name() << "'\n";
      ++number_failed;
    }
  }

  if (number_ok > 0 && number_failed == 0) {
    return number_ok;
  }

  if (ok_no_match) {
    return 1;
  }

  return 0;
}

class Make_These_Molecules {
 private:
  int _verbose;

  Chemical_Standardisation _chemical_standardisation;
  int _reduce_reagents_to_largest_fragment;
  int _reduce_products_to_largest_fragment;

  Sidechain_Match_Conditions _smc;

  int _take_first_of_multiple_matches;

  int _number_reagent_sets;

  // Built once, before temporary external reagents are installed. A negative
  // reagent_set denotes a reagent embedded in the reaction, which owns it.
  struct Sidechain_Source {
    int _reaction;
    int _sidechain;
    int _reagent_set;
  };

  std::vector<Sidechain_Source> _sidechain_sources;

  // Reaction sites borrow external reagents only during generation. Reuse the
  // source mapping for cleanup rather than allocating another list per product.
  class Borrowed_Reagents {
   private:
    IWReaction* _reaction;
    const std::vector<Sidechain_Source>& _sources;

   public:
    Borrowed_Reagents(IWReaction* reaction, const std::vector<Sidechain_Source>& sources)
        : _reaction(reaction), _sources(sources) {
    }

    ~Borrowed_Reagents() {
      for (const Sidechain_Source& source : _sources) {
        if (source._reagent_set < 0) {
          continue;
        }
        Sidechain_Reaction_Site* site =
            _reaction[source._reaction].sidechain(source._sidechain);
        if (site->number_reagents() > 0) {
          site->remove_first_reagent_no_delete();
        }
      }
    }
  };

  IWReaction* _reaction;

  int _nr;

  Set_of_Reagents* _reagent;

  int _convert_isotopes_in_product_molecules;

  int _molecules_written;

  int _return_if_no_match;

  // Normally when the programme starts, we do substructure searches on the
  // proposed reagents. But if match fails, we die. We can choose to ignore those
  // mismatches. Note that if we then request a product containing one of those
  // non-matching reagents, it will just be skipped.
  int _ok_no_reagent_match;

  int _single_reaction;

  IWString _component_separator;

  /*!
   * \var _input_is_proto
   * \brief Input is a MakeTheseMoleculesData::Product proto.
   *
   */
  int _input_is_proto;

  // private functions

  void _default_values();
  void _usage(int rc);
  /*!
   * \fn int _ensure_sidechains_match_reaction_queries()
   * \brief Make sure all molecules in all sidechains match their query conditions.
   *        It also captures the embeddings that will be used later
   */
  int _ensure_sidechains_match_reaction_queries();

  /*!
   * \fn int _make_these_molecules (const std::vector<Molecule_and_Embedding *> &
   * reagents, Molecule_Output_Object & output)
   * \brief Perform reaction on each sidechain.
   *        Generate name for each new molecule
   *        Reaction site shall be prepared for the reaction before calling this function
   * \param reagents  The reagent list used for generate new molecule name
   * \param name_stem  Prepended to the molecule name.
   * \param output The new molecule
   */
  int _make_these_molecules(const std::vector<Molecule_and_Embedding*>& reagents,
                            const IWString& name_stem, Molecule_Output_Object& output);

  /*!
   * \fn int _make_these_molecules (const const_IWSubstring & buffer,
   *                                Molecule_Output_Object & output)
   * \brief Prepare each sidechain before reaction
   * \var buffer List of the molecule ID for reaction
   * \var output The new molecule
   */
  int _make_these_molecules(const const_IWSubstring& buffer,
                            Molecule_Output_Object& output);

  int _make_these_molecules(iwstring_data_source& input, Molecule_Output_Object& output);

 public:
  Make_These_Molecules();
  ~Make_These_Molecules();

  int operator()(int argc, char** argv);
};

Make_These_Molecules::Make_These_Molecules() {
  _default_values();

  return;
}

Make_These_Molecules::~Make_These_Molecules() {
  if (nullptr != _reaction) {
    delete[] _reaction;
  }
  if (nullptr != _reagent) {
    delete[] _reagent;
  }

  return;
}

void
Make_These_Molecules::_default_values() {
  _verbose = 0;
  _reduce_reagents_to_largest_fragment = 0;
  _reduce_products_to_largest_fragment = 0;
  _number_reagent_sets = 0;
  _take_first_of_multiple_matches = 0;
  _convert_isotopes_in_product_molecules = 0;
  _molecules_written = 0;
  _return_if_no_match = 0;
  _ok_no_reagent_match = 0;
  _single_reaction = 0;
  _component_separator = " + ";
  _input_is_proto = 0;

  _reaction = nullptr;

  _nr = 0;
  _reagent = nullptr;

  return;
}

void
Make_These_Molecules::_usage(int rc) {
// clang-format off
#if defined(GIT_HASH) && defined(TODAY)
  cerr << __FILE__ << " compiled " << TODAY << " git hash " << GIT_HASH << '\n';
#else
  cerr << __FILE__ << " compiled " << __DATE__ << " " << __TIME__ << '\n';
#endif
  // clang-format on
  // clang-format off
cerr << R"(Makes specific molecules from a reaction.
Specify one or more reactions via the -R option.
Specify the molecules consumed by these reactions as command line arguments.
Specify the specific molecules to be made via the -M option. On each line a single molecule
is specified as
id1 id2 ...
where `id1` is a reagent in the first command line file, `id2` is a reagent in the
second command line file. Embedded reagents consume no identifier.
Identifiers must be nonempty and unique within each input file.
 -R <rxn>      one or more reactions descibing how to assemble molecules
 -p            reactions are proto form
 -s            input is one reaction with multiple sidechains
 -M <fname>    file containing products to be made
 -S <stem>     output stream
 -o <type>     output format (default smiles)
 -z f          take first of any multiple matches in sidechains
 -z i          ignore no match errors in generation.
 -z s          allow nonmatching reagents; skip products requesting them.
 -I            change isotopes to natural form in product molecules
 -W <string>   token put between names of products (default \" + \")
 -Y ...        miscellaneous options, enter '-Y help' for info
 -l            reduce reagents to largest fragment
 -L            reduce products to largest fragment
 -i <type>     input specification
 -g ...        chemical standardisation options
 -E ...        standard element specifications
 -A ...        standard aromaticity specifications
 -v            verbose output
)";
  // clang-format on

  exit(rc);
}

/*
  Here is the guts of things.

  We have changed the input record into a set of Molecule_and_Embedding objects.

  First task is to assign the reagents identified to the appropriate reaction object
*/

int
Make_These_Molecules::_make_these_molecules(
    const std::vector<Molecule_and_Embedding*>& reagents, const IWString& name_stem,
    Molecule_Output_Object& output) {
  // Validate every selected reagent before changing any reaction site.
  for (const Molecule_and_Embedding* reagent : reagents) {
    if (reagent->embedding().empty()) {
      cerr << "No usable reaction match for reagent '" << reagent->name() << "'\n";
      return _ok_no_reagent_match || _return_if_no_match;
    }
  }

  Borrowed_Reagents borrowed(_reaction, _sidechain_sources);
  for (const Sidechain_Source& source : _sidechain_sources) {
    if (source._reagent_set < 0) {
      continue;
    }
    Sidechain_Reaction_Site* site =
        _reaction[source._reaction].sidechain(source._sidechain);
    if (!site->add_reagent_embedding_identified(reagents[source._reagent_set], _smc)) {
      cerr << "Cannot install reagent for reaction " << source._reaction << " sidechain "
           << source._sidechain << '\n';
      return _return_if_no_match;
    }
  }

  IWString mname(name_stem);
  if (!mname.empty()) {
    mname << _component_separator;
  }
  mname << reagents[0]->name();

  Molecule product;
  if (!_reaction[0].perform_reaction(reagents[0], &reagents[0]->embedding(), product)) {
    cerr << "Initial reaction failed for '" << reagents[0]->name() << "'\n";
    return _return_if_no_match;
  }

  // Reagent-file count and reaction count are independent: every reaction must
  // run, including steps whose only reagents are embedded in the reaction.
  for (int i = 0; i < _nr; ++i) {
    if (i > 0) {
      Substructure_Results sresults;
      const int nhits = _reaction[i].substructure_search(product, sresults);
      if (nhits == 0 || (nhits > 1 && !_take_first_of_multiple_matches)) {
        cerr << nhits << " hits to reaction " << i << " for intermediate '" << mname
             << "' " << product.smiles() << '\n';
        return _return_if_no_match;
      }
      Molecule next_product;
      if (!_reaction[i].perform_reaction(&product, sresults.embedding(0), next_product)) {
        cerr << "Reaction " << i << " failed for intermediate '" << mname << "'\n";
        return _return_if_no_match;
      }
      product = next_product;
    }

    if (_reaction[i].number_sidechains() == 0) {
      mname << _component_separator << _reaction[i].name();
    } else {
      for (int j = 0; j < _reaction[i].number_sidechains(); ++j) {
        mname << _component_separator << _reaction[i].sidechain(j)->reagent(0)->name();
      }
    }
  }

  product.set_name(mname);
  if (_convert_isotopes_in_product_molecules) {
    product.transform_to_non_isotopic_form();
  }
  if (_reduce_products_to_largest_fragment) {
    product.reduce_to_largest_fragment_carefully();
  }
  if (!output.write(product)) {
    return 0;
  }
  ++_molecules_written;
  return 1;
}

// populate `reagent_names` and `name_stem` from values in `proto`.
int
ReadReagents(const const_IWSubstring& buffer, resizable_array_p<IWString>& reagent_names,
             IWString& name_stem) {
  google::protobuf::io::ArrayInputStream input(buffer.data(), buffer.length());
  MakeTheseMoleculesData::Product proto;
  if (!google::protobuf::TextFormat::Parse(&input, &proto)) {
    cerr << "ReadReagents:cannot parse '" << buffer << "'\n";
    return 0;
  }

  name_stem = proto.name_stem();

  for (const std::string& r : proto.reagent()) {
    reagent_names << new IWString(r);
  }

  return reagent_names.size();
}

// `buffer` contains a space separated list of reagents to use in this reaction,
// or a textproto description of the same.
int
Make_These_Molecules::_make_these_molecules(const const_IWSubstring& buffer,
                                            Molecule_Output_Object& output) {
  resizable_array_p<IWString> reagent_names;
  IWString name_stem;

  if (_input_is_proto) {
    if (!ReadReagents(buffer, reagent_names, name_stem)) {
      cerr << "Cannot read proto '" << buffer << "'\n";
      return 0;
    }
  } else {
    const_IWSubstring token;
    int i = 0;
    while (buffer.nextword(token, i)) {
      reagent_names << new IWString(token);
    }
  }

  // Embedded reagents do not consume identifiers in the product record.
  if (reagent_names.number_elements() != _number_reagent_sets) {
    cerr << "Incorrect number reagents specified, found "
         << reagent_names.number_elements() << " expected " << _number_reagent_sets
         << '\n';
    return 0;
  }

  std::vector<Molecule_and_Embedding*> reagents;
  reagents.reserve(_number_reagent_sets);
  for (int i = 0; i < _number_reagent_sets; ++i) {
    const IWString& id = *reagent_names[i];
    Molecule_and_Embedding* m = _reagent[i][id];
    if (m == nullptr) {
      cerr << "Cannot find molecule for '" << id << "' in reagent file '"
           << _reagent[i].fname() << "'\n";
      return 0;
    }
    reagents.push_back(m);
  }

  return _make_these_molecules(reagents, name_stem, output);
}

//  The input stream is the file containing the records with individual
//  reagent combinations
int
Make_These_Molecules::_make_these_molecules(iwstring_data_source& input,
                                            Molecule_Output_Object& output) {
  input.set_translate_tabs(1);

  const_IWSubstring buffer;

  while (input.next_record(buffer)) {
    buffer.strip_leading_blanks();
    buffer.strip_trailing_blanks();
    if (buffer.empty() || buffer.starts_with('#')) {
      continue;
    }

    if (!_make_these_molecules(buffer, output)) {
      cerr << "Cannot process '" << buffer << "'\n";
      return 0;
    }
  }

  return 1;
}

int
Make_These_Molecules::_ensure_sidechains_match_reaction_queries() {
  // External reagent files follow scaffold file 0, in reaction/sidechain order.
  int reagent_index = 1;
  _sidechain_sources.clear();
  for (int i = 0; i < _nr; ++i) {
    if (!_single_reaction && _reaction[i].number_sidechains() > 1) {
      cerr << "Reactions with multiple sidechains require -s (one reaction only)\n";
      return 0;
    }
    for (int j = 0; j < _reaction[i].number_sidechains(); ++j) {
      const int nr = _reaction[i].sidechain(j)->number_reagents();
      if (nr > 1) {
        cerr << "Reaction " << i << " sidechain " << j
             << " must contain at most one embedded reagent\n";
        return 0;
      }
      _sidechain_sources.push_back({i, j, nr == 0 ? reagent_index++ : -1});
    }
  }
  if (reagent_index != _number_reagent_sets) {
    cerr << "Expected " << reagent_index << " reagent files including the scaffold, got "
         << _number_reagent_sets << '\n';
    return 0;
  }

  if (!_reagent[0].ensure_sidechains_match_reaction_queries(
          _reaction[0], _reaction[0].comment(), _take_first_of_multiple_matches,
          _ok_no_reagent_match)) {
    cerr << "Nonmatching scaffold in '" << _reagent[0].fname() << "'\n";
    return 0;
  }
  for (const Sidechain_Source& source : _sidechain_sources) {
    if (source._reagent_set < 0) {
      continue;
    }
    auto& site = *_reaction[source._reaction].sidechain(source._sidechain);
    if (!_reagent[source._reagent_set].ensure_sidechains_match_reaction_queries(
            site, _reaction[source._reaction].comment(), _take_first_of_multiple_matches,
            _ok_no_reagent_match)) {
      cerr << "Nonmatching reagent in '" << _reagent[source._reagent_set].fname()
           << "'\n";
      return 0;
    }
  }
  return 1;
}

// -Y help must work without reaction or input files.
void
DisplayDashYOptions(int rc) {
  cerr << " -Y proto   product records are single-line Product textprotos with reagent "
          "IDs\n"
       << "            and an optional name_stem, prepended to the product name\n";
  std::exit(rc);
}

int
Make_These_Molecules::operator()(int argc, char** argv) {
  Command_Line cl(argc, argv, "vA:E:i:g:lLR:pS:z:M:IsW:Y:o:");

  if (cl.unrecognised_options_encountered()) {
    cerr << "Unrecognised options encountered\n";
    _usage(1);
  }

  DisplayDashHelpIfRequested(cl, 'Y', DisplayDashYOptions);
  if (cl.empty()) {
    cerr << "Must specify a scaffold reagent file\n";
    _usage(2);
  }
  const_IWSubstring qualifier;
  for (int i = 0; cl.value('Y', qualifier, i); ++i) {
    if (qualifier == "proto") {
      _input_is_proto = 1;
    } else {
      cerr << "Unrecognised -Y qualifier '" << qualifier << "'\n";
      return 2;
    }
  }

  _verbose = cl.option_count('v');

  if (cl.option_present('A')) {
    if (!process_standard_aromaticity_options(cl, _verbose, 'A')) {
      cerr << "Cannot initialise aromaticity specifications\n";
      _usage(5);
    }
  } else {
    set_global_aromaticity_type(Daylight);
  }

  if (cl.option_present('E')) {
    if (!process_elements(cl, _verbose, 'E')) {
      cerr << "Cannot initialise elements\n";
      return 6;
    }
  }

  if (cl.option_present('g')) {
    if (!_chemical_standardisation.construct_from_command_line(cl, _verbose > 1, 'g')) {
      cerr << "Cannot process chemical standardisation options (-g)\n";
      _usage(32);
    }
  }

  if (cl.option_present('l')) {
    _reduce_reagents_to_largest_fragment = 1;

    if (_verbose) {
      cerr << "Will reduce reagents to largest fragment\n";
    }
  }

  if (cl.option_present('L')) {
    _reduce_products_to_largest_fragment = 1;

    if (_verbose) {
      cerr << "Will reduce to products largest fragment\n";
    }
  }

  if (!cl.option_present('R')) {
    cerr << "Must specify one or more reactions via the -R option\n";
    _usage(2);
  }

  // Reading in number of provided reaction file from arguments
  _nr = cl.option_count('R');
  if (cl.option_present('s')) {
    // This is the case for only one reaction file with multiple sidechain
    _single_reaction = 1;
    if (1 != _nr) {
      cerr << "Only one reaction file is allowed for option -s\n";
      _usage(2);
    }
    if (_verbose) {
      cerr << "Input interpreted as single reaction with multiple sidechains\n";
    }
  }

  int reactions_are_proto_form = cl.option_present('p');

  // Number of provided side chain files
  _number_reagent_sets = cl.number_elements();
  _reaction = new IWReaction[_nr];
  Sidechain_Match_Conditions smc;
  // Populate the reaction data
  IWString fname;
  for (int i = 0; cl.value('R', fname, i); i++) {
    int ok;
    if (reactions_are_proto_form) {
      ok = _reaction[i].Read(fname);
    } else {
      ok = _reaction[i].do_read(fname, smc);
    }

    if (!ok) {
      cerr << "Cannot build reaction from '" << fname << "'\n";
      return 2;
    }
  }

  if (cl.option_present('z')) {
    const_IWSubstring z;
    for (int i = 0; cl.value('z', z, i); i++) {
      if ('f' == z) {
        _take_first_of_multiple_matches = 1;
        if (_verbose) {
          cerr << "Will take the first of any multiple matches in sidechains\n";
        }
      } else if ('i' == z) {
        _return_if_no_match = 1;
        if (_verbose) {
          cerr << "Will ignore if no matches in sidechains\n";
        }
      } else if (z == 's') {
        _ok_no_reagent_match = 1;
        if (_verbose) {
          cerr << "Will allow sidechain reagents that do not match the query\n";
        }
      } else {
        cerr << "Unrecognised -z qualifier '" << z << "'\n";
        _usage(2);
      }
    }
  }

  if (cl.option_present('W')) {
    _component_separator = cl.string_value('W');

    static constexpr char kWarnIfError = true;

    char_name_to_char(_component_separator, kWarnIfError);

    set_component_separator(_component_separator);

    if (_verbose) {
      cerr << "Component separator set to '" << _component_separator << "'\n";
    }
  }

  if (!cl.option_present('M')) {
    cerr << "Must specify molecules to make via the -M option\n";
    _usage(2);
  }

  iwstring_data_source input;

  if (cl.option_present('M')) {
    const char* m = cl.option_value('M');

    if (!input.open(m)) {
      cerr << "Cannot open file of molecules to be made '" << m << "'\n";
      return 2;
    }
  }

  if (cl.option_present('I')) {
    _convert_isotopes_in_product_molecules = 1;

    if (_verbose) {
      cerr << "Isotopes in product molecules will be converted\n";
    }
  }

  FileType input_type = FILE_TYPE_INVALID;

  if (cl.option_present('i')) {
    if (!process_input_type(cl, input_type)) {
      cerr << "Cannot determine input type\n";
      _usage(6);
    }
  } else if (!all_files_recognised_by_suffix(cl)) {
    return 4;
  }

  _reagent = new Set_of_Reagents[_number_reagent_sets];

  for (int i = 0; i < _number_reagent_sets; i++) {
    if (!_reagent[i].read_reagents(cl[i], input_type,
                                   _reduce_reagents_to_largest_fragment,
                                   _chemical_standardisation)) {
      cerr << "Cannot assemble reagents '" << cl[i] << "'\n";
      return i + 1;
    }

    if (_verbose) {
      cerr << "Read " << _reagent[i].number_reagents() << " reagents from '" << cl[i]
           << "'\n";
    }
  }

  // The reactions must react with the sidechains we have read
  if (!_ensure_sidechains_match_reaction_queries()) {
    cerr << "One or more sidechains do not match reaction query conditions\n";
    _usage(3);
  }

  if (cl.empty()) {
    cerr << "Insufficient arguments\n";
    _usage(2);
  }

  Molecule_Output_Object output;

  if (cl.option_present('o')) {
    if (!output.determine_output_types(cl, 'o')) {
      cerr << "Cannot determine output type(s)\n";
      _usage(2);
    }
  } else {
    output.add_output_type(FILE_TYPE_SMI);
  }

  if (cl.option_present('S')) {
    const_IWSubstring s = cl.string_value('S');

    if (output.would_overwrite_input_files(cl, s)) {
      cerr << "Cannot overwrite input file(s), stem '" << s << "'\n";
      return 2;
    }

    if (!output.new_stem(s)) {
      cerr << "Cannot initialise output stream '" << s << "'\n";
      return 2;
    }
  } else {
    if (!output.new_stem("-")) {
      cerr << "huh, cannot initialise stdout\n";
      return 1;
    }
  }

  if (!_make_these_molecules(input, output)) {
    cerr << "Processing failed\n";
    return 2;
  }

  if (_verbose) {
    cerr << "Wrote " << _molecules_written << " molecules\n";
  }

  return 0;
}

int
main(int argc, char** argv) {
  prog_name = argv[0];

  Make_These_Molecules Make_These_Molecules;

  return Make_These_Molecules(argc, argv);
}
