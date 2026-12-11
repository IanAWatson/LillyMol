/*
  Make specific molecules from a combinatorially derived set
*/

#include <stdlib.h>

#include <iostream>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "google/protobuf/text_format.h"

#include "Foundational/cmdline/cmdline.h"
#include "Foundational/iwmisc/misc.h"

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

#include "Molecule_Tools/make_these_molecules_lib.h"

using std::cerr;

namespace {

class Make_These_Molecules {
 private:
  int _verbose = 0;
  int _molecules_written = 0;
  bool _return_if_no_match = false;
  bool _input_is_proto = false;
  make_these_molecules::Options _options;
  std::unique_ptr<Chemical_Standardisation> _chemical_standardisation =
      std::make_unique<Chemical_Standardisation>();
  std::unique_ptr<make_these_molecules::Generator> _generator;

  void _usage(int rc);
  int _make_these_molecules(const const_IWSubstring& buffer,
                            Molecule_Output_Object& output);
  int _make_these_molecules(iwstring_data_source& input, Molecule_Output_Object& output);

 public:
  int operator()(int argc, char** argv);
};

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

// populate `reagent_names` and `name_stem` from values in `proto`.
int
ReadReagents(const const_IWSubstring& buffer, std::vector<IWString>& reagent_names,
             IWString& name_stem) {
  google::protobuf::io::ArrayInputStream input(buffer.data(), buffer.length());
  MakeTheseMoleculesData::Product proto;
  if (!google::protobuf::TextFormat::Parse(&input, &proto)) {
    cerr << "ReadReagents:cannot parse '" << buffer << "'\n";
    return 0;
  }

  name_stem = proto.name_stem();

  for (const std::string& r : proto.reagent()) {
    reagent_names.emplace_back(r);
  }

  return reagent_names.size();
}

// `buffer` contains a space separated list of reagents to use in this reaction,
// or a textproto description of the same.
int
Make_These_Molecules::_make_these_molecules(const const_IWSubstring& buffer,
                                            Molecule_Output_Object& output) {
  std::vector<IWString> reagent_names;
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
      reagent_names.emplace_back(token);
    }
  }

  auto result = _generator->Make(reagent_names, name_stem);
  using make_these_molecules::Status;
  if (result._status != Status::kSuccess) {
    cerr << result._message << '\n';
    if (result._status == Status::kReagentDoesNotMatch) {
      return _options.allow_nonmatching_reagents() || _return_if_no_match;
    }
    return result._status == Status::kReactionFailed && _return_if_no_match;
  }
  if (!output.write(*result._product)) {
    return 0;
  }
  ++_molecules_written;
  return 1;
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
    if (!_chemical_standardisation->construct_from_command_line(cl, _verbose > 1, 'g')) {
      cerr << "Cannot process chemical standardisation options (-g)\n";
      _usage(32);
    }
  }

  if (cl.option_present('l')) {
    _options.set_reduce_reagents_to_largest_fragment(true);

    if (_verbose) {
      cerr << "Will reduce reagents to largest fragment\n";
    }
  }

  if (cl.option_present('L')) {
    _options.set_reduce_products_to_largest_fragment(true);

    if (_verbose) {
      cerr << "Will reduce to products largest fragment\n";
    }
  }

  if (!cl.option_present('R')) {
    cerr << "Must specify one or more reactions via the -R option\n";
    _usage(2);
  }

  // Reading in number of provided reaction file from arguments
  const int nr = cl.option_count('R');
  if (cl.option_present('s')) {
    // This is the case for only one reaction file with multiple sidechain
    if (1 != nr) {
      cerr << "Only one reaction file is allowed for option -s\n";
      _usage(2);
    }
    if (_verbose) {
      cerr << "Input interpreted as single reaction with multiple sidechains\n";
    }
  }

  int reactions_are_proto_form = cl.option_present('p');

  if (cl.option_present('z')) {
    const_IWSubstring z;
    for (int i = 0; cl.value('z', z, i); i++) {
      if ('f' == z) {
        _options.set_take_first_match(true);
        if (_verbose) {
          cerr << "Will take the first of any multiple matches in sidechains\n";
        }
      } else if ('i' == z) {
        _return_if_no_match = 1;
        if (_verbose) {
          cerr << "Will ignore if no matches in sidechains\n";
        }
      } else if (z == 's') {
        _options.set_allow_nonmatching_reagents(true);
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
    IWString separator = cl.string_value('W');

    static constexpr char kWarnIfError = true;

    char_name_to_char(separator, kWarnIfError);

    set_component_separator(separator);
    _options.set_component_separator(separator);

    if (_verbose) {
      cerr << "Component separator set to '" << separator << "'\n";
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
    _options.set_remove_product_isotopes(true);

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

  _generator = std::make_unique<make_these_molecules::Generator>(_options);
  if (!_generator->SetStandardisation(std::move(_chemical_standardisation))) {
    cerr << _generator->last_error() << '\n';
    return 2;
  }
  std::vector<IWString> reaction_files;
  IWString fname;
  for (int i = 0; cl.value('R', fname, i); ++i) {
    reaction_files.push_back(fname);
  }
  const auto format = reactions_are_proto_form
                          ? make_these_molecules::ReactionFormat::kTextProto
                          : make_these_molecules::ReactionFormat::kLegacy;
  if (!_generator->ReadReactions(reaction_files, format)) {
    cerr << _generator->last_error() << '\n';
    return 2;
  }
  if (!cl.option_present('s')) {
    for (int i = 0; i < nr; ++i) {
      if (_generator->number_sidechains(i) > 1) {
        cerr << "Reactions with multiple sidechains require -s (one reaction only)\n";
        return 2;
      }
    }
  }
  std::vector<IWString> reagent_files;
  for (const char* fname : cl) {
    reagent_files.emplace_back(fname);
  }
  if (!_generator->ReadReagents(reagent_files, input_type)) {
    cerr << _generator->last_error() << '\n';
    return 3;
  }
  if (_verbose) {
    for (int i = 0; i < _generator->number_reagent_sets(); ++i) {
      cerr << "Read " << _generator->number_reagents(i) << " reagents from '"
           << reagent_files[i] << "'\n";
    }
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

}  // namespace

int
main(int argc, char** argv) {
  Make_These_Molecules Make_These_Molecules;

  return Make_These_Molecules(argc, argv);
}
