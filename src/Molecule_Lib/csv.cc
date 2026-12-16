// I/O with smiles CSV form.

#include "Foundational/iwstring/csv.h"

#include <cctype>
#include <iostream>

#include "istream_and_type.h"
#include "molecule.h"
#include "rwmolecule.h"

using std::cerr;

namespace lillymol_csv {

char csv_separator = ',';

char
separator() {
  return csv_separator;
}

void
set_csv_separator(char s) {
  csv_separator = s;
}

int smiles_column = 0;
int id_column = 1;
bool id_column_specified = false;

// Columns can also be identified by name

IWString smiles_column_name;
IWString id_column_name;

int
set_smiles_column(int smi_col) {
  if (smi_col < 0) {
    cerr << "set_smiles_col:invalid smiles column " << smi_col << "\n";
    return 0;
  }

  smiles_column = smi_col;
  smiles_column_name.resize(0);
  return 1;
}

int
set_id_column(int id_col) {
  if (id_col < 0) {
    cerr << "set_id_col:invalid id column " << id_col << "\n";
    return 0;
  }

  id_column = id_col;
  id_column_name.resize(0);
  id_column_specified = true;

  return 1;
}

void
set_smiles_column_name(const const_IWSubstring& s) {
  smiles_column_name = s;
  smiles_column = -1;
}

void
set_id_column_name(const const_IWSubstring& s) {
  id_column_name = s;
  id_column_specified = true;
  id_column = -1;
}

// Shared by header and data parsing. Input is deliberately one physical record;
// multiline quoted fields are rejected rather than reading the next molecule.
int
ReportCsvError(iwstring::CsvParseResult result) {
  if (result == iwstring::CsvParseResult::kSuccess) {
    return 1;
  }
  cerr << "CSV: " << iwstring::CsvParseError(result);
  if (result == iwstring::CsvParseResult::kUnclosedQuote) {
    cerr << "; multiline quoted fields are not supported";
  }
  cerr << '\n';
  return 0;
}

int
ok_header_record(const const_IWSubstring& header) {
  const_IWSubstring record(header);
  // UTF-8 byte-order marks belong to the file, not the first column name.
  if (record.starts_with("\xef\xbb\xbf")) {
    record.remove_leading_chars(3);
  }
  std::vector<std::string_view> fields;
  if (!ReportCsvError(iwstring::ParseCsvRecord(record, csv_separator, fields))) {
    return 0;
  }
  // Resolve names anew for every file. A missing name must not reuse a column
  // number from the preceding file.
  if (!smiles_column_name.empty()) {
    smiles_column = -1;
  }
  if (!id_column_name.empty()) {
    id_column = -1;
  }
  IWString decoded;
  for (int col = 0; col < static_cast<int>(fields.size()); ++col) {
    std::string_view field = fields[col];
    if (field.find('"') != std::string_view::npos) {
      decoded.resize_keep_storage(0);
      iwstring::AppendDecodedCsvField(field, decoded);
      field = std::string_view(decoded.rawchars(), decoded.length());
    }
    if (!smiles_column_name.empty() && iwstring::Equals(smiles_column_name, field)) {
      if (smiles_column >= 0) {
        cerr << "CSV: duplicate SMILES column name '" << smiles_column_name << "'\n";
        return 0;
      }
      smiles_column = col;
    }
    if (!id_column_name.empty() && iwstring::Equals(id_column_name, field)) {
      if (id_column >= 0) {
        cerr << "CSV: duplicate identifier column name '" << id_column_name << "'\n";
        return 0;
      }
      id_column = col;
    }
  }
  if (smiles_column < 0 || smiles_column >= static_cast<int>(fields.size())) {
    cerr << "CSV: missing SMILES column '" << smiles_column_name << "'\n";
    return 0;
  }
  if (id_column_specified &&
      (id_column < 0 || id_column >= static_cast<int>(fields.size()))) {
    cerr << "CSV: missing identifier column '" << id_column_name << "'\n";
    return 0;
  }
  if (id_column_specified && smiles_column == id_column) {
    cerr << "CSV: SMILES and identifier columns must differ\n";
    return 0;
  }
  return 1;
}

// It can be useful to concatenate all the other tokens into the name.
int all_tokens_to_name = 0;

void
set_all_tokens_to_name(int s) {
  all_tokens_to_name = s;

  if (all_tokens_to_name) {
    id_column = -1;
    id_column_name.resize(0);
    id_column_specified = false;
  } else {
    id_column = 1;
  }
}

}  // namespace lillymol_csv

int
Molecule::write_molecule_csv(std::ostream& output) {
  IWString record;
  iwstring::AppendCsvField(smiles(), lillymol_csv::csv_separator, record);
  record << lillymol_csv::csv_separator;
  iwstring::AppendCsvField(name(), lillymol_csv::csv_separator, record);
  output << record << '\n';
  return output.good();
}

int
Molecule::read_molecule_csv_ds(iwstring_data_source& input) {
  const_IWSubstring buffer;
  // Blank physical records are common in exported tables. Empty fields within
  // a nonempty record are retained by the CSV parser.
  while (input.next_record(buffer)) {
    if (!buffer.empty() && buffer != "\r") {
      break;
    }
  }
  if (buffer.empty() || buffer == "\r") {
    return 0;
  }

  const int smi_col = lillymol_csv::smiles_column;
  const int id_col = lillymol_csv::id_column;
  iwstring::CsvCursor cursor(buffer, lillymol_csv::csv_separator);
  std::string_view field;
  std::string_view smiles_view;
  IWString decoded_smiles;
  IWString identifier;
  bool have_smiles = false;
  bool have_id = id_col < 0 || id_col == smi_col;
  bool first_name_field = true;
  for (int col = 0; cursor.Next(field); ++col) {
    if (col == smi_col) {
      have_smiles = true;
      if (field.find('"') == std::string_view::npos) {
        smiles_view = field;
      } else {
        iwstring::AppendDecodedCsvField(field, decoded_smiles);
        smiles_view =
            std::string_view(decoded_smiles.rawchars(), decoded_smiles.length());
      }
    } else if (lillymol_csv::all_tokens_to_name) {
      if (!first_name_field) {
        identifier << lillymol_csv::csv_separator;
      }
      iwstring::AppendDecodedCsvField(field, identifier);
      first_name_field = false;
    } else if (col == id_col) {
      iwstring::AppendDecodedCsvField(field, identifier);
      have_id = true;
    }
    if (!lillymol_csv::all_tokens_to_name && have_smiles && have_id) {
      break;  // Unused trailing columns need neither scanning nor decoding.
    }
  }
  if (!lillymol_csv::ReportCsvError(cursor.status())) {
    return 0;
  }
  if (!have_smiles || smiles_view.empty()) {
    cerr << "Molecule::read_molecule_csv_ds:no SMILES in column " << smi_col + 1 << '\n';
    return 0;
  }
  if (lillymol_csv::id_column_specified && !have_id) {
    cerr << "Molecule::read_molecule_csv_ds:missing identifier column " << id_col + 1
         << '\n';
    return 0;
  }

  const_IWSubstring smi(smiles_view.data(), static_cast<int>(smiles_view.size()));
  smi.strip_leading_blanks();
  smi.strip_trailing_blanks();
  IWString annotation;
  // CXSMILES annotations refer to atom positions in the original SMILES. Save
  // them verbatim as source metadata, without interpreting or re-emitting them
  // alongside a potentially reordered or modified structure.
  int end_smiles = 0;
  while (end_smiles < smi.length() &&
         !std::isspace(static_cast<unsigned char>(smi[end_smiles]))) {
    ++end_smiles;
  }
  if (end_smiles < smi.length()) {
    const_IWSubstring suffix(smi);
    suffix.remove_leading_chars(end_smiles);
    suffix.strip_leading_blanks();
    if (suffix.starts_with('|')) {
      if (suffix.length() < 2 || !suffix.ends_with('|')) {
        cerr << "CSV: unclosed or malformed ChemAxon annotation\n";
        return 0;
      }
      annotation = suffix;
      smi.iwtruncate(end_smiles);
    }
  }
  if (smi.empty() || !build_from_smiles(smi)) {
    cerr << "Cannot parse CSV SMILES '" << smi << "'\n";
    return 0;
  }
  // SMILES parsing can assign a suffix as the name. The designated CSV column
  // is authoritative, including when it is empty.
  _molecule_name = identifier;  // Preserve the decoded CSV field, including whitespace.
  discard_extra_text_info();
  if (!annotation.empty()) {
    add_extra_text_info(annotation);
  }
  return 1;
}

// included in this file because the file is not big.
namespace lillymol_textproto {

// Since csv reading is rare, do not initialise.
resizable_array_p<IWString> smiles_tag;

void
set_smiles_tag(const_IWSubstring s) {
  smiles_tag << new IWString(s);
  smiles_tag.back()->EnsureEndsWith(':');
}

void
InitialiseSmilesTags() {
  if (smiles_tag.empty()) {
    smiles_tag << new IWString("smi:");
    smiles_tag << new IWString("smiles:");
  }
}

const IWString&
SmilesTag() {
  if (smiles_tag.empty()) {
    InitialiseSmilesTags();
  }

  return *smiles_tag[0];
}

bool
IsSmilesTag(const const_IWSubstring& s) {
  if (smiles_tag.empty()) {
    InitialiseSmilesTags();
  }

  for (const IWString *tag : smiles_tag) {
    if (s == *tag) {
      return true;
    }
  }

  return false;
}

}  // namespace lillymol_textproto

// It is hard to know what to do here. Initially I tried to anticipate various
// cases, but immediately ran into problems. For now, take the simplest approach
// of just writing the name field, assuming it is a proper textproto.
int
Molecule::write_molecule_textproto(std::ostream& output) {
  output << lillymol_textproto::SmilesTag() << " \"" << smiles() << "\" " << _molecule_name;
  output << '\n';

  return output.good();
}

int
Molecule::read_molecule_textproto_ds(iwstring_data_source & input) {
  if (input.eof()) {
    return 0;
  }

  const_IWSubstring buffer;
  EXTRA_STRING_RECORD(input, buffer, "read mol textproto");

  static constexpr char kSpace = ' ';

  const_IWSubstring smi;

  const_IWSubstring token;
  bool next_is_smiles = false;
  for (int i = 0; buffer.nextword(token, i, kSpace); ) {
    if (next_is_smiles) {
      smi = token;
      next_is_smiles = false;
    } else if (lillymol_textproto::IsSmilesTag(token)) {
      next_is_smiles = true;
    } else {
      _molecule_name.append_with_spacer(token);
    }
  }
  
  if (smi.empty()) {
    cerr << "Molecule::read_molecule_textproto_ds:no smiles '" << buffer << "'\n";
    return 0;
  }

  // Very likely written as "C"
  if (smi.starts_with('"')) {
    smi++;
  }
  if (smi.ends_with('"')) {
    smi.chop();
  }

  if (! build_from_smiles(smi)) {
    cerr << "Cannot parse smiles '" << smi << "'\n";
    return 0;
  }

  return 1;
}
