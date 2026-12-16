/*
  Finds the average of columns of numbers in a file
*/

#include <math.h>
#include <stdlib.h>

#include <algorithm>
#include <iostream>
#include <limits>
#include <optional>
#include <random>

#include "Foundational/accumulator/accumulator.h"
#include "Foundational/cmdline/cmdline.h"
#include "Foundational/data_source/iwstring_data_source.h"
#include "Foundational/iwmisc/iwre2.h"
#include "Foundational/iwmisc/misc.h"
#include "Foundational/iwstring/csv.h"

#include "iwtokeniser.h"

#include "re2/re2.h"

#ifdef __INTEL_COMPILERdoesnotwork
#include "istrconv.h"
#endif

using std::cerr;

const char* prog_name = nullptr;

static int verbose = 0;

static std::unique_ptr<re2::RE2> column_rx;

static std::unique_ptr<re2::RE2> descriptor_rx;

static char word_delimeter = ' ';

static int write_as_xydy1dy2 = 0;

static int brief_output = 0;

static int write_file_name_as_first_token = 0;

/*
  What do we do with a record where there are no matching columns
*/

static int ok_no_matching_columns = 0;

// We can report the number of instances of a number of interest.
static std::optional<float> special_number;

static int write_column_number = 1;

static int take_absolute_value = 0;

/*
  If we are computing medians and percentiles, we need to store the values. We can
  impose a limit on the number of values stored
*/

static uint32_t value_buffer_size = std::numeric_limits<uint32_t>::max();

static std::random_device rd;

typedef float percentile_t;

static resizable_array<percentile_t> percentiles;

static int quoted_tokens = 0;

/*
  We may have two columns, where one is the raw values, and the other is the number
  of times that value occurs.
*/

static int prevalence_column = -1;
static IWString prevalence_column_name;
static double prevalence_multiplier = 1.0;

static bool strict_csv = false;

static bool
CsvMode() {
  return strict_csv || word_delimeter == ',' || (quoted_tokens && word_delimeter != ' ');
}

// All consumers use the same token semantics. CSV views borrow the record;
// the scratch string is used only for a field containing escaped quotes.
class ColumnTokens {
 private:
  const const_IWSubstring& _record;
  int _offset = 0;
  IWTokeniser _legacy;
  iwstring::CsvCursor _csv;
  IWString _decoded;

 public:
  explicit ColumnTokens(const const_IWSubstring& record)
      : _record(record), _legacy(record), _csv(record, word_delimeter) {
    _legacy.set_sep(word_delimeter);
    _legacy.set_empty_fields_valid(word_delimeter != ' ');
    _legacy.set_quoted_tokens(quoted_tokens);
  }

  bool
  Next(const_IWSubstring& token, bool decode = true) {
    if (!CsvMode()) {
      return quoted_tokens ? _legacy.next_token(token)
                           : _record.NextWord(token, _offset, word_delimeter);
    }
    std::string_view field;
    if (!_csv.Next(field)) {
      return false;
    }
    if (!decode || field.find('"') == std::string_view::npos) {
      token.set(field.data(), field.size());
    } else {
      _decoded.resize_keep_storage(0);
      iwstring::AppendDecodedCsvField(field, _decoded);
      token = _decoded;
    }
    return true;
  }

  bool
  Good() const {
    if (!CsvMode() || _csv.status() == iwstring::CsvParseResult::kSuccess) {
      return true;
    }
    cerr << "average: CSV error: " << iwstring::CsvParseError(_csv.status())
         << "; multiline records are not supported\n";
    return false;
  }
};

static void
usage(int rc) {
// clang-format off
#if defined(GIT_HASH) && defined(TODAY)
  cerr << __FILE__ << " compiled " << TODAY << " git hash " << GIT_HASH << '\n';
#else
  cerr << __FILE__ << " compiled " << __DATE__ << " " << __TIME__ << '\n';
#endif
  // clang-format on
  cerr << "Computes statistics on columns in a file\n";
  cerr << " -c <col>       only consider column(s) <col>\n";
  cerr << " -R <rx>        column is the one following a match to <rx>\n";
  cerr << " -d <rx>        descriptor(s) to process\n";
  cerr << " -g             interpret the descriptor names as regular expressions\n";
  cerr << " -p <number>    report the number of values equal to <number>\n";
  cerr << " -M <string>    missing value string\n";
  cerr << " -k             ignore invalid numeric fields\n";
  cerr << " -s <number>    skip the first <number> records in the file\n";
  cerr << " -i <char>      word delimiter, default <space>\n";
  cerr << " -t             input is tab delimited\n";
  cerr << " -w             ignore records where no columns match the specifications\n";
  cerr << " -m             write as 'ave dy1 dy2' - works with xmgrace\n";
  cerr << " -j             treat as a descriptor file\n";
  cerr << " -b             brief output\n";
  cerr << " -f             write the file name as the first token of output\n";
  cerr << " -u             suppress writing the column number - cleaner output\n";
  cerr << " -k             ignore otherwise bad data\n";
  cerr << " -a             take absolute value of all input values\n";
  cerr << " -e <pct>       percentile values to compute\n";
  cerr << " -r <number>    if using percentiles, sample at most <number> values (not with -h)\n";
  cerr << " -h <col>       column <col> (number or id) contains prevalence values for "
          "values in -c col\n";
  cerr << "                weighted percentiles store one value/count pair per row\n";
  cerr << " -h mult=<x>    prevalence values should be integer. If not, specify "
          "multiplier to convert to int\n";
  cerr << "                named prevalence columns require a header (-j, -d or -s)\n";
  cerr << " -q             header record may contain quoted variable names\n";
  cerr << " -Q             strict CSV; comma unless -i/-y/-t specifies a delimiter\n";
  cerr << " -y <sting>     used delimiter in the file ie. tab, space\n";
  cerr << " -v             verbose output\n";

  exit(rc);
}

static extending_resizable_array<int> columns_to_process;

/*
  Once we have done the highest active column, we are done
*/

static int highest_column_number_to_check;

static int lines_read = 0;

static int ignore_bad_data = 0;

static int invalid_data_records_skipped = 0;

static IWString missing_value(".");

static int skip_first_records = 0;

static int is_descriptor_file = 1;

// Keep one entry per input row rather than expanding prevalence copies.
struct PercentileValue {
  float _value;
  int _prevalence;
};

class AColumn : public Accumulator<double> {
 private:
  IWString _name;

  uint32_t _number_missing_values;
  uint32_t _non_numeric_data;
  uint64_t _number_instances_special_value;

  resizable_array<PercentileValue> _raw_values;

  std::mt19937_64 _rng;
  // Number of observations offered to the percentile reservoir.
  uint64_t _raw_values_seen;

  //  private functions

  void _add_to_raw_values(float f, int prevalence);
  float _percentile(percentile_t p, uint64_t population) const;

 public:
  AColumn();
  ~AColumn();

  int extra(const_IWSubstring&, const int prevalence);

  int Report(std::ostream&);

  void set_name(const const_IWSubstring& s) {
    _name = s;
  }

  const IWString& name() const {
    return _name;
  }

  int non_numeric_data() const {
    return _non_numeric_data;
  }

  void update_global_accumulator(Accumulator<double>&) const;

  void Reset();
};

AColumn::AColumn()
    : _rng(rd()), _raw_values_seen(0) {
  _number_missing_values = 0;
  _non_numeric_data = 0;
  _number_instances_special_value = 0;

  if (!percentiles.empty()) {
    _raw_values.reserve(std::min(value_buffer_size, uint32_t{20000}));
  }

  return;
}

AColumn::~AColumn() {
}

int
AColumn::extra(const_IWSubstring& token, const int prevalence) {
  if (' ' != word_delimeter) {
    token.strip_leading_blanks();
  }

  float f;
#ifdef __INTEL_COMPILERdoesnotwork
  char* endptr;
  cerr << "Examining '" << token << "'\n";
  f = __IML_str_to_f(token.rawchars(), token.length(), 0, &endptr);
  cerr << "Value returned " << f << ", errno " << errno << " endptr '" << *endptr
       << "', diff " << (endptr - token.rawchars()) << '\n';
  if ((EINVAL == errno && isspace(*endptr)) || 0 == errno)
#else
  if (token.numeric_value(f))
#endif
  {
    if (special_number && f == *special_number) {
      _number_instances_special_value += prevalence;
    }

    if (take_absolute_value) {
      f = fabs(f);
    }

    if (percentiles.number_elements()) {
      _add_to_raw_values(f, prevalence);
    }

    if (prevalence_column >= 0) {
      Accumulator<double>::extra(f, prevalence);
    } else {
      Accumulator<double>::extra(f);
    }
    // extra() returns an unsigned int count, which can wrap even though the
    // accumulator's internal observation count is 64 bits. This is success.
    return 1;
  }

  if (missing_value == token || 0 == token.length()) {
    _number_missing_values++;
    return 1;
  }

  if (ignore_bad_data) {
    _non_numeric_data++;
    invalid_data_records_skipped++;
    return 1;
  }

  cerr << "AColumn::extra:invalid data '" << token << "'\n";
  return 0;
}

void
AColumn::_add_to_raw_values(float f, int prevalence) {
  ++_raw_values_seen;
  if (_raw_values.size() < value_buffer_size) {
    _raw_values.add(PercentileValue{f, prevalence});
    return;
  }

  // Reservoir sampling: each observation has the same probability of being
  // retained, regardless of its position in the input.
  std::uniform_int_distribution<uint64_t> choose(0, _raw_values_seen - 1);
  const uint64_t ndx = choose(_rng);
  if (ndx < static_cast<uint64_t>(_raw_values.size())) {
    _raw_values[static_cast<int>(ndx)] = PercentileValue{f, prevalence};
  }
}

// The nearest order statistic in the represented population. The entries must
// be sorted by value; prevalence locates the rank without expanding any rows.
float
AColumn::_percentile(percentile_t p, uint64_t population) const {
  const uint64_t rank = static_cast<uint64_t>(
      static_cast<long double>(p) * (population - 1) / 100.0L + 0.5L);
  uint64_t cumulative = 0;
  for (const PercentileValue& entry : _raw_values) {
    cumulative += entry._prevalence;
    if (rank < cumulative) {
      return entry._value;
    }
  }
  return _raw_values.back()._value;
}

// Sorting the percentile observations modifies this column.
int
AColumn::Report(std::ostream& output) {
  if (_name.length() > 0) {
    output << _name << ' ';
  }

  const uint64_t n = Accumulator<double>::n();

  if (0 == n) {
    output << "AColumn::report: no data\n";
    return output.good();
  }

  const float ave = static_cast<float>(Accumulator<double>::average());
  const float std = n > 1 ? static_cast<float>(sqrt(Accumulator<double>::variance())) : 0.0f;

  output << n << " values";

  if (1 == n) {
    if (brief_output) {
      output << " between " << Accumulator<double>::minval() << " and "
             << Accumulator<double>::maxval() << ", ave " << ave;
    } else {
      output << " between " << Accumulator<double>::minval() << " and "
             << Accumulator<double>::maxval() << ", tot " << Accumulator<double>::sum()
             << " ave " << ave << " std " << 0.0;
    }
  } else if (write_as_xydy1dy2) {
    output << " ave " << ave << " dy1 " << (Accumulator<double>::maxval() - ave)
           << " dy2 " << (ave - Accumulator<double>::minval());
  } else if (brief_output) {
    output << " between " << Accumulator<double>::minval() << " and "
           << Accumulator<double>::maxval() << " ave " << ave;
  } else {
    output << " between " << Accumulator<double>::minval() << " and "
           << Accumulator<double>::maxval() << ", tot " << Accumulator<double>::sum()
           << " ave " << ave << " std " << std;
  }

  if (special_number && n > 0) {

    float fraction = iwmisc::Fraction<float>(_number_instances_special_value, n);

    output << ' ' << _number_instances_special_value << " instances of " << *special_number
           << " fraction " << fraction;

    if (0.0f == *special_number) {
      output << " nz " << (1.0f - fraction);
    }
  }

  if (!_raw_values.empty()) {
    PercentileValue* r = _raw_values.rawdata();
    const int nraw = _raw_values.number_elements();
    std::sort(r, r + nraw, [](const PercentileValue& lhs, const PercentileValue& rhs) {
      return lhs._value < rhs._value;
    });
    // Unweighted reservoirs describe the retained sample. Weighted input is
    // never sampled, so its cumulative prevalence is the full population.
    const uint64_t population = prevalence_column >= 0 ? n : nraw;
    for (percentile_t p : percentiles) {
      output << ' ' << p << "% " << _percentile(p, population);
    }
  }

  output << '\n';

  return output.good();
}

void
AColumn::update_global_accumulator(Accumulator<double>& acc) const {
  acc.extra(*this);

  return;
}

void
AColumn::Reset() {
  Accumulator<double>& me = *this;
  me.reset();

  _raw_values.resize_keep_storage(0);
  _raw_values_seen = 0;
  _name.resize_keep_storage(0);

  _number_missing_values = 0;
  _non_numeric_data = 0;
  _number_instances_special_value = 0;
}

// TODO:ianwatson. Implement this. Will be quite a few code changes.
class SetOfColumns {
  private:
    uint32_t _number_columns;
    AColumn* _column;

  public:
    SetOfColumns();
    ~SetOfColumns();

    // Allocate `s` column objects.
    int resize(uint32_t s);

    AColumn& column(uint32_t ndx) {
      return _column[ndx];
    }
    const AColumn& column(uint32_t ndx) const {
      return _column[ndx];
    }
};

SetOfColumns::SetOfColumns() {
  _number_columns = 0;
  _column = nullptr;
}

SetOfColumns::~SetOfColumns() {
  if (_column != nullptr) {
    delete [] _column;
  }
}

static int number_columns = 0;
static AColumn* acolumn = nullptr;

// Reset observations between files, retaining command-line prevalence settings.
void
ResetFileScopeStaticParams() {
  for (int i = 0; i < number_columns; ++i) {
    acolumn[i].Reset();
  }
}

static int
fetch_prevalence_value(const const_IWSubstring& buffer, const int prevalence_column,
                       int& prevalence) {
  const_IWSubstring token;

  ColumnTokens tokens(buffer);
  for (int col = 0; tokens.Next(token, col == prevalence_column); ++col) {
    if (col != prevalence_column) {
      continue;
    }

    if (1.0 == prevalence_multiplier) {
      if (!token.numeric_value(prevalence) || prevalence < 0) {
        cerr << "Invalid prevalence value '" << token << "'\n";
        return 0;
      }
    } else {
      double tmp;
      if (!token.numeric_value(tmp) || tmp < 0.0) {
        cerr << "Invalid preference value '" << token << "'\n";
        return 0;
      }

      const double rounded = tmp * prevalence_multiplier + 0.4999;
      if (!std::isfinite(rounded) || rounded > std::numeric_limits<int>::max()) [[unlikely]] {
        cerr << "Scaled prevalence is too large: '" << token << "'\n";
        return 0;
      }
      prevalence = static_cast<int>(rounded);
    }

    return 1;
  }

  if (!tokens.Good()) {
    return 0;
  }
  cerr << "Never found prevalence column " << prevalence_column << '\n';

  return 0;
}

static int
average(const const_IWSubstring& buffer) {
  const_IWSubstring token;

  int col = 0;

  int found_match_this_record = 0;

  int prevalence = 1.0;

  if (prevalence_column >= 0) {
    if (!fetch_prevalence_value(buffer, prevalence_column, prevalence)) {
      return 0;
    }
    // This row represents no observations, including for percentile sampling
    // and special-value counts. Do not pass an empty update to Accumulator.
    if (prevalence == 0) {
      return 1;
    }
  }

  ColumnTokens tokens(buffer);
  while (tokens.Next(token, column_rx != nullptr || columns_to_process[col])) {
    if (column_rx) {
      if (iwre2::RE2PartialMatch(token, *column_rx)) {
        if (tokens.Next(token)) {
          if (!acolumn[0].extra(token, prevalence)) {
            return 0;
          }

          found_match_this_record = 1;
          break;
        } else {
          cerr << "No token following regular expression match '" << buffer << "'\n";
          return 0;
        }
      }
    } else if (columns_to_process[col]) {
      if (!acolumn[col].extra(token, prevalence)) {
        return 0;
      }

      found_match_this_record = 1;

      if (col >= highest_column_number_to_check) {
        break;
      }
    }

    col++;
  }

  if (!tokens.Good()) {
    return 0;
  }
  if (!found_match_this_record) {
    cerr << "Did not find any matching columns!!\n";
    return ok_no_matching_columns;
  }

  return 1;
}

static int
determine_descriptors_to_process(const const_IWSubstring& buffer) {
  const_IWSubstring token;
  int col = 0;

  int nw;
  if (CsvMode()) {
    std::vector<std::string_view> fields;
    const auto status = iwstring::ParseCsvRecord(buffer, word_delimeter, fields);
    if (status != iwstring::CsvParseResult::kSuccess) {
      cerr << "average: invalid CSV header: " << iwstring::CsvParseError(status) << '\n';
      return 0;
    }
    nw = fields.size();
  } else if (' ' == word_delimeter) {
    nw = buffer.nwords();
  } else {
    nw = buffer.nwords_single_delimiter(word_delimeter);
  }

  if (nw < 2) {
    cerr << "Must be at least two columns in a descriptor file\n";
    return 0;
  }

  // Descriptor positions belong to this file, not the previous header.
  columns_to_process.resize_keep_storage(0);
  highest_column_number_to_check = 0;
  delete [] acolumn;
  number_columns = nw;
  acolumn = new AColumn[nw];

  if (nullptr == acolumn) {
    cerr << "Cannot allocate " << col << " column data\n";
    return 0;
  }

  int matches_found = 0;

  resizable_array_p<IWString> d;

  ColumnTokens tokens(buffer);

  while (tokens.Next(token)) {
    if (iwre2::RE2PartialMatch(token, *descriptor_rx))
    //  cerr << "Examining header token '" << token << "'\n";
    {
      columns_to_process[col] = 1;
      matches_found++;

      highest_column_number_to_check = col;

      acolumn[col].set_name(token);

      if (verbose) {
        cerr << "Will process column " << (col + 1) << " descriptor '" << token << "'\n";
      }
    }

    col++;
  }

  if (!tokens.Good()) {
    return 0;
  }
  if (0 == matches_found) {
    cerr << "No descriptor names match '" << descriptor_rx->pattern() << "'\n";
    return 0;
  }

  return 1;
}

static int
assign_column_names(extending_resizable_array<int>& columns_to_process,
                    const const_IWSubstring& buffer) {
  ColumnTokens tokens(buffer);
  const_IWSubstring token;
  for (int col = 0; tokens.Next(token); ++col) {
    if (col < number_columns && columns_to_process[col]) {
      acolumn[col].set_name(token);
    }
  }
  return tokens.Good();
}

// Resolve the requested name independently for each input header. Numerical
// column specifications and the multiplier remain unchanged between files.
static bool
ResolvePrevalenceColumn(const const_IWSubstring& header) {
  ColumnTokens tokens(header);
  const_IWSubstring token;
  int col = 0;
  while (tokens.Next(token)) {
    if (token == prevalence_column_name) {
      if (prevalence_column >= 0) {
        cerr << "Ambiguous prevalence column '" << prevalence_column_name << "'\n";
        return false;
      }
      prevalence_column = col;
    }
    ++col;
  }
  if (!tokens.Good()) {
    return false;
  }
  if (prevalence_column < 0) {
    cerr << "No prevalence column named '" << prevalence_column_name << "' in header\n";
    return false;
  }
  return true;
}

static int
average(const char* fname, iwstring_data_source& input, std::ostream& output) {
  const_IWSubstring buffer;

  if (!prevalence_column_name.empty()) {
    prevalence_column = -1;
    if (skip_first_records == 0) {
      cerr << "A named prevalence column requires a header (-j, -d or -s)\n";
      return 0;
    }
  }

  for (int i = 0; i < skip_first_records; i++) {
    if (!input.next_record(buffer)) {
      cerr << "Cannot read skipped/header record " << (i + 1) << " from '" << fname << "'\n";
      return 0;
    }

    if (CsvMode() && input.lines_read() == 1 && buffer.starts_with("\xef\xbb\xbf")) {
      buffer.remove_leading_chars(3);
    }
    if (i == 0 && !prevalence_column_name.empty() && !ResolvePrevalenceColumn(buffer)) {
      cerr << "In '" << fname << "'\n";
      return 0;
    }

    if (descriptor_rx) {
      if (!determine_descriptors_to_process(buffer)) {
        cerr << "Invalid descriptor file header record\n";
        return 0;
      }
    } else if (is_descriptor_file) {
      if (!assign_column_names(columns_to_process, buffer)) {
        return 0;
      }
    }
  }

#ifdef SHOW_COLUMNS_TO_PROCESS
  for (int i = 0; i < columns_to_process.number_elements(); i++) {
    if (columns_to_process[i]) {
      cerr << "Will process column " << i << '\n';
    }
  }
#endif

  int rc = 1;

  while (input.next_record(buffer)) {
    if (CsvMode() && input.lines_read() == 1 && buffer.starts_with("\xef\xbb\xbf")) {
      buffer.remove_leading_chars(3);
    }
    lines_read++;

    if (!average(buffer)) {
      cerr << "Fatal error on line " << input.lines_read() << '\n';
      cerr << buffer << '\n';
      if (lines_read > 2) {
        rc = 0;
        break;
      } else {
        return 0;
      }
    }
  }

  Accumulator<double> global_accumulator;

  int n = columns_to_process.number_elements();

  if (n > 0) {
    int columns_processed = 0;

    for (int i = 0; i < n; i++) {
      if (0 == columns_to_process[i]) {
        continue;
      }

      AColumn& ci = acolumn[i];  // not const because Report uses a random number generator.

      if (0 == ci.n()) {
        continue;
      }

      if (write_file_name_as_first_token) {
        output << fname << ' ';
      }

      if (!write_column_number) {
        ;
      } else if (0 == ci.name().length()) {
        output << "column " << (i + 1) << '\n';
      }
      ci.Report(output);

      ci.update_global_accumulator(global_accumulator);
      columns_processed++;
    }

    if (columns_processed > 1) {
      if (write_file_name_as_first_token) {
        output << fname << ' ';
      }
      output << "Global: " << global_accumulator.n() << " values between "
             << static_cast<float>(global_accumulator.minval()) << " and "
             << static_cast<float>(global_accumulator.maxval()) << " ave "
             << static_cast<float>(global_accumulator.average()) << "\n";
    }
  } else if (acolumn[0].n() > 0) {
    acolumn[0].Report(output);
  }

  return rc;
}

static int
average(const char* fname, std::ostream& output) {
  iwstring_data_source input(fname);

  if (!input.good()) {
    cerr << "Cannot open '" << fname << "'\n";
    return 0;
  }

  return average(fname, input, output);
}

static std::unique_ptr<re2::RE2>
build_regular_expression_from_components(Command_Line& cl, char flag) {
  IWString tmp;

  int i = 0;
  const_IWSubstring d;
  while (cl.value(flag, d, i++)) {
    if (0 == tmp.length()) {
      tmp << "^(" << d;
    } else {
      tmp << "|" << d;
    }
  }

  tmp << ")$";

  re2::StringPiece string_piece(tmp.data(), tmp.length());
  return std::make_unique<re2::RE2>(string_piece);
}

static int
get_range_of_columns(const const_IWSubstring& cs, extending_resizable_array<int>& col) {
  const_IWSubstring r1, r2;
  if (!cs.split(r1, '-', r2) || 0 == r1.length() || 0 == r2.length()) {
    return 0;
  }

  int c1;
  if (!r1.numeric_value(c1) || c1 < 1) {
    cerr << "Invalid start of range '" << r1 << "'\n";
    return 0;
  }

  int c2;
  if (!r2.numeric_value(c2) || c2 < 1 || c2 < c1) {
    cerr << "Invalid end of range '" << r2 << "'\n";
    return 0;
  }

  c1--;
  c2--;

  for (int i = c1; i <= c2; i++) {
    col[i] = 1;
  }

  return 1;
}

static int
get_comma_separated_columns(const const_IWSubstring& cs,
                            extending_resizable_array<int>& col)

{
  const_IWSubstring token;
  int i = 0;

  while (cs.nextword(token, i, ',')) {
    //  cerr << "Token is '" << token << "'\n";
    if (token.contains('-')) {
      if (!get_range_of_columns(token, col)) {
        cerr << "Invalid range '" << token << "'\n";
        return 0;
      }
    } else {
      int c;
      if (!token.numeric_value(c) || c < 1) {
        cerr << "Invalid column specification '" << token << "'\n";
        return 0;
      }

      col[c - 1] = 1;
    }
  }

  return 1;
}

static int
fetch_columns(Command_Line& cl, char flag, extending_resizable_array<int>& col) {
  int i = 0;
  const_IWSubstring cs;
  while (cl.value(flag, cs, i++)) {
    if (cs.contains('-')) {
      if (!get_range_of_columns(cs, col)) {
        cerr << "Invalid range specification '" << cs << "'\n";
        return 0;
      }

      continue;
    }

    if (cs.contains(',')) {
      if (!get_comma_separated_columns(cs, col)) {
        cerr << "Invalid column specification(s) '" << cs << "'\n";
        return 0;
      }

      continue;
    }

    int c;
    if (!cs.numeric_value(c) || c < 1) {
      cerr << "Invalid column '" << cs << "'\n";
      return 0;
    }

    c--;

    col[c] = 1;
  }

  highest_column_number_to_check = col.number_elements();

  return col.number_elements();
}

static int
interpret_as_int_or_float(const const_IWSubstring p,
                          resizable_array<percentile_t>& percentiles) {
  int i;
  if (p.numeric_value(i) && i > 0 && i < 100) {
    percentiles.add(static_cast<percentile_t>(i));
    return 1;
  }

  percentile_t f;
  if (!p.numeric_value(f) || f < static_cast<percentile_t>(0) ||
      f > static_cast<percentile_t>(100)) {
    cerr << "Invalid percentile '" << p << "'\n";
    return 0;
  }

  percentiles.add(f);

  return 1;
}

static int
get_percentiles(resizable_array<percentile_t>& percentiles, const const_IWSubstring& p) {
  if (!p.contains(',')) {
    return interpret_as_int_or_float(p, percentiles);
  }

  const_IWSubstring token;
  int i = 0;
  while (p.nextword_single_delimiter(token, i, ',')) {
    if (0 == token.length()) {
      continue;
    }

    if (!interpret_as_int_or_float(token, percentiles)) {
      return 0;
    }
  }

  return 1;
}

static int
average(int argc, char** argv) {
  Command_Line cl(argc, argv, "Qvc:R:M:s:kd:y:wp:mjbutafr:e:gh:i:q");

  if (cl.unrecognised_options_encountered()) {
    cerr << "Unrecognised options encountered\n";
    usage(1);
  }

  verbose = cl.option_count('v');

  int specifications = 0;

  if (cl.option_present('c')) {
    specifications++;
  }

  if (cl.option_present('R')) {
    specifications++;
  }

  if (cl.option_present('d')) {
    specifications++;
  }

  if (0 == specifications) {
    columns_to_process[0] = 1;
  } else if (1 != specifications) {
    cerr << "Must have just one of -c, -d or -R options\n";
    usage(5);
  }

  if (cl.option_present('r') && cl.option_present('h')) {
    cerr << "Cannot combine bounded percentile sampling (-r) with prevalence (-h); "
            "omit -r for exact weighted percentiles\n";
    return 2;
  }

  if (cl.option_present('r'))  // must do before columns are allocated
  {
    if (!cl.value('r', value_buffer_size) || value_buffer_size < 10) {
      cerr << "The raw value buffer size (-r) option must be a sensible number of values "
              "to store\n";
      usage(2);
    }

    if (verbose) {
      cerr << "Percentiles computed from a sample of at most " << value_buffer_size
           << " values in the file\n";
    }
  }

  if (cl.option_present('e')) {
    const_IWSubstring t;
    for (auto i = 0; cl.value('e', t, i); ++i) {
      if (!get_percentiles(percentiles, t)) {
        cerr << "Invalid percentile specification '" << t << "'\n";
        return 2;
      }
    }
  }

  if (cl.option_present('q')) {
    quoted_tokens = 1;

    if (verbose) {
      cerr << "Column names may have quoted tokens\n";
    }
  }

  if (cl.option_present('c')) {
    if (!fetch_columns(cl, 'c', columns_to_process)) {
      return 4;
    }

    acolumn = new AColumn[columns_to_process.number_elements() + 1];
    number_columns = columns_to_process.number_elements() + 1;
  } else if (cl.option_present('R')) {
    const_IWSubstring r = cl.string_value('R');

    if (!iwre2::RE2Reset(column_rx, r)) {
      cerr << "Invalid column regexp '" << r << "'\n";
      return 6;
    }

    if (verbose) {
      cerr << "Will check columns that match '" << column_rx->pattern() << "'\n";
    }

    acolumn = new AColumn[1];
    number_columns = 1;
  } else if (cl.option_present('d')) {
    if (cl.option_count('d') > 1) {
      descriptor_rx = build_regular_expression_from_components(cl, 'd');
      if (!descriptor_rx->ok()) {
        cerr << "Invalid descriptor regular expression specifications (-d)\n";
        usage(5);
      }
    } else {
      const_IWSubstring d(cl.string_value('d'));

      if (cl.option_present('g')) {
        const re2::StringPiece string_piece(d.data(), d.length());
        descriptor_rx = std::make_unique<re2::RE2>(string_piece);
      } else {
        IWString drx;
        drx << '^' << d << '$';
        re2::StringPiece string_piece(drx.data(), drx.length());
        descriptor_rx = std::make_unique<re2::RE2>(string_piece);
      }

      if (!descriptor_rx->ok()) {
        cerr << "Invalid descriptor regexp '" << d << "'\n";
        return 2;
      }
    }
    if (verbose) {
      cerr << "Will check descriptors that match '" << descriptor_rx->pattern() << "'\n";
    }

    skip_first_records = 1;
  } else if (0 == specifications) {
    number_columns = 2;
    acolumn = new AColumn[2];
  } else {
    cerr << "Must specify either the -c or -R options\n";
    usage(6);
  }

  if (cl.option_present('h')) {
    const_IWSubstring h;
    bool have_column = false;
    for (int i = 0; cl.value('h', h, i); ++i) {
      if (h.starts_with("mult=")) {
        h.remove_leading_chars(5);
        if (!h.numeric_value(prevalence_multiplier) || prevalence_multiplier < 1.0) {
          cerr << "The prevalence column multiplier must be a number >= 1.0, '" << h
               << "' invalid\n";
          return 2;
        }

        if (verbose) {
          cerr << "Prevalence values multiplied by " << prevalence_multiplier
               << " to convert to counts\n";
        }
        continue;
      }
      if (have_column || h.empty()) {
        cerr << "Specify exactly one prevalence column with -h\n";
        return 2;
      }
      have_column = true;
      int col;
      if (h.numeric_value(col)) {
        if (col < 1) {
          cerr << "The prevalence column must be positive: '" << h << "'\n";
          return 2;
        }
        prevalence_column = col - 1;
      } else {
        prevalence_column_name = h;
      }
    }
    if (!have_column) {
      cerr << "A prevalence multiplier requires a column specified with -h\n";
      return 2;
    }
  }

  if (cl.option_present('m')) {
    write_as_xydy1dy2 = 1;
    if (verbose) {
      cerr << "Will write as x ave dy1 dy2 - for xmgrace\n";
    }
  }

  if (cl.option_present('b')) {
    brief_output = 1;

    if (verbose) {
      cerr << "Brief output only\n";
    }
  }

  if (cl.option_present('y')) {
    IWString tmp;
    cl.value('y', tmp);

    if (!char_name_to_char(tmp)) {
      cerr << "The word delimiter must be a single character, '" << tmp
           << "' is invalid\n";
      usage(4);
    }

    word_delimeter = tmp[0];

    if (verbose) {
      cerr << "Word delimiter '" << word_delimeter << "'\n";
    }
  } else if (cl.option_present('i')) {
    IWString tmp;
    cl.value('i', tmp);

    if (!char_name_to_char(tmp)) {
      cerr << "The word delimiter must be a single character, '" << tmp
           << "' is invalid\n";
      usage(4);
    }

    word_delimeter = tmp[0];

    if (verbose) {
      cerr << "Word delimiter '" << word_delimeter << "'\n";
    }
  } else if (cl.option_present('t')) {
    word_delimeter = '\t';
    if (verbose) {
      cerr << "Input assumed tab delimited\n";
    }
  }

  if (cl.option_present('Q')) {
    strict_csv = true;
    if (!cl.option_present('i') && !cl.option_present('y') && !cl.option_present('t')) {
      word_delimeter = ',';
    }
  }

  if (CsvMode() && iwstring::CsvCursor("", word_delimeter).status() !=
                       iwstring::CsvParseResult::kSuccess) {
    cerr << "CSV delimiters cannot be quote, CR, LF or NUL\n";
    return 1;
  }

  if (cl.option_present('a')) {
    take_absolute_value = 1;

    if (verbose) {
      cerr << "Will take average values\n";
    }
  }

  if (cl.option_present('w')) {
    ok_no_matching_columns = 1;

    if (verbose) {
      cerr << "Will ignore records where nothing matches the column specification(s)\n";
    }
  }

  if (cl.option_present('p')) {
    float p;
    if (!cl.value('p', p)) {
      cerr << "Invalid special number to monitor (-p option)\n";
      usage(4);
    }

    special_number = p;

    if (verbose) {
      cerr << "Will separately report the number of instances of " << p << '\n';
    }
  }

  if (cl.option_present('u')) {
    write_column_number = 0;

    if (verbose) {
      cerr << "Will not write column numbers\n";
    }
  }

  if (0 == cl.number_elements()) {
    cerr << "Insufficient arguments\n";
    usage(2);
  }

  if (cl.option_present('M')) {
    missing_value = cl.string_value('M');

    if (verbose) {
      cerr << "Missing value string '" << missing_value << "'\n";
    }
  }

  if (cl.option_present('s')) {
    if (!cl.value('s', skip_first_records) || skip_first_records < 0) {
      cerr << "Invalid value of the -s option\n";
      usage(8);
    }

    if (verbose) {
      cerr << "Will skip the first " << skip_first_records << " records in the file\n";
    }
  }

  if (cl.option_present('j')) {
    is_descriptor_file = 1;
    skip_first_records = 1;

    if (verbose) {
      cerr << "Will treat as a descriptor file\n";
    }
  }

  if (cl.option_present('k')) {
    ignore_bad_data = 1;

    if (verbose) {
      cerr << "Will ignore non-numeric input\n";
    }
  }

  if (cl.option_present('f')) {
    write_file_name_as_first_token = 1;

    if (verbose) {
      cerr << "First token of output is file name\n";
    }
  }

  int rc = 0;
  for (int i = 0; i < cl.number_elements(); i++) {
    if (verbose) {
      cerr << "Begin processing '" << cl[i] << "'\n";
    }

    if (!average(cl[i], std::cout)) {
      rc = i + 1;
      break;
    }

    ResetFileScopeStaticParams();
  }

  if (ignore_bad_data && invalid_data_records_skipped) {
    cerr << "Skipped " << invalid_data_records_skipped << " invalid data records\n";
  }

  if (number_columns) {  // Should always be true here.
    delete [] acolumn;
  }

  return rc;
}

int
main(int argc, char** argv) {
  prog_name = argv[0];

  int rc = average(argc, argv);

  return rc;
}
