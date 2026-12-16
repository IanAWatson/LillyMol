#ifndef FOUNDATIONAL_IWSTRING_CSV_H_
#define FOUNDATIONAL_IWSTRING_CSV_H_

#include <string_view>
#include <vector>

#include "Foundational/iwstring/iwstring.h"

namespace iwstring {

enum class CsvParseResult {
  kSuccess,
  kUnclosedQuote,
  kUnexpectedQuote,
  kCharactersAfterQuote,
  kUnexpectedNewline,
  kInvalidSeparator,
};

// Scan fields without allocating or modifying the record. The record's storage
// must remain alive and unchanged while the cursor or any returned view is used.
// Outer quotes are excluded from views; doubled quotes remain escaped. Use
// AppendDecodedCsvField only for fields whose decoded contents are needed.
// A blank record has one empty field, and a final separator yields an empty
// field. Whitespace is data. A final CR is accepted for line-oriented CRLF input.
class CsvCursor {
 private:
  std::string_view _record;
  char _separator;
  size_t _pos = 0;
  bool _done = false;
  CsvParseResult _status = CsvParseResult::kSuccess;

 public:
  explicit CsvCursor(const const_IWSubstring& record, char separator = ',');

  // Returns true for a field, false at end or on error (and clears field).
  // Inspect status() to distinguish normal end from an error. Callers may stop
  // early; the unvisited suffix is then not validated.
  bool Next(std::string_view& field);

  CsvParseResult
  status() const {
    return _status;
  }
};

// Validate an entire record and collect views. Does not copy field contents.
// Views borrow the record and exclude outer quotes, retaining doubled quotes.
// On failure fields is empty. As with CsvCursor, embedded CR/LF are allowed
// only inside quotes. A line-oriented reader must reject kUnclosedQuote or
// assemble complete records itself to support multiline CSV.
CsvParseResult ParseCsvRecord(const const_IWSubstring& record, char separator,
                              std::vector<std::string_view>& fields);
const char* CsvParseError(CsvParseResult result);

// Append the decoded contents of a validated field view, replacing each pair
// of quotes with one quote. Unescaped fields append directly. No storage is
// allocated except in the caller's output string.
void AppendDecodedCsvField(std::string_view field, IWString& output);

// Append one encoded field, quoting separators, quotes, CR and LF as needed.
// Append delimiters and record terminators separately. separator must not be
// a quote, CR, LF or NUL (the same restriction as ParseCsvRecord).
void AppendCsvField(const const_IWSubstring& field, char separator, IWString& output);

}  // namespace iwstring
#endif  // FOUNDATIONAL_IWSTRING_CSV_H_
