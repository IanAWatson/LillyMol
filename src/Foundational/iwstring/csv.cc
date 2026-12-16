#include "Foundational/iwstring/csv.h"

namespace iwstring {

CsvCursor::CsvCursor(const const_IWSubstring& record, char separator)
    : _record(record.rawchars(), record.length()), _separator(separator) {
  if (separator == '"' || separator == '\r' || separator == '\n' || separator == '\0') {
    _status = CsvParseResult::kInvalidSeparator;
    _done = true;
  }
  if (!_record.empty() && _record.back() == '\r') {
    _record.remove_suffix(1);
  }
}

bool
CsvCursor::Next(std::string_view& field) {
  field = {};
  if (_done) {
    return false;
  }
  const auto fail = [this](CsvParseResult result) {
    _status = result;
    _done = true;
    return false;
  };
  const size_t length = _record.size();
  size_t start = _pos;
  size_t end;
  if (_pos < length && _record[_pos] == '"') {
    start = ++_pos;
    while (_pos < length) {
      if (_record[_pos] != '"') {
        ++_pos;
      } else if (_pos + 1 < length && _record[_pos + 1] == '"') {
        _pos += 2;
      } else {
        break;
      }
    }
    if (_pos == length) {
      return fail(CsvParseResult::kUnclosedQuote);
    }
    end = _pos++;
    if (_pos < length && _record[_pos] != _separator) {
      return fail(CsvParseResult::kCharactersAfterQuote);
    }
  } else {
    while (_pos < length && _record[_pos] != _separator) {
      if (_record[_pos] == '"') {
        return fail(CsvParseResult::kUnexpectedQuote);
      }
      if (_record[_pos] == '\r' || _record[_pos] == '\n') {
        return fail(CsvParseResult::kUnexpectedNewline);
      }
      ++_pos;
    }
    end = _pos;
  }
  field = _record.substr(start, end - start);
  if (_pos == length) {
    _done = true;
  } else {
    ++_pos;  // Keep a pending empty field after a trailing separator.
  }
  return true;
}

CsvParseResult
ParseCsvRecord(const const_IWSubstring& record, char separator,
               std::vector<std::string_view>& fields) {
  fields.clear();
  CsvCursor cursor(record, separator);
  std::string_view field;
  while (cursor.Next(field)) {
    fields.push_back(field);
  }
  if (cursor.status() != CsvParseResult::kSuccess) {
    fields.clear();
  }
  return cursor.status();
}

void
AppendDecodedCsvField(std::string_view field, IWString& output) {
  // Quotes within a validated field occur only as doubled quotes.
  size_t start = 0;
  size_t quote;
  while ((quote = field.find('"', start)) != std::string_view::npos) {
    output << field.substr(start, quote - start + 1);
    start = quote + 2;
  }
  output << field.substr(start);
}

const char*
CsvParseError(CsvParseResult result) {
  switch (result) {
    case CsvParseResult::kSuccess:
      return "success";
    case CsvParseResult::kUnclosedQuote:
      return "unclosed quoted field";
    case CsvParseResult::kUnexpectedQuote:
      return "quote inside an unquoted field";
    case CsvParseResult::kCharactersAfterQuote:
      return "characters after a closing quote";
    case CsvParseResult::kUnexpectedNewline:
      return "newline outside a quoted field";
    case CsvParseResult::kInvalidSeparator:
      return "invalid CSV separator";
  }
  return "unknown CSV error";
}

void
AppendCsvField(const const_IWSubstring& field, char separator, IWString& output) {
  if (!field.contains(separator) && !field.contains('"') && !field.contains('\r') &&
      !field.contains('\n')) {
    output << field;
    return;
  }
  output << '"';
  for (int i = 0; i < field.length(); ++i) {
    if (field[i] == '"') {
      output << '"';
    }
    output << field[i];
  }
  output << '"';
}

}  // namespace iwstring
