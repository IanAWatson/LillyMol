#include "Foundational/iwstring/csv.h"

#include "gtest/gtest.h"

namespace {
using iwstring::CsvParseResult;

struct CsvCase {
  const char* input;
  char separator;
  std::vector<const char*> expected;
};

class CsvTest : public testing::TestWithParam<CsvCase> {};

TEST_P(CsvTest, Decode) {
  const auto& data = GetParam();
  std::vector<std::string_view> fields;
  ASSERT_EQ(iwstring::ParseCsvRecord(data.input, data.separator, fields),
            CsvParseResult::kSuccess);
  ASSERT_EQ(fields.size(), data.expected.size());
  for (int i = 0; i < static_cast<int>(fields.size()); ++i) {
    IWString decoded;
    iwstring::AppendDecodedCsvField(fields[i], decoded);
    EXPECT_EQ(decoded, data.expected[i]);
  }
}

INSTANTIATE_TEST_SUITE_P(
    Records, CsvTest,
    testing::Values(CsvCase{"", ',', {""}}, CsvCase{",", ',', {"", ""}},
                    CsvCase{",a,,b,", ',', {"", "a", "", "b", ""}},
                    CsvCase{" a , b ", ',', {" a ", " b "}},
                    CsvCase{"a,b\r", ',', {"a", "b"}},
                    CsvCase{R"("a,b","c""d","")", ',', {"a,b", "c\"d", ""}},
                    CsvCase{R"("""",x)", ',', {"\"", "x"}},
                    CsvCase{"\"a\nb\rc\",x", ',', {"a\nb\rc", "x"}},
                    CsvCase{"a\t\"b\tc\"\t", '\t', {"a", "b\tc", ""}},
                    CsvCase{"a;\"b;c\"", ';', {"a", "b;c"}},
                    CsvCase{R"("C[C@H](N)O |&1:1,2|",example)",
                            ',',
                            {"C[C@H](N)O |&1:1,2|", "example"}}));

TEST(CsvErrors, RejectMalformedRecordsAndClearPartialOutput) {
  const std::vector<std::pair<const char*, CsvParseResult>> cases = {
      {"a,\"b", CsvParseResult::kUnclosedQuote},
      {"a,b\"c", CsvParseResult::kUnexpectedQuote},
      {"a,\"b\"x", CsvParseResult::kCharactersAfterQuote},
      {"a,\"b\" ", CsvParseResult::kCharactersAfterQuote},
      {"a,b\nc", CsvParseResult::kUnexpectedNewline},
      {"a,b\rc", CsvParseResult::kUnexpectedNewline},
  };
  std::vector<std::string_view> fields;
  for (const auto& [input, expected] : cases) {
    fields.emplace_back("old");
    EXPECT_EQ(iwstring::ParseCsvRecord(input, ',', fields), expected) << input;
    EXPECT_TRUE(fields.empty());
    EXPECT_STRNE(iwstring::CsvParseError(expected), "success");
  }
  for (char separator : {'"', '\r', '\n', '\0'}) {
    EXPECT_EQ(iwstring::ParseCsvRecord("a", separator, fields),
              CsvParseResult::kInvalidSeparator);
  }
}

TEST(CsvEncoding, RoundTrip) {
  const std::vector<IWString> originals = {"",     " a ",  "a,b", "a\"b",
                                           "a\nb", "a\rb", "\t",  "C|x|"};
  for (char separator : {',', '\t', ';'}) {
    IWString record;
    for (int i = 0; i < static_cast<int>(originals.size()); ++i) {
      if (i) {
        record << separator;
      }
      iwstring::AppendCsvField(originals[i], separator, record);
    }
    std::vector<std::string_view> fields;
    ASSERT_EQ(iwstring::ParseCsvRecord(record, separator, fields),
              CsvParseResult::kSuccess);
    ASSERT_EQ(fields.size(), originals.size());
    for (int i = 0; i < static_cast<int>(fields.size()); ++i) {
      IWString decoded;
      iwstring::AppendDecodedCsvField(fields[i], decoded);
      EXPECT_EQ(decoded, originals[i]);
    }
  }
}

TEST(CsvViews, BorrowRecordAndLeaveQuotesEscaped) {
  IWString record(R"(plain,"quoted,field","a""b",)");
  std::vector<std::string_view> fields;
  ASSERT_EQ(iwstring::ParseCsvRecord(record, ',', fields), CsvParseResult::kSuccess);
  ASSERT_EQ(fields.size(), 4u);
  EXPECT_EQ(fields[0], "plain");
  EXPECT_EQ(fields[1], "quoted,field");
  EXPECT_EQ(fields[2], "a\"\"b");
  EXPECT_EQ(fields[0].data(), record.rawchars());
  EXPECT_EQ(fields[1].data(), record.rawchars() + 7);
  EXPECT_EQ(fields[2].data(), record.rawchars() + 22);
  EXPECT_TRUE(fields[3].empty());
  // Earlier views remain valid after subsequent calls to Next().
  iwstring::CsvCursor cursor(record);
  std::string_view first, next;
  ASSERT_TRUE(cursor.Next(first));
  ASSERT_TRUE(cursor.Next(next));
  EXPECT_EQ(first, "plain");
}

TEST(CsvCursor, StopBeforeUnusedMalformedSuffix) {
  iwstring::CsvCursor cursor("CC,id,\"unfinished");
  std::string_view field;
  ASSERT_TRUE(cursor.Next(field));
  EXPECT_EQ(field, "CC");
  ASSERT_TRUE(cursor.Next(field));
  EXPECT_EQ(field, "id");
  EXPECT_EQ(cursor.status(), CsvParseResult::kSuccess);
  EXPECT_FALSE(cursor.Next(field));
  EXPECT_TRUE(field.empty());
  EXPECT_EQ(cursor.status(), CsvParseResult::kUnclosedQuote);
  EXPECT_FALSE(cursor.Next(field));
}

TEST(CsvCursor, EmptyFieldsAndEndOfRecord) {
  iwstring::CsvCursor cursor(",a,");
  std::string_view field;
  ASSERT_TRUE(cursor.Next(field));
  EXPECT_TRUE(field.empty());
  ASSERT_TRUE(cursor.Next(field));
  EXPECT_EQ(field, "a");
  ASSERT_TRUE(cursor.Next(field));
  EXPECT_TRUE(field.empty());
  EXPECT_FALSE(cursor.Next(field));
  EXPECT_TRUE(field.empty());
  EXPECT_EQ(cursor.status(), CsvParseResult::kSuccess);
}

}  // namespace
