#include "Foundational/iwstring/csv.h"

#include <filesystem>
#include <fstream>
#include <memory>
#include <sstream>

#include "istream_and_type.h"
#include "molecule.h"
#include "smiles.h"

#include "gtest/gtest.h"

namespace {
class MoleculeCsvTest : public testing::Test {
 protected:
  std::filesystem::path _directory;
  int _sequence = 0;

  void
  SetUp() override {
    _directory = std::filesystem::path(testing::TempDir()) / "molecule_csv_tests";
    std::filesystem::create_directories(_directory);
    Reset();
  }

  void
  Reset() {
    lillymol_csv::set_all_tokens_to_name(1);
    lillymol_csv::set_all_tokens_to_name(0);
    lillymol_csv::set_smiles_column(0);
    lillymol_csv::set_csv_separator(',');
    smiles::SetDiscernChemaxonSmilesExtensions(0);
  }

  void
  TearDown() override {
    Reset();
    std::filesystem::remove_all(_directory);
  }

  IWString
  Write(const char* text) {
    const auto path = _directory / (std::to_string(++_sequence) + ".csv");
    std::ofstream out(path, std::ios::binary);
    out << text;
    return IWString(path.string());
  }
};

TEST_F(MoleculeCsvTest, QuotedHeaderBomAndCxAnnotation) {
  lillymol_csv::set_smiles_column_name("SMILES");
  lillymol_csv::set_id_column_name("NAME");
  const auto fname = Write(
      "\xef\xbb\xbf\"NAME\",\"SMILES\",extra\r\n\r\n\"id,\"\"quoted\"\"\",\"C[C@H](F)Cl "
      "|&1:1,2|\",x\r\n");
  data_source_and_type<Molecule> input(FILE_TYPE_CSV, fname);
  std::unique_ptr<Molecule> m(input.next_molecule());
  ASSERT_NE(m, nullptr);
  EXPECT_EQ(m->natoms(), 4);
  EXPECT_EQ(m->name(), "id,\"quoted\"");
  ASSERT_EQ(m->number_records_text_info(), 1);
  EXPECT_EQ(m->text_info(0), "|&1:1,2|");
  Molecule copy(*m);
  EXPECT_EQ(copy.text_info(0), m->text_info(0));
  EXPECT_EQ(input.next_molecule(), nullptr);
  EXPECT_FALSE(input.stopped_because_of_error());
}

TEST_F(MoleculeCsvTest, IdentifierAfterSmilesParsing) {
  const auto fname = Write("SMILES,ID\nCC |&1:0|,correct\nCO,\n");
  data_source_and_type<Molecule> input(FILE_TYPE_CSV, fname);
  std::unique_ptr<Molecule> m(input.next_molecule());
  ASSERT_NE(m, nullptr);
  EXPECT_EQ(m->name(), "correct");
  m.reset(input.next_molecule());
  ASSERT_NE(m, nullptr);
  EXPECT_TRUE(m->name().empty());
}

TEST_F(MoleculeCsvTest, OpaqueAnnotationCanContainWhitespaceAndEscapedQuotes) {
  // Even -i chemaxon must not reinterpret the preserved CSV source metadata.
  smiles::SetDiscernChemaxonSmilesExtensions(1);
  const auto fname = Write("SMILES,ID\n\"CC |$a b;\"\"c\"\"$|\",id\n");
  data_source_and_type<Molecule> input(FILE_TYPE_CSV, fname);
  std::unique_ptr<Molecule> m(input.next_molecule());
  ASSERT_NE(m, nullptr);
  ASSERT_EQ(m->number_records_text_info(), 1);
  EXPECT_EQ(m->text_info(0), "|$a b;\"c\"$|");
  EXPECT_EQ(m->name(), "id");
}

TEST_F(MoleculeCsvTest, AllColumnsBeforeAndAfterSmiles) {
  lillymol_csv::set_smiles_column(1);
  lillymol_csv::set_all_tokens_to_name(1);
  const auto fname = Write("a,SMILES,b,c\none,CC,,\"two,three\"\n");
  data_source_and_type<Molecule> input(FILE_TYPE_CSV, fname);
  std::unique_ptr<Molecule> m(input.next_molecule());
  ASSERT_NE(m, nullptr);
  EXPECT_EQ(m->name(), "one,,two,three");
}

TEST_F(MoleculeCsvTest, ResolveNamesForEachFile) {
  lillymol_csv::set_smiles_column_name("SMILES");
  lillymol_csv::set_id_column_name("ID");
  data_source_and_type<Molecule> a(FILE_TYPE_CSV, Write("SMILES,ID\nCC,first\n"));
  std::unique_ptr<Molecule> m(a.next_molecule());
  ASSERT_NE(m, nullptr);
  EXPECT_EQ(m->name(), "first");
  data_source_and_type<Molecule> b(FILE_TYPE_CSV, Write("ID,SMILES\nsecond,CO\n"));
  m.reset(b.next_molecule());
  ASSERT_NE(m, nullptr);
  EXPECT_EQ(m->name(), "second");
  EXPECT_EQ(m->natoms(), 2);
  data_source_and_type<Molecule> c(FILE_TYPE_CSV, Write("ID,OTHER\nthird,CC\n"));
  EXPECT_EQ(c.next_molecule(), nullptr);
  EXPECT_TRUE(c.stopped_because_of_error());
}

TEST_F(MoleculeCsvTest, NumericColumnsOverrideNames) {
  lillymol_csv::set_smiles_column_name("not_present");
  lillymol_csv::set_smiles_column(0);
  lillymol_csv::set_id_column_name("not_present");
  lillymol_csv::set_id_column(1);
  data_source_and_type<Molecule> input(FILE_TYPE_CSV, Write("SMILES,ID\nCC,id\n"));
  std::unique_ptr<Molecule> m(input.next_molecule());
  ASSERT_NE(m, nullptr);
  EXPECT_EQ(m->name(), "id");
}

TEST_F(MoleculeCsvTest, RejectMissingOrAmbiguousHeaderNames) {
  for (const char* header : {"SMILES,OTHER\nCC,id\n", "OTHER,ID\nCC,id\n",
                             "SMILES,SMILES,ID\nCC,CO,id\n", "SMILES,ID,ID\nCC,a,b\n"}) {
    lillymol_csv::set_smiles_column_name("SMILES");
    lillymol_csv::set_id_column_name("ID");
    data_source_and_type<Molecule> input(FILE_TYPE_CSV, Write(header));
    EXPECT_EQ(input.next_molecule(), nullptr);
    EXPECT_TRUE(input.stopped_because_of_error());
  }
}

TEST_F(MoleculeCsvTest, HeaderErrorsCannotBeAllowedAsBadStructures) {
  lillymol_csv::set_id_column_name("ID");
  data_source_and_type<Molecule> input(FILE_TYPE_CSV, Write("SMILES,OTHER\nCC,id\n"));
  input.set_connection_table_errors_allowed(100);
  EXPECT_EQ(input.next_molecule(), nullptr);
  EXPECT_TRUE(input.stopped_because_of_error());
}

TEST_F(MoleculeCsvTest, RejectTruncatedRowsAndMalformedQuotes) {
  lillymol_csv::set_id_column(1);
  for (const char* text : {"SMILES,ID\nCC\n", "SMILES,ID\n\"CC\"x,id\n",
                           "SMILES,ID\n\"CC\nid\",name\n", "SMILES,ID\nCC |bad,id\n"}) {
    data_source_and_type<Molecule> input(FILE_TYPE_CSV, Write(text));
    EXPECT_EQ(input.next_molecule(), nullptr) << text;
    EXPECT_TRUE(input.stopped_because_of_error());
  }
}

TEST_F(MoleculeCsvTest, ReusedMoleculeDoesNotRetainPreviousAnnotation) {
  data_source_and_type<Molecule> input(FILE_TYPE_CSV,
                                       Write("SMILES,ID\nCC |x:1|,first\nCO,second\n"));
  Molecule m;
  ASSERT_TRUE(input.next_molecule(m));
  ASSERT_EQ(m.number_records_text_info(), 1);
  ASSERT_TRUE(input.next_molecule(m));
  EXPECT_EQ(m.number_records_text_info(), 0);
  EXPECT_EQ(m.name(), "second");
}

TEST_F(MoleculeCsvTest, PreserveFieldWhitespaceAndLeadingEmptyNameField) {
  data_source_and_type<Molecule> input(FILE_TYPE_CSV, Write("SMILES,ID\nCC,  name  \n"));
  std::unique_ptr<Molecule> m(input.next_molecule());
  ASSERT_NE(m, nullptr);
  EXPECT_EQ(m->name(), "  name  ");
  lillymol_csv::set_smiles_column(1);
  lillymol_csv::set_all_tokens_to_name(1);
  data_source_and_type<Molecule> other(FILE_TYPE_CSV,
                                       Write("ID,SMILES,extra\n,CC,last\n"));
  m.reset(other.next_molecule());
  ASSERT_NE(m, nullptr);
  EXPECT_EQ(m->name(), ",last");
}

TEST_F(MoleculeCsvTest, OpenCsvAfterDefaultConstructionPreservesWhitespace) {
  data_source_and_type<Molecule> input;
  IWString fname = Write("SMILES,ID\nCC,  name  \n");
  ASSERT_TRUE(input.do_open(fname.null_terminated_chars(), FILE_TYPE_CSV));
  std::unique_ptr<Molecule> m(input.next_molecule());
  ASSERT_NE(m, nullptr);
  EXPECT_EQ(m->name(), "  name  ");
}

TEST_F(MoleculeCsvTest, TabSeparatedInputAndEmptyPhysicalRecords) {
  lillymol_csv::set_csv_separator('\t');
  data_source_and_type<Molecule> input(
      FILE_TYPE_CSV, Write("\r\nSMILES\tID\r\n\r\nCC\t\"a\tb\"\r\n\r\n"));
  std::unique_ptr<Molecule> m(input.next_molecule());
  ASSERT_NE(m, nullptr);
  EXPECT_EQ(m->name(), "a\tb");
  EXPECT_EQ(input.next_molecule(), nullptr);
  EXPECT_FALSE(input.stopped_because_of_error());
}

TEST_F(MoleculeCsvTest, IgnoreUnusedMalformedColumnsAfterSmilesAndId) {
  for (const char* text : {"SMILES,ID,unused\nCC,id,\"unfinished\n",
                           "SMILES,ID,unused\nCC,id,bad\"quote\n"}) {
    data_source_and_type<Molecule> input(FILE_TYPE_CSV, Write(text));
    std::unique_ptr<Molecule> m(input.next_molecule());
    ASSERT_NE(m, nullptr);
    EXPECT_EQ(m->name(), "id");
    EXPECT_EQ(input.next_molecule(), nullptr);
    EXPECT_FALSE(input.stopped_because_of_error());
  }
}

TEST_F(MoleculeCsvTest, ValidateColumnsBeforeRequiredFieldsAndAllColumnsMode) {
  lillymol_csv::set_smiles_column(2);
  data_source_and_type<Molecule> before(FILE_TYPE_CSV,
                                        Write("unused,ID,SMILES\nbad\"quote,id,CC\n"));
  EXPECT_EQ(before.next_molecule(), nullptr);
  EXPECT_TRUE(before.stopped_because_of_error());
  lillymol_csv::set_smiles_column(0);
  lillymol_csv::set_all_tokens_to_name(1);
  data_source_and_type<Molecule> all(FILE_TYPE_CSV,
                                     Write("SMILES,ID,unused\nCC,id,\"unfinished\n"));
  EXPECT_EQ(all.next_molecule(), nullptr);
  EXPECT_TRUE(all.stopped_because_of_error());
}

TEST_F(MoleculeCsvTest, HeaderNamesWithEscapedQuotes) {
  lillymol_csv::set_smiles_column_name("S\"MILES");
  lillymol_csv::set_id_column_name("I\"D");
  data_source_and_type<Molecule> input(FILE_TYPE_CSV,
                                       Write("\"I\"\"D\",\"S\"\"MILES\"\nname,CC\n"));
  std::unique_ptr<Molecule> m(input.next_molecule());
  ASSERT_NE(m, nullptr);
  EXPECT_EQ(m->name(), "name");
}

TEST_F(MoleculeCsvTest, WriterEscapesAndDoesNotReattachSourceAnnotation) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("CC"));
  m.set_name("a,\"quoted\"");
  m.add_extra_text_info("|&1:0,1|");
  std::ostringstream out;
  ASSERT_TRUE(m.write_molecule_csv(out));
  EXPECT_EQ(out.str(), "CC,\"a,\"\"quoted\"\"\"\n");
  data_source_and_type<Molecule> input(FILE_TYPE_CSV,
                                       Write(("SMILES,ID\n" + out.str()).c_str()));
  std::unique_ptr<Molecule> read(input.next_molecule());
  ASSERT_NE(read, nullptr);
  EXPECT_EQ(read->name(), m.name());
  EXPECT_EQ(read->number_records_text_info(), 0);
}
}  // namespace
