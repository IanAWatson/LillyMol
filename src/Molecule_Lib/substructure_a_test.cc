// Tests for substructure_atom

#include <string>
#include <filesystem>
#include <fstream>
#include <type_traits>
#include <utility>

#include "aromatic.h"
#include "substructure.h"
#include "target.h"
#include "molecule_to_query.h"

#include "gmock/gmock.h"
#include "gtest/gtest.h"
#include "google/protobuf/text_format.h"

namespace {

using testing::UnorderedElementsAre;

static_assert(!std::is_copy_constructible_v<Substructure_Atom>);
static_assert(!std::is_copy_assignable_v<Substructure_Atom>);
static_assert(!std::is_copy_constructible_v<Single_Substructure_Query>);
static_assert(!std::is_copy_assignable_v<Single_Substructure_Query>);
static_assert(!std::is_copy_constructible_v<Substructure_Query>);
static_assert(!std::is_copy_assignable_v<Substructure_Query>);

// For C(CC1)C1, the closure owner (atom 3) is placed before its partner
// (atom 2). Atom 2 must reject a missing closure while trying candidates,
// without relying on the complete-embedding validation.
void ExpectEarlyClosureCheck(Substructure_Query& query) {
  Substructure_Atom* partner = query.query_atom_with_initial_atom_number(2);
  Substructure_Atom* owner = query.query_atom_with_initial_atom_number(3);
  Substructure_Atom* parent = query.query_atom_with_initial_atom_number(1);
  ASSERT_NE(partner, nullptr);
  ASSERT_NE(owner, nullptr);
  ASSERT_NE(parent, nullptr);
  for (const auto& test : {std::pair{"CCCC", false}, std::pair{"C1CCC1", true}}) {
    Molecule molecule;
    ASSERT_TRUE(molecule.build_from_smiles(test.first));
    Molecule_to_Match target(&molecule);
    int used[4] = {0, 0, 0, 0};
    parent->set_hold(&target[0], used);
    owner->set_hold(&target[test.second ? 2 : 3], used);
    partner->prepare_for_matching(&target[0]);
    Query_Atoms_Matched matched;
    matched.add(parent);
    matched.add(owner);
    EXPECT_EQ(partner->move_to_next_match_from_current_anchor(used, matched), test.second);
    parent->recursive_release_hold();
    owner->recursive_release_hold();
  }
}

TEST(TestSubstructureAtom, EarlyClosureCheckFromSmarts) {
  Substructure_Query query;
  ASSERT_TRUE(query.create_from_smarts("C(CC1)C1"));
  ExpectEarlyClosureCheck(query);
}

TEST(TestSubstructureAtom, EarlyClosureCheckRespectsBondType) {
  Substructure_Query query;
  ASSERT_TRUE(query.create_from_smarts("C(CC=1)C1"));
  Molecule molecule;
  ASSERT_TRUE(molecule.build_from_smiles("C1CC=C1"));
  Molecule_to_Match target(&molecule);
  int used[4] = {0, 0, 0, 0};
  auto* parent = query.query_atom_with_initial_atom_number(1);
  auto* partner = query.query_atom_with_initial_atom_number(2);
  auto* owner = query.query_atom_with_initial_atom_number(3);
  parent->set_hold(&target[0], used);
  owner->set_hold(&target[2], used);
  partner->prepare_for_matching(&target[0]);
  Query_Atoms_Matched matched;
  matched.add(parent);
  matched.add(owner);
  const int found = partner->move_to_next_match_from_current_anchor(used, matched);
  EXPECT_TRUE(found);
  // Atom 1 is adjacent to the owner, but with the wrong bond type. Atom 3
  // satisfies both the parent bond and the double-bond ring closure.
  if (found) {
    EXPECT_EQ(partner->atom_number_matched(), 3);
  }
  parent->recursive_release_hold();
  owner->recursive_release_hold();
}

TEST(TestSubstructureAtom, EarlyClosureCheckFromExplicitProto) {
  SubstructureSearch::SubstructureQuery proto;
  ASSERT_TRUE(google::protobuf::TextFormat::ParseFromString(R"pb(
    query {
      query_atom { id: 0 atom_properties { atomic_number: 6 } }
      query_atom { id: 1 atom_properties { atomic_number: 6 } single_bond: 0 }
      query_atom { id: 2 atom_properties { atomic_number: 6 } single_bond: 1 }
      query_atom { id: 3 atom_properties { atomic_number: 6 } single_bond: 0 single_bond: 2 }
    }
  )pb", &proto));
  Substructure_Query query;
  ASSERT_TRUE(query.ConstructFromProto(proto));
  ExpectEarlyClosureCheck(query);
}

TEST(TestSubstructureAtom, EarlyClosureCheckFromLegacyQuery) {
  Substructure_Query source;
  ASSERT_TRUE(source.create_from_smarts("C(CC1)C1"));
  const auto path = std::filesystem::path(testing::TempDir()) / "branch_closure.qry";
  {
    std::ofstream output(path);
    ASSERT_TRUE(source.write_msi(output));
  }
  Substructure_Query query;
  ASSERT_TRUE(query.read(path.string().c_str()));
  ExpectEarlyClosureCheck(query);
  std::filesystem::remove(path);
}

TEST(TestSubstructureAtom, EarlySuccessfulMatchReleasesDescendantHolds) {
  Substructure_Query query;
  ASSERT_TRUE(query.create_from_smarts("C(CC1)C1"));
  query.set_max_matches_to_find(1);
  for (const char* smiles : {"C1CCC1", "C1CCC1", "CCCC", "CC1CCC1"}) {
    Molecule m;
    ASSERT_TRUE(m.build_from_smiles(smiles));
    const int matches = query.substructure_search(&m);
    EXPECT_EQ(matches != 0, std::string(smiles) != "CCCC");
    for (int i = 0; i < 4; ++i) {
      EXPECT_FALSE(query.query_atom_with_initial_atom_number(i)->is_matched());
    }
  }
}

TEST(TestSubstructureAtom, BranchClosuresBacktrackAndReuse) {
  Substructure_Query branch;
  Substructure_Query linear;
  ASSERT_TRUE(branch.create_from_smarts("C(CC1)C1"));
  ASSERT_TRUE(linear.create_from_smarts("C1CCC1"));
  for (int repeat = 0; repeat < 3; ++repeat) {
    for (const char* smiles : {"CCCC", "C1CCC1", "CC1CCC1", "C1CC1", "C1CCCC1",
                               "C1CCC1.CCCC", "CCC(C1CCC1)C1CCC1"}) {
      SCOPED_TRACE(smiles);
      Molecule m;
      ASSERT_TRUE(m.build_from_smiles(smiles));
      EXPECT_EQ(branch.substructure_search(&m), linear.substructure_search(&m));
    }
  }
}

TEST(TestSubstructureAtom, ClosuresFromMolecule) {
  Molecule ring;
  ASSERT_TRUE(ring.build_from_smiles("C1CCC1"));
  Molecule_to_Query_Specifications specifications;
  Substructure_Query query;
  ASSERT_TRUE(query.create_from_molecule(ring, specifications));
  Molecule chain;
  ASSERT_TRUE(chain.build_from_smiles("CCCC"));
  EXPECT_GT(query.substructure_search(&ring), 0u);
  EXPECT_EQ(query.substructure_search(&chain), 0u);
}

TEST(TestSubstructureAtom, TestOr) {
  const std::string string_proto = R"pb(
query {
  query_atom {
    id: 0
    atom_properties {
      atomic_number: 6
    }
    atom_properties {
      atomic_number: 7
      logical_operator: SS_OR
    }
  }
}
  )pb";

  SubstructureSearch::SubstructureQuery proto;
  ASSERT_TRUE(google::protobuf::TextFormat::ParseFromString(string_proto, &proto));
  Substructure_Query query;
  ASSERT_TRUE(query.ConstructFromProto(proto));

  Molecule m1;
  ASSERT_TRUE(m1.build_from_smiles("C"));
  EXPECT_EQ(query.substructure_search(&m1), 1u);

  Molecule m2;
  ASSERT_TRUE(m2.build_from_smiles("N"));
  EXPECT_EQ(query.substructure_search(&m2), 1u);
}

TEST(TestSubstructureAtom, TestAnd) {
  const std::string string_proto = R"pb(
query {
  query_atom {
    id: 0
    atom_properties {
      atomic_number: 6
    }
    atom_properties {
      aromatic: true
      logical_operator: SS_AND
    }
  }
}
  )pb";

  SubstructureSearch::SubstructureQuery proto;
  ASSERT_TRUE(google::protobuf::TextFormat::ParseFromString(string_proto, &proto));
  Substructure_Query query;
  ASSERT_TRUE(query.ConstructFromProto(proto));

  Molecule m1;
  ASSERT_TRUE(m1.build_from_smiles("C"));
  EXPECT_EQ(query.substructure_search(&m1), 0u);

  Molecule m2;
  ASSERT_TRUE(m2.build_from_smiles("c1ccccc1"));
  EXPECT_EQ(query.substructure_search(&m2), 6u);
}

TEST(TestSubstructureAtom, TestImpossibleAnd) {
  const std::string string_proto = R"pb(
query {
  query_atom {
    id: 0
    atom_properties {
      atomic_number: 6
    }
    atom_properties {
      atomic_number: 7
      logical_operator: SS_AND
    }
  }
}
  )pb";

  SubstructureSearch::SubstructureQuery proto;
  ASSERT_TRUE(google::protobuf::TextFormat::ParseFromString(string_proto, &proto));
  Substructure_Query query;
  ASSERT_TRUE(query.ConstructFromProto(proto));

  Molecule m1;
  ASSERT_TRUE(m1.build_from_smiles("C"));
  EXPECT_EQ(query.substructure_search(&m1), 0u);

  Molecule m2;
  ASSERT_TRUE(m2.build_from_smiles("CN"));
  EXPECT_EQ(query.substructure_search(&m2), 0u);

  Molecule m3;
  ASSERT_TRUE(m3.build_from_smiles("c1ccccc1"));
  EXPECT_EQ(query.substructure_search(&m3), 0u);

  Molecule m4;
  ASSERT_TRUE(m4.build_from_smiles("c1ncccc1"));
  EXPECT_EQ(query.substructure_search(&m4), 0u);
}

TEST(TestSubstructureAtom, TestXor) {
  const std::string string_proto = R"pb(
query {
  query_atom {
    id: 0
    atom_properties {
      atomic_number: 6
    }
    atom_properties {
      aromatic: true
      logical_operator: SS_XOR
    }
  }
}
  )pb";

  SubstructureSearch::SubstructureQuery proto;
  ASSERT_TRUE(google::protobuf::TextFormat::ParseFromString(string_proto, &proto));
  Substructure_Query query;
  ASSERT_TRUE(query.ConstructFromProto(proto));

  Molecule m1;
  ASSERT_TRUE(m1.build_from_smiles("C"));
  EXPECT_EQ(query.substructure_search(&m1), 1u);

  Molecule m2;
  ASSERT_TRUE(m2.build_from_smiles("c1ccccc1"));
  EXPECT_EQ(query.substructure_search(&m2), 0u);
}

}  // namespace
