// Tests for substructure ring specifiers

#include <string>

#include "gmock/gmock.h"
#include "gtest/gtest.h"
#include "google/protobuf/text_format.h"

#include "Molecule_Lib/substructure.h"

namespace {

struct Data {
  IWString smiles;
  std::string proto;
  uint32_t nhits;
};

class TestRingSys: public testing::TestWithParam<Data> {
  protected:
    IWString _smiles;
    Molecule _mol;
    SubstructureSearch::SubstructureQuery _proto;
    Substructure_Query _query;
};

// Repeatedly used as parameter inputs.
const std::string f_env_query = R"pb(
query {
  smarts: "F-[/IWgid8c]"
  hits_needed: 1
  ring_specifier {
    base {
      environment: "2a-[$(N(=O)=O),$(C#N)]"
      set_global_id: 8
    }
  }
}
)pb";

const std::string f_no_operator_env_query = R"pb(
query {
  smarts: "F-[/IWgid8c]"
  hits_needed: 1
  ring_specifier {
    base {
      environment: "a-N(=O)=O"
      set_global_id: 8
    }
    aromatic: 1
  }
  ring_specifier {
    base {
      environment: "a-C#N"
      set_global_id: 8
    }
    aromatic: 1
  }
}
)pb";

const std::string f_or_operator_env_query = R"pb(
query {
  smarts: "F-[/IWgid8c]"
  hits_needed: 1
  ring_specifier {
    base {
      environment: "a-N(=O)=O"
      set_global_id: 8
    }
    aromatic: 1
  }
  ring_specifier {
    base {
      environment: "a-C#N"
      set_global_id: 8
    }
    aromatic: 1
  }
  ring_specification_logexp: SS_OR
}
)pb";

const std::string f_xor_operator_env_query = R"pb(
query {
  smarts: "F-[/IWgid8c]"
  hits_needed: 1
  ring_specifier {
    base {
      environment: "a-N(=O)=O"
      set_global_id: 8
    }
    aromatic: 1
  }
  ring_specifier {
    base {
      environment: "a-C#N"
      set_global_id: 8
    }
    aromatic: 1
  }
  ring_specification_logexp: SS_XOR
}
)pb";

const std::string f_lpand_operator_env_query = R"pb(
query {
  smarts: "F-[/IWgid8c]"
  hits_needed: 1
  ring_specifier {
    base {
      environment: "a-N(=O)=O"
      set_global_id: 8
    }
    aromatic: 1
  }
  ring_specifier {
    base {
      environment: "a-C#N"
      set_global_id: 8
    }
    aromatic: 1
  }
  ring_specification_logexp: SS_LP_AND
}
)pb";

const std::string f_complex_environment = R"pb(
query {
  smarts: "F-[/IWgid8c]"
  hits_needed: 1
  ring_specifier {
    base {
      environment: "1a-[O,N]&&2a-C"
      set_global_id: 8
    }
    aromatic: 1
  }
}
)pb";

const std::string f_arom = R"pb(
query {
  smarts: "F"
  ring_specifier {
    aromatic: 1
  }
}
)pb";

const std::string ring_size = R"pb(
query {
  ring_specifier {
    ring_size: 3
    ring_size: 5
  }
}
)pb";

const std::string fused_0 = R"pb(
query {
  ring_specifier {
    fused: 0
  }
}
)pb";

const std::string min_fused = R"pb(
query {
  ring_specifier {
    min_fused: 1
  }
}
)pb";

const std::string f_ring_size = R"pb(
query {
  smarts: "F-[/IWgid8c]"
  hits_needed: 2
  ring_specifier {
    base {
      set_global_id: 8
    }
    aromatic: 1
    ring_size: 6
  }
}
)pb";

const std::string heteroatom_count = R"pb(
query {
  ring_specifier {
    base {
      heteroatom_count: 1
    }
  }
}
)pb";

const std::string attached_heteroatom_count = R"pb(
query {
  ring_specifier {
    base {
      attached_heteroatom_count: 2
    }
  }
}
)pb";

const std::string ncon = R"pb(
query {
  ring_specifier {
    base {
      ncon: 2
    }
  }
}
)pb";

const std::string all_hits_in_same_fragment = R"pb(
query {
  ring_specifier {
    base {
      hits_needed: 2
      all_hits_in_same_fragment: true
    }
    ring_size: 3
  }
}
)pb";

const std::string atoms_with_pi_electrons = R"pb(
query {
  ring_specifier {
    base {
      atoms_with_pi_electrons: 1
    }
    ring_size: 3
  }
}
)pb";

const std::string fully_saturated_atoms = R"pb(
query {
  ring_specifier {
    base {
      fully_saturated_atoms: 1
    }
  }
}
)pb";

const std::string fully_saturated_atoms_8 = R"pb(
query {
  ring_specifier {
    base {
      fully_saturated_atoms: 8
    }
  }
}
)pb";

const std::string two_ring_sys = R"pb(
query {
  name: "Cl/F -> 2 EWD"
  smarts: "[Cl,F]-[/IWgid8c].[/IWgid8a]!@[/IWgid9a]"
  unique_embeddings_only: true

  ring_system_specifier {
    base {
      set_global_id: 8
      environment: "1a-[F,Cl]"
    }
  }

  ring_system_specifier {
    base {
      set_global_id: 9
      environment: "a-!@a&&0[/IWgid8a]"
    }
    min_aromatic_ring_count: 1
  }
}
)pb";

const std::string environment_sets_global_id_single_atom = R"pb(
query {
  ring_specifier {
    base {
      max_heteroatom_count: 0
      environment_sets_global_id: true
      set_global_id: 2
      environment: "cO"
      max_ncon: 1
    }
    fused: 0
    aromatic: true
  }
  smarts: "[/IWgid2O]"
}
)pb";

const std::string environment_sets_global_id_two_atoms = R"pb(
query {
  ring_specifier {
    base {
      max_heteroatom_count: 0
      environment_sets_global_id: true
      set_global_id: 2
      environment: "cOC"
      max_ncon: 1
    }
    fused: 0
    aromatic: true
  }
  smarts: "[/IWgid2R0]"
}
)pb";

const std::string environment_sets_global_id_branched = R"pb(
query {
  ring_specifier {
    base {
      max_heteroatom_count: 0
      environment_sets_global_id: true
      set_global_id: 2
      environment: "C(C)O"
    }
    fused: 0
    aromatic: false
  }
  smarts: "[/IWgid2R0]"
}
)pb";

const std::string substituent_sets_global_id = R"pb(
query {
]
)pb";

const std::string smarts_no_match_global_id = R"pb(
query {
  ring_specifier {
    base {
      set_global_id: 1
    }
    aromatic: 1
  }
  smarts: "[/IWgid-1R]"
}
)pb";


// By default repeated Substituent specifications must match distinct
// sidechains. Phenol has only one sidechain, so the second specification
// cannot reuse the phenolic oxygen matched by the first.
const std::string multiple_substituents_match_one_sidechain = R"pb(
query {
  ring_specifier {
    base {
      set_global_id: 1
      substituent {
        length: 1
        heteroatom_count: 1
      }
      substituent {
        length: 1
        required_smarts: "[OD1]"
      }
    }
    aromatic: 1
  }
}
)pb";

// The legacy sidechain-sharing behaviour remains available as an explicit
// opt-out.
const std::string multiple_substituents_can_share_one_sidechain = R"pb(
query {
  ring_specifier {
    base {
      set_global_id: 1
      substituents_must_match_distinct_sidechains: false
      substituent {
        length: 1
        heteroatom_count: 1
      }
      substituent {
        length: 1
        required_smarts: "[OD1]"
      }
    }
    aromatic: 1
  }
}
)pb";

// But now we insist that the two substituents match different sidechains
// It should not match phenol, but should match catechol
const std::string multiple_substituents_matched_separately = R"pb(
query {
  ring_specifier {
    base {
      set_global_id: 1
      substituent {
        length: 1
        heteroatom_count: 1
        set_global_id: 2
      }
      substituent {
        length: 1
        required_smarts: "[/IWgid-2OD1]"
        set_global_id: 3
      }
    }
    aromatic: 1
  }
  smarts: "[/IWgid1c].[/IWgid2R0].[/IWgid3R0]"
}
)pb";

TEST_P(TestRingSys, TestOperators) {
  const auto params = GetParam();
  ASSERT_TRUE(_mol.build_from_smiles(params.smiles));
  ASSERT_TRUE(google::protobuf::TextFormat::ParseFromString(params.proto, &_proto));
  ASSERT_TRUE(_query.ConstructFromProto(_proto));
  //std::cerr << "Testing " << params.smiles << ' ' << params.proto << "\n expecting " << params.nhits << '\n';
  EXPECT_EQ(_query.substructure_search(&_mol), params.nhits) << "smiles " << params.smiles;
}
INSTANTIATE_TEST_SUITE_P(TestRingSys, TestRingSys, testing::Values(
  Data{"Fc1ccccc1", f_env_query, 0},
  Data{"Fc1c(N(=O)=O)cccc1", f_env_query, 0},
  Data{"Fc1cc(N(=O)=O)ccc1", f_env_query, 0},
  Data{"Fc1ccc(N(=O)=O)cc1", f_env_query, 0},
  Data{"Fc1c(C#N)cccc1", f_env_query, 0},
  Data{"Fc1cc(C#N)ccc1", f_env_query, 0},
  Data{"Fc1ccc(C#N)cc1", f_env_query, 0},
  Data{"Fc1cc(O)c(C#N)cc1", f_env_query, 0},
  Data{"Fc1cc(C#N)c(C#N)cc1", f_env_query, 1},
  Data{"Fc1cc(N(=O)=O)c(C#N)cc1", f_env_query, 1},
  Data{"Fc1cc(N(=O)=O)c(N(=O)=O)cc1", f_env_query, 1},
  Data{"Fc1c(F)c(N(=O)=O)c(N(=O)=O)cc1", f_env_query, 0},
  Data{"Fc1c(C#N)c(N(=O)=O)c(N(=O)=O)cc1", f_env_query, 0},

  Data{"Fc1ccccc1", f_no_operator_env_query, 0},
  Data{"Fc1c(N(=O)=O)cccc1", f_no_operator_env_query, 0},
  Data{"Fc1c(C#N)cccc1", f_no_operator_env_query, 0},
  Data{"Fc1c(C#N)c(C#N)ccc1", f_no_operator_env_query, 0},
  Data{"Fc1c(C#N)c(N(=O)=O)ccc1", f_no_operator_env_query, 1},
  Data{"Fc1c(C#N)c(N(=O)=O)cc(C#N)c1", f_no_operator_env_query, 1},

  Data{"Fc1ccccc1", f_or_operator_env_query, 0},
  Data{"Fc1ccc(C#N)cc1", f_or_operator_env_query, 1},
  Data{"Fc1ccc(N(=O)=O)cc1", f_or_operator_env_query, 1},
  Data{"Fc1c(N(=O)=O)cc(N(=O)=O)cc1", f_or_operator_env_query, 1},
  Data{"Fc1c(N(=O)=O)cc(C#N)cc1", f_or_operator_env_query, 1},

  Data{"Fc1ccccc1", f_xor_operator_env_query, 0},
  Data{"Fc1ccc(C#N)cc1", f_xor_operator_env_query, 1},
  Data{"Fc1ccc(N(=O)=O)cc1", f_xor_operator_env_query, 1},
  Data{"Fc1c(N(=O)=O)cc(N(=O)=O)cc1", f_xor_operator_env_query, 1},
  Data{"Fc1c(C#N)cc(C#N)cc1", f_xor_operator_env_query, 1},
  Data{"Fc1c(N(=O)=O)cc(C#N)cc1", f_xor_operator_env_query, 0},

  Data{"Fc1ccccc1", f_lpand_operator_env_query, 0},
  Data{"Fc1ccc(C#N)cc1", f_lpand_operator_env_query, 0},
  Data{"Fc1ccc(N(=O)=O)cc1", f_lpand_operator_env_query, 0},
  Data{"Fc1c(N(=O)=O)cc(N(=O)=O)cc1", f_lpand_operator_env_query, 0},
  Data{"Fc1c(C#N)cc(N(=O)=O)cc1", f_lpand_operator_env_query, 1},
  Data{"Fc1c(C#N)c(C#N)c(N(=O)=O)cc1", f_lpand_operator_env_query, 1},

  Data{"Fc1ccccc1", f_complex_environment, 0},
  Data{"Fc1c(O)cccc1", f_complex_environment, 0},
  Data{"Fc1c(O)cc(N)cc1", f_complex_environment, 0},
  Data{"Fc1c(O)c(N)c(F)cc1", f_complex_environment, 0},
  Data{"Fc1c(O)cc(C)cc1", f_complex_environment, 0},
  Data{"Fc1c(O)c(C)c(C)cc1", f_complex_environment, 1},
  Data{"Fc1c(N)c(C)c(C)cc1", f_complex_environment, 1},
  Data{"Fc1c(C)c(C)c(C)cc1", f_complex_environment, 0},

  Data{"C1CC1", ring_size, 1},
  Data{"C1CCC1", ring_size, 0},
  Data{"C1CCCC1", ring_size, 1},
  Data{"C1CCCCC1", ring_size, 0},
  Data{"C1CCCCCC1", ring_size, 0},

  Data{"C1CC1", fused_0, 1},
  Data{"C12CC1C2", fused_0, 0},

  Data{"C1CC1", heteroatom_count, 0},
  Data{"C1NC1", heteroatom_count, 1},
  Data{"C1NO1", heteroatom_count, 0},

  Data{"C1CC1", attached_heteroatom_count, 0},
  Data{"C1CC1F", attached_heteroatom_count, 0},
  Data{"FC1CC1F", attached_heteroatom_count, 1},
  Data{"FC1C(F)C1F", attached_heteroatom_count, 0},

  Data{"C1CC1", ncon, 0},
  Data{"C1CC1F", ncon, 0},
  Data{"FC1CC1F", ncon, 1},
  Data{"FC1C(F)C1F", ncon, 0},

  Data{"C1CC1", atoms_with_pi_electrons, 0},
  Data{"C1CC1=O", atoms_with_pi_electrons, 1},
  Data{"C1CCC1=O", atoms_with_pi_electrons, 0},
  Data{"O=C1CC1=O", atoms_with_pi_electrons, 0},

  Data{"O=C1CC1=O", fully_saturated_atoms, 1},
  Data{"O=C1CCC1=O", fully_saturated_atoms, 0},
  Data{"C1=CCCCCCCCC1", fully_saturated_atoms_8, 1},

  Data{"C1CC1", all_hits_in_same_fragment, 0},
  Data{"C1CC1CC1CC1", all_hits_in_same_fragment, 1},
  Data{"C12CC1C2", all_hits_in_same_fragment, 1},
  Data{"C1CC1.C1CC1", all_hits_in_same_fragment, 0},

  Data{"C1CC1", min_fused, 0},
  Data{"C12CC1C2", min_fused, 1},
  // Note that global conditions do NOT report numeric matches. Change sometime?
  Data{"C123CC1C2CC3", min_fused, 1},

  Data{"Fc1ccccc1", f_ring_size, 0},
  Data{"Fc1cc(F)ccc1", f_ring_size, 2},
  Data{"FC1CC(F)CCC1", f_ring_size, 0},
  Data{"FC1CC(F)C1", f_ring_size, 0},

  Data{"OC(=O)c1ccc(cc1F)c2ccccc2[N+](=O)[O-]", two_ring_sys, 1},

  Data{"Oc1ccccc1 phenol", environment_sets_global_id_single_atom, 1},
  Data{"COc1ccccc1 methoxy", environment_sets_global_id_two_atoms, 2},
  Data{"OC1(C)CCC1 branched", environment_sets_global_id_branched, 2},

  Data{"c1ccccc1C1CC1", smarts_no_match_global_id, 3},

  Data{"Oc1ccccc1", multiple_substituents_match_one_sidechain, 0},
  Data{"Oc1ccccc1", multiple_substituents_can_share_one_sidechain, 1},

  Data{"Oc1ccccc1", multiple_substituents_matched_separately, 0}

));

const std::string ring_includes_carbonyl = R"pb(
query {
  smarts: "[/IWgid1]"
  compress_embeddings: true
  ring_system_specifier {
    base {
      environment: "C"
      set_global_id: 1
      ring_extends_to_carbonyl: true
    }
  }
}
)pb";

const std::string ring_systems_span_spiro2 = R"pb(
query {
  smarts: "[/IWgid1]"
  compress_embeddings: true
  ring_system_specifier {
    rings_in_system: 2
    ring_systems_extend_across_spiro_fusions: true
    base {
      environment: "C"
      set_global_id: 1
    }
  }
}
)pb";

const std::string ring_systems_span_spiro3 = R"pb(
query {
  smarts: "[/IWgid1]"
  compress_embeddings: true
  ring_system_specifier {
    rings_in_system: 3
    ring_systems_extend_across_spiro_fusions: true
    base {
      environment: "C"
      set_global_id: 1
    }
  }
}
)pb";

const std::string ring_systems_substituent_len_2 = R"pb(
query {
  smarts: "[/IWgid1]"
  ring_system_specifier {
    rings_in_system: 2
    base {
      substituent {
        length: 2
        set_global_id: 1
      }
    }
  }
}
)pb";

const std::string ring_spiro_count0 = R"pb(
query {
  ring_specifier {
    spiro_fusion_count: 0
    base {
      set_global_id: 1
    }
  }
  smarts: "[/IWgid1]"
}
)pb";

const std::string ring_spiro_count1 = R"pb(
query {
  ring_specifier {
    spiro_fusion_count: 1
    base {
      set_global_id: 1
    }
  }
  smarts: "[/IWgid1]"
}
)pb";


class TestRingSysCarbonyl: public testing::TestWithParam<Data> {
  protected:
    IWString _smiles;
    Molecule _mol;
    SubstructureSearch::SubstructureQuery _proto;
    Substructure_Query _query;
    Substructure_Results _sresults;
};

TEST_P(TestRingSysCarbonyl, TestMatches) {
  const auto params = GetParam();
  ASSERT_TRUE(_mol.build_from_smiles(params.smiles));
  ASSERT_TRUE(google::protobuf::TextFormat::ParseFromString(params.proto, &_proto));
  ASSERT_TRUE(_query.ConstructFromProto(_proto));
  // std::cerr << "Testing " << params.smiles << ' ' << params.proto << "\n expecting " << params.nhits << '\n';
  ASSERT_GT(_query.substructure_search(&_mol, _sresults), 0u);
  EXPECT_EQ(_sresults.embedding(0)->size(), params.nhits);
}
// Note that only tests that generate matches can be tested here.
INSTANTIATE_TEST_SUITE_P(TestRingSysCarbonyl, TestRingSysCarbonyl, testing::Values(
  Data{"C1CC1", ring_includes_carbonyl, 3},
  Data{"O=C1CC1", ring_includes_carbonyl, 4},
  Data{"O=C1CC1=N", ring_includes_carbonyl, 5},
  Data{"O=C1C(C)C1=N", ring_includes_carbonyl, 5},
  Data{"C1C2CC12", ring_includes_carbonyl, 4},
  Data{"O=C1C2CC12", ring_includes_carbonyl, 5},
  Data{"O=C1C2C(=O)C12", ring_includes_carbonyl, 6},
  Data{"S=C1C2C(=O)C12", ring_includes_carbonyl, 6},

  //Data{"C1CC1C1CC1", ring_systems_span_spiro2, 0}
  Data{"CC1C2CC12", ring_systems_span_spiro2, 4},  // not spiro fused
  Data{"c1ccccc1C1CC12CC2", ring_systems_span_spiro2, 5},
  Data{"c1ccccc1C1CC12CC23CC3", ring_systems_span_spiro3, 7},
  Data{"c1ccccc1C1CC12C3CCC23", ring_systems_span_spiro3, 7},

  Data{"C1CC1C1CC1", ring_spiro_count0, 1},
  Data{"C12(CC1)CC2", ring_spiro_count1, 1}
));

// When a ring extends to carbonyl, the terminal =O, =N, =S attached to the ring are part
// of the ring, so ncon does not count them. Only ncon is tested here, so the match
// count is the number of ring atoms with the global id, plus the carbonyl atoms for
// ring_system_specifier, which is the only one that extends to carbonyl. Zero means
// no match.
const std::string sys_ncon0 = R"pb(
query {
  smarts: "[/IWgid1]"
  compress_embeddings: true
  ring_system_specifier {
    base {
      ncon: 0
      set_global_id: 1
    }
  }
}
)pb";

const std::string sys_ncon0_carbonyl = R"pb(
query {
  smarts: "[/IWgid1]"
  compress_embeddings: true
  ring_system_specifier {
    base {
      ncon: 0
      set_global_id: 1
      ring_extends_to_carbonyl: true
    }
  }
}
)pb";

const std::string sys_ncon1 = R"pb(
query {
  smarts: "[/IWgid1]"
  compress_embeddings: true
  ring_system_specifier {
    base {
      ncon: 1
      set_global_id: 1
    }
  }
}
)pb";

const std::string sys_ncon1_carbonyl = R"pb(
query {
  smarts: "[/IWgid1]"
  compress_embeddings: true
  ring_system_specifier {
    base {
      ncon: 1
      set_global_id: 1
      ring_extends_to_carbonyl: true
    }
  }
}
)pb";

const std::string sys_ncon2 = R"pb(
query {
  smarts: "[/IWgid1]"
  compress_embeddings: true
  ring_system_specifier {
    base {
      ncon: 2
      set_global_id: 1
    }
  }
}
)pb";

const std::string ring_ncon1 = R"pb(
query {
  smarts: "[/IWgid1]"
  compress_embeddings: true
  ring_specifier {
    base {
      ncon: 1
      set_global_id: 1
    }
  }
}
)pb";

const std::string ring_ncon1_carbonyl = R"pb(
query {
  smarts: "[/IWgid1]"
  compress_embeddings: true
  ring_specifier {
    base {
      ncon: 1
      set_global_id: 1
      ring_extends_to_carbonyl: true
    }
  }
}
)pb";

// attached_heteroatom_count: the =O of a ring ketone is a heteroatom attached to the
// ring, unless the ring extends to carbonyl.
const std::string sys_ahc1 = R"pb(
query {
  smarts: "[/IWgid1]"
  compress_embeddings: true
  ring_system_specifier {
    base {
      attached_heteroatom_count: 1
      set_global_id: 1
    }
  }
}
)pb";

const std::string sys_ahc0_carbonyl = R"pb(
query {
  smarts: "[/IWgid1]"
  compress_embeddings: true
  ring_system_specifier {
    base {
      attached_heteroatom_count: 0
      set_global_id: 1
      ring_extends_to_carbonyl: true
    }
  }
}
)pb";

const std::string sys_ahc1_carbonyl = R"pb(
query {
  smarts: "[/IWgid1]"
  compress_embeddings: true
  ring_system_specifier {
    base {
      attached_heteroatom_count: 1
      set_global_id: 1
      ring_extends_to_carbonyl: true
    }
  }
}
)pb";

const std::string ring_ahc1 = R"pb(
query {
  smarts: "[/IWgid1]"
  compress_embeddings: true
  ring_specifier {
    base {
      attached_heteroatom_count: 1
      set_global_id: 1
    }
  }
}
)pb";

const std::string ring_ahc0_carbonyl = R"pb(
query {
  smarts: "[/IWgid1]"
  compress_embeddings: true
  ring_specifier {
    base {
      attached_heteroatom_count: 0
      set_global_id: 1
      ring_extends_to_carbonyl: true
    }
  }
}
)pb";

class TestRingCarbonylNcon: public testing::TestWithParam<Data> {
  protected:
    IWString _smiles;
    Molecule _mol;
    SubstructureSearch::SubstructureQuery _proto;
    Substructure_Query _query;
    Substructure_Results _sresults;
};

TEST_P(TestRingCarbonylNcon, TestNcon) {
  const auto params = GetParam();
  ASSERT_TRUE(_mol.build_from_smiles(params.smiles));
  ASSERT_TRUE(google::protobuf::TextFormat::ParseFromString(params.proto, &_proto));
  ASSERT_TRUE(_query.ConstructFromProto(_proto));
  const uint32_t nmatches = _query.substructure_search(&_mol, _sresults);
  if (params.nhits == 0) {
    EXPECT_EQ(nmatches, 0u) << "smiles " << params.smiles;
  } else {
    ASSERT_GT(nmatches, 0u) << "smiles " << params.smiles;
    EXPECT_EQ(_sresults.embedding(0)->size(), params.nhits) << "smiles " << params.smiles;
  }
}

INSTANTIATE_TEST_SUITE_P(TestRingCarbonylNcon, TestRingCarbonylNcon, testing::Values(
  // Cyclohexanone: one exocyclic connection, the =O.
  Data{"O=C1CCCCC1", sys_ncon0, 0},            // =O counts, so ncon is 1
  Data{"O=C1CCCCC1", sys_ncon0_carbonyl, 7},   // =O is part of the ring, ncon is 0
  Data{"O=C1CCCCC1", sys_ncon1, 6},            // no extension without the directive
  Data{"O=C1CCCCC1", sys_ncon1_carbonyl, 0},   // ncon is 0 with the directive
  // An OH is not carbonyl, so it still counts as a connection.
  Data{"OC1CCCCC1", sys_ncon1_carbonyl, 6},
  // Ketone plus a methyl: the methyl is a real connection, the =O is not.
  Data{"O=C1CCCC(C)C1", sys_ncon2, 6},
  Data{"O=C1CCCC(C)C1", sys_ncon1_carbonyl, 7},
  // ring_specifier does not extend to carbonyl atoms, but it does not count them either.
  Data{"O=C1CCCCC1", ring_ncon1, 6},
  Data{"O=C1CCCCC1", ring_ncon1_carbonyl, 0},

  // attached_heteroatom_count. The =O is counted only without the directive.
  Data{"O=C1CCCCC1", sys_ahc1, 6},
  Data{"O=C1CCCCC1", sys_ahc0_carbonyl, 7},
  Data{"O=C1CCCCC1", sys_ahc1_carbonyl, 0},
  Data{"O=C1CCCCC1", ring_ahc1, 6},
  Data{"O=C1CCCCC1", ring_ahc0_carbonyl, 6},
  // An ether oxygen attached to the ring is a heteroatom even with the directive.
  Data{"COC1CCCCC1", sys_ahc1_carbonyl, 6}
));

// Down the bond directives inside a ring environment. The directive is evaluated down
// the bond from the environment atom to the atom it is attached to. Used with
// heteroatom_count: 0, so only the phenyl ring is a candidate.
std::string RingEnvironmentProto(const std::string& environment) {
  return std::string(R"pb(
query {
  smarts: "[/IWgid1]"
  compress_embeddings: true
  ring_specifier {
    base {
      heteroatom_count: 0
      environment: ")pb") +
         environment + R"pb("
      set_global_id: 1
    }
  }
}
)pb";
}

INSTANTIATE_TEST_SUITE_P(TestRingEnvironmentDtb, TestRingCarbonylNcon, testing::Values(
  // Ethyl: no heteroatom down the bond.
  Data{"CCc1ccccc1-c1ccncc1", RingEnvironmentProto("0c!@-{h>0}C"), 6},
  Data{"CCc1ccccc1-c1ccncc1", RingEnvironmentProto("0c!@-{h0}C"), 0},
  Data{"CCc1ccccc1-c1ccncc1", RingEnvironmentProto("0c!@-C"), 0},
  Data{"CCc1ccccc1-c1ccncc1", RingEnvironmentProto("0c!@-{h>0}[CD>1]"), 6},
  // Propyl: still no heteroatom.
  Data{"CCCc1ccccc1-c1ccncc1", RingEnvironmentProto("0c!@-{h>0}C"), 6},
  // Hydroxyethyl: heteroatom down the bond on a chain carbon.
  Data{"OCCc1ccccc1-c1ccncc1", RingEnvironmentProto("0c!@-{h>0}[CD>1]"), 0},
  // Ethoxy: the oxygen is the far atom, and it is a heteroatom.
  Data{"CCOc1ccccc1-c1ccncc1", RingEnvironmentProto("0c!@-{h>0}O"), 0}
));

// A directive that cannot be attached must be an error, not silently ignored.
TEST(TestRingEnvironmentDtbParse, IncompleteDirectiveFails) {
  SubstructureSearch::SubstructureQuery proto;
  ASSERT_TRUE(google::protobuf::TextFormat::ParseFromString(
      RingEnvironmentProto("0c!@-{h>0}"), &proto));
  Substructure_Query query;
  EXPECT_FALSE(query.ConstructFromProto(proto));
}


class TestRingSysOkZero: public testing::TestWithParam<Data> {
  protected:
    IWString _smiles;
    Molecule _mol;
    SubstructureSearch::SubstructureQuery _proto;
    Substructure_Query _query;
    Substructure_Results _sresults;
};

TEST_P(TestRingSysOkZero, Tests) {
  const auto params = GetParam();
  ASSERT_TRUE(_mol.build_from_smiles(params.smiles));
  ASSERT_TRUE(google::protobuf::TextFormat::ParseFromString(params.proto, &_proto));
  ASSERT_TRUE(_query.ConstructFromProto(_proto));
  //Substructure_Results qq;
  //std::cerr << "Testing " << params.smiles << ' ' << params.proto << "\n expecting " << params.nhits << '\n';
  //std::cerr << "Query result " << _query.substructure_search(&_mol, qq) << '\n';
  EXPECT_EQ(_query.substructure_search(_mol, _sresults), params.nhits);
}
// Generally tests that produce no matches should be tested here.
INSTANTIATE_TEST_SUITE_P(TestRingSysOkZero, TestRingSysOkZero, testing::Values(
  Data{"C1CC1CC", ring_systems_substituent_len_2, 0},
  Data{"C1CC1CCC", ring_systems_substituent_len_2, 0},
  Data{"C1CC1CCC", ring_systems_substituent_len_2, 0},
  Data{"C12CC1C2C", ring_systems_substituent_len_2, 0},
  Data{"C12CC1C2CC", ring_systems_substituent_len_2, 2},
  Data{"C12CC1C2CCC", ring_systems_substituent_len_2, 0},
  Data{"C123CC1C2C3CC", ring_systems_substituent_len_2, 0},

  Data{"C1CC1C1CC1", ring_spiro_count1, 0},
  Data{"C12(CC1)CC2", ring_spiro_count0, 0}
));

TEST(RingSubstituent, UnrelatedRingDoesNotRejectMatchingRing) {
  const std::string text = R"pb(query {
    smarts: "F-[/IWgid1c]"
    ring_specifier {
      aromatic: true
      base {
        set_global_id: 1
        substituent { length: 1 required_smarts: "F" }
      }
    }
  })pb";
  SubstructureSearch::SubstructureQuery proto;
  ASSERT_TRUE(google::protobuf::TextFormat::ParseFromString(text, &proto));
  Substructure_Query query;
  ASSERT_TRUE(query.ConstructFromProto(proto));
  for (const char* smiles : {"Fc1ccccc1.c1ccccc1", "Fc1ccccc1CCc1ccccc1",
                              "c1ccccc1.C1=CC=C(F)C=C1"}) {
    SCOPED_TRACE(smiles);
    Molecule original;
    ASSERT_TRUE(original.build_from_smiles(smiles));
    for (int i = 0; i < 30; ++i) {
      Molecule molecule;
      ASSERT_TRUE(molecule.build_from_smiles(original.random_smiles()));
      Substructure_Results results;
      EXPECT_EQ(query.substructure_search(molecule, results), 1u);
    }
  }
}

TEST(RingSubstituent, FailedRingDoesNotLeakSidechainGlobalIds) {
  const std::string text = R"pb(query {
    smarts: "[/IWgid2O]"
    ring_specifier {
      aromatic: true
      base {
        substituent { length: 1 required_smarts: "[OD1]" set_global_id: 2 }
        substituent { length: 1 required_smarts: "F" }
      }
    }
  })pb";
  SubstructureSearch::SubstructureQuery proto;
  ASSERT_TRUE(google::protobuf::TextFormat::ParseFromString(text, &proto));
  Substructure_Query query;
  ASSERT_TRUE(query.ConstructFromProto(proto));
  // Only the fluorophenol has both required substituents. Phenol alone
  // can pass the first spec and assign an O label before failing the second.
  Molecule original;
  ASSERT_TRUE(original.build_from_smiles("Oc1ccccc1.Oc1ccc(F)cc1"));
  for (int i = 0; i < 50; ++i) {
    Molecule molecule;
    ASSERT_TRUE(molecule.build_from_smiles(original.random_smiles()));
    Substructure_Results results;
    EXPECT_EQ(query.substructure_search(molecule, results), 1u);
  }
}

}  // namespace

