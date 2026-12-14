load("@nanobind_bazel//:build_defs.bzl", "nanobind_extension")
load("@rules_cc//cc:defs.bzl", "cc_library")
load("@rules_python//python:defs.bzl", "py_test")

package(default_visibility = ["//visibility:public"])

genrule(
    name = "lillymol_soabi",
    outs = ["lillymol.so.soabi"],
    cmd = "$(PYTHON3) -c \"import sysconfig; print(sysconfig.get_config_var('SOABI'))\" > $@",
    toolchains = ["@rules_python//python:current_py_toolchain"],
)

nanobind_extension(
    name = "lillymol",
    srcs = [
        "lillymol_nb.cc",
        "lillymol_nb_atom_bond.cc",
        "lillymol_nb_chirality.cc",
        "lillymol_nb_common.cc",
        "lillymol_nb_descriptors.cc",
        "lillymol_nb_fingerprint.cc",
        "lillymol_nb_internal.h",
        "lillymol_nb_io.cc",
        "lillymol_nb_molecule.cc",
        "lillymol_nb_minor_changes.cc",
        "lillymol_nb_make_these_molecules.cc",
        "lillymol_nb_reaction.cc",
        "lillymol_nb_set_of_atoms.cc",
        "lillymol_nb_standardise.cc",
        "lillymol_nb_substructure.cc",
        "lillymol_nb_tools.cc",
        "lillymol_nb_tsubstructure.cc",
    ],
    # Building lillymol also builds the file recording the Python ABI it was
    # built for, which copy_shared_libraries.sh stages and run_python.sh checks.
    data = [":lillymol_soabi"],
    dynamic_deps = ["//Molecule_Lib:molecule_lib_shared"],
    deps = [
        "//Molecule_Lib:atom_pair_fingerprint",
        "//Molecule_Lib:iwmfingerprint",
        "//Molecule_Lib:linear_fingerprint",
        "//Molecule_Lib:moleculeio",
        ":tsubstructure",
        "//Molecule_Tools:alogp_lib",
        "//Molecule_Tools:dicer_api",
        "//Molecule_Tools:ec_fingerprint_lib",
        "//Molecule_Tools:iwdescr_lib_shared",
        "//Molecule_Tools:jwcats_lib",
        "//Molecule_Tools:medchemwizard_lib",
        "//Molecule_Tools:minor_changes_lib",
        "//Molecule_Tools:make_these_molecules_lib",
        "//Molecule_Tools:minor_changes_cc_proto",
        "//Molecule_Tools:mformula",
        "//Molecule_Tools:nvrtspsa",
        "//Molecule_Tools:qed_lib",
        "//Molecule_Tools:ring_replacement_lib",
        "//Molecule_Tools:unique_molecules_api",
        "//Molecule_Tools:xlogp_lib",
        "//Utilities/GFP_Tools:gfp_context",
        "//Utilities/GFP_Tools:truncated_distance_matrix",
    ],
)

cc_library(
    name = "tsubstructure",
    srcs = ["tsubstructure.cc"],
    hdrs = ["tsubstructure.h"],
    deps = [
        "//Molecule_Lib:iwmolecule",
        "//Molecule_Lib:moleculeio",
    ],
)

py_test(
    name = "lillymol_doc_test",
    srcs = ["lillymol_nb_doc_test.py"],
    main = "lillymol_nb_doc_test.py",
    data = [":lillymol"] + glob(["examples/reactions/*.py"]),
    # The test locates the docs directory from LILLYMOL_HOME.
    env_inherit = ["LILLYMOL_HOME"],
)

py_test(
    name = "lillymol_test",
    srcs = ["lillymol_nb_test.py"],
    main = "lillymol_nb_test.py",
    data = [
        ":lillymol",
        "testdata/ring_replacement_connectivity.textproto",
        "testdata/rand10.standard.gfp",
    ],
    deps = [
        "//Molecule_Lib:substructure_py_proto",
        "//Utilities/GFP_Tools:nearneighbours_py_proto",
    ],
)

nanobind_extension(
    name = "lillymol_gfp_server",
    srcs = ["lillymol_nb_gfp_server.cc"],
    dynamic_deps = ["//Molecule_Lib:molecule_lib_shared"],
    deps = ["//Utilities/GFP_Tools:gfp_server_lib"],
)

# Optional because //Depict:coords_2d depends on the separately installed
# coordgen library. build_linux.sh selects this target when
# BUILD_SCHRODINGER_2D is set.
nanobind_extension(
    name = "lillymol_depict",
    srcs = ["lillymol_nb_depict.cc"],
    dynamic_deps = ["//Molecule_Lib:molecule_lib_shared"],
    deps = [
        "//Depict:coords_2d",
        "//Depict:wedge_2d",
        "//Molecule_Lib:iwmolecule",
    ],
    tags = ["manual"],
)

py_test(
    name = "lillymol_nb_depict_test",
    srcs = ["lillymol_nb_depict_test.py"],
    data = [
        ":lillymol",
        ":lillymol_depict",
    ],
    tags = ["manual"],
)

py_test(
    name = "gfp_http_server_test",
    srcs = ["gfp_http_server_test.py"],
    data = [":lillymol", "testdata/rand10.gfp"],
    deps = [
        ":lillymol_gfp_server",
        "//Utilities/GFP_Tools:gfp_http_server",
        "//Utilities/GFP_Tools:nn_request_py_proto",
    ],
)


nanobind_extension(
    name = "lillymol_bdb",
    dynamic_deps = ["//Molecule_Lib:molecule_lib_shared"],
    tags = ["berkeleydb"],
    srcs = ["lillymol_nb_bdb.cc", "lillymol_nb_ring_database.cc"],
    deps = [
        "//Molecule_Lib:iwmolecule",
        "//Molecule_Lib:moleculeio",
        "//Molecule_Tools_Bdb:iwecfp_database_lookup_lib_shared",
        "//Molecule_Tools_Bdb:ring_system_lookup_shared",
        "//Molecule_Tools_Bdb:selimsteg",
        "//Molecule_Tools_Bdb:structure_database_shared",
        "//Molecule_Tools_Bdb:substituent_identification_lib_shared",
        "@third_party//:berkeley_shared",
    ],
)

py_test(
    name = "lillymol_bdb_test",
    tags = ["berkeleydb"],
    srcs = ["lillymol_nb_bdb_test.py"],
    main = "lillymol_nb_bdb_test.py",
    data = [
        ":lillymol",
        ":lillymol_bdb",
        "//Molecule_Tools_Bdb:smi2rings_bdb",
        "//BerkeleyDB:iwbdb_load",
        "//Molecule_Tools_Bdb:structure_database_load",
        "//Molecule_Tools_Bdb:substituent_identification",
    ],
)

py_test(
    name = "reaction_in_place_example_test",
    size = "small",
    srcs = ["examples/reactions/in_place.py"],
    main = "examples/reactions/in_place.py",
    imports = ["."],
    data = [
        ":lillymol",
        "examples/reactions/chlorine_to_fluorine.textproto",
        "examples/reactions/amide.textproto",
        "examples/reactions/amines.smi",
    ],
)

py_test(
    name = "reaction_per_embedding_example_test",
    size = "small",
    srcs = ["examples/reactions/per_embedding.py"],
    main = "examples/reactions/per_embedding.py",
    imports = ["."],
    data = [
        ":lillymol",
        "examples/reactions/chlorine_to_fluorine.textproto",
        "examples/reactions/amide.textproto",
        "examples/reactions/amines.smi",
    ],
)

py_test(
    name = "reaction_explicit_reagents_example_test",
    size = "small",
    srcs = ["examples/reactions/explicit_reagents.py"],
    main = "examples/reactions/explicit_reagents.py",
    imports = ["."],
    data = [
        ":lillymol",
        "examples/reactions/chlorine_to_fluorine.textproto",
        "examples/reactions/amide.textproto",
        "examples/reactions/amines.smi",
    ],
)

py_test(
    name = "gfp_formula_tversky_example_test",
    size = "small",
    srcs = ["examples/gfp/formula_tversky.py"],
    main = "examples/gfp/formula_tversky.py",
    imports = ["."],
    data = [
        ":lillymol",
        "examples/gfp/molecules.smi",
    ],
)

py_test(
    name = "gfp_formula_prefilter_timing_example_test",
    size = "small",
    srcs = ["examples/gfp/formula_prefilter_timing.py"],
    main = "examples/gfp/formula_prefilter_timing.py",
    imports = ["."],
    data = [
        ":lillymol",
        "examples/gfp/molecules.formula_nh.gfp",
    ],
)

[
    py_test(
        name = "gfp_formula_prefilter_timing_example_%s_test" % stage,
        size = "small",
        srcs = ["examples/gfp/formula_prefilter_timing.py"],
        args = ["--second-stage", stage],
        main = "examples/gfp/formula_prefilter_timing.py",
        imports = ["."],
        data = [
            ":lillymol",
            "examples/gfp/molecules.formula_nh.gfp",
        ],
    )
    for stage in [
        "path",
        "ec",
    ]
]

py_test(
    name = "reaction_enumerate_reagents_example_test",
    size = "small",
    srcs = ["examples/reactions/enumerate_reagents.py"],
    main = "examples/reactions/enumerate_reagents.py",
    imports = ["."],
    data = [
        ":lillymol",
        "examples/reactions/chlorine_to_fluorine.textproto",
        "examples/reactions/amide.textproto",
        "examples/reactions/amines.smi",
    ],
)

py_test(
    name = "minor_changes_test",
    srcs = ["lillymol_nb_minor_changes_test.py"],
    main = "lillymol_nb_minor_changes_test.py",
    data = [":lillymol"],
)

py_test(
    name = "make_these_molecules_test",
    size = "small",
    srcs = ["lillymol_nb_make_these_molecules_test.py"],
    main = "lillymol_nb_make_these_molecules_test.py",
    data = [":lillymol"],
)

py_test(
    name = "make_these_molecules_example_test",
    size = "small",
    srcs = ["examples/reactions/make_these_molecules.py"],
    main = "examples/reactions/make_these_molecules.py",
    imports = ["."],
    data = [
        ":lillymol",
        "examples/reactions/amide.textproto",
        "examples/reactions/amines.smi",
        "examples/reactions/acids.smi",
    ],
)

py_test(
    name = "rdkit_migration_test",
    size = "small",
    srcs = ["rdkit_migration_test.py"],
    imports = ["."],
    data = [":lillymol"] + glob(["examples/rdkit_migration/*"]),
)

py_test(
    name = "user_data_key_test",
    size = "small",
    srcs = ["user_data_key_test.py"],
    imports = ["."],
    data = [":lillymol"],
)

py_test(
    name = "bond_conjugation_test",
    size = "small",
    srcs = ["bond_conjugation_test.py"],
    imports = ["."],
    data = [":lillymol"],
)

py_test(
    name = "atom_chiral_tags_test",
    size = "small",
    srcs = ["atom_chiral_tags_test.py"],
    imports = ["."],
    data = [":lillymol"],
)
