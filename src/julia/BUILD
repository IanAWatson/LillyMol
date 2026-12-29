load("@rules_cc//cc:defs.bzl", "cc_binary")

cc_binary(
    name = "lillymol_minimal.so",
    srcs = [
        "atoms.cc",
        "atoms.h",
        "descriptors.cc",
        "descriptors.h",
        "fingerprints.cc",
        "fingerprints.h",
        "io.cc",
        "io.h",
        "minimal.cc",
        "standardise.cc",
        "standardise.h",
        "substructure.cc",
        "substructure.h",
    ],
    linkshared = True,
    tags = ["manual", "julia"],
    deps = [
        "//Molecule_Lib:iwmolecule",
        "//Molecule_Lib:moleculeio",
        "//Molecule_Tools:iwdescr_lib",
        "//Utilities/GFP_Tools:gfp_context",
        "@lillymol_julia_runtime//:runtime",
    ],
)
