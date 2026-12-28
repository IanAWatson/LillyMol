load("@rules_cc//cc:defs.bzl", "cc_binary")

cc_binary(
    name = "lillymol_minimal.so",
    srcs = ["minimal.cc", "io.cc", "io.h", "substructure.cc", "substructure.h", "atoms.cc", "atoms.h"],
    linkshared = True,
    tags = ["manual", "julia"],
    deps = [
        "//Molecule_Lib:iwmolecule",
        "//Molecule_Lib:moleculeio",
        "@lillymol_julia_runtime//:runtime",
    ],
)
