load("@rules_cc//cc:defs.bzl", "cc_binary", "cc_library", "cc_test")
load("@rules_proto//proto:defs.bzl", "proto_library")
load("@com_google_protobuf//bazel:cc_proto_library.bzl", "cc_proto_library")
load("@nanobind_bazel//:build_defs.bzl", "nanobind_extension")
load("@rules_python//python:defs.bzl", "py_test")

package(default_visibility = ["//visibility:public"])

# Every target is opt-in. No standard molecule library or Python module depends
# on this package; wildcard builds do not select these manual targets.
proto_library(
    name = "molecule_storage_proto",
    srcs = ["molecule_storage.proto"],
    tags = ["manual"],
)
cc_proto_library(
    name = "molecule_storage_cc_proto",
    deps = [":molecule_storage_proto"],
    tags = ["manual"],
)
cc_library(
    name = "storage",
    srcs = ["molecule_storage.cc"],
    hdrs = ["molecule_storage.h"],
    deps = [":molecule_storage_cc_proto", "//Molecule_Lib:iwmolecule", "//Molecule_Lib:moleculeio"],
    tags = ["manual"],
)
cc_test(
    name = "molecule_storage_test",
    srcs = ["molecule_storage_test.cc"],
    deps = [":storage", "@googletest//:gtest_main"],
    tags = ["manual"],
)
cc_binary(
    name = "molecule_storage_benchmark",
    srcs = ["benchmarks/molecule_storage_benchmark.cc"],
    deps = [":storage", "//Foundational/cmdline:iwcmdline", "//Foundational/data_source:iwtfdata_record"],
    tags = ["manual"],
)
nanobind_extension(
    name = "lillymol_binary_storage",
    srcs = ["python_bindings.cc"],
    dynamic_deps = ["//Molecule_Lib:molecule_lib_shared"],
    deps = [":storage"],
    tags = ["manual"],
)
py_test(
    name = "python_test",
    srcs = ["python_test.py"],
    main = "python_test.py",
    data = [":lillymol_binary_storage", "//nanobind:lillymol"],
    tags = ["manual"],
)
