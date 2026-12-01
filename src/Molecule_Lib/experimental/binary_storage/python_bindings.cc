#include <limits>
#include <memory>
#include <stdexcept>
#include <string>

#include "molecule_storage.h"

#include <nanobind/nanobind.h>
#include <nanobind/stl/unique_ptr.h>
namespace nb = nanobind;

namespace {
nb::bytes
MoleculeToProto(Molecule& mol, bool include_coordinates,
                bool include_fragment_membership) {
  lillymol_storage::Molecule proto;
  std::string serialized;
  {
    nb::gil_scoped_release release;
    if (!lillymol_binary_storage::ToProto(mol, proto, include_coordinates,
                                          include_fragment_membership)) {
      throw std::invalid_argument("to_proto: unsupported or invalid molecular state");
    }
    if (!proto.SerializeToString(&serialized)) {
      throw std::invalid_argument("to_proto: serialization failed");
    }
  }
  return nb::bytes(serialized.data(), serialized.size());
}

std::unique_ptr<Molecule>
MoleculeFromProto(nb::bytes serialized, bool validate_fragment_membership) {
  const size_t size = serialized.size();
  if (size > static_cast<size_t>(std::numeric_limits<int>::max())) {
    throw std::invalid_argument("from_proto: serialized molecule is too large");
  }
  const char* data = serialized.c_str();
  auto mol = std::make_unique<Molecule>();
  {
    nb::gil_scoped_release release;
    lillymol_storage::Molecule proto;
    if (!proto.ParseFromArray(data, static_cast<int>(size))) {
      throw std::invalid_argument("from_proto: malformed protobuf bytes");
    }
    if (!lillymol_binary_storage::BuildFromProto(*mol, proto,
                                                 validate_fragment_membership)) {
      throw std::invalid_argument(
          "from_proto: unsupported version or invalid molecule record");
    }
  }
  return mol;
}

}  // namespace

NB_MODULE(lillymol_binary_storage, m) {
  nb::module_::import_("lillymol");
  m.def("to_proto", &MoleculeToProto, nb::arg("molecule"), nb::kw_only(),
        nb::arg("include_coordinates") = false,
        nb::arg("include_fragment_membership") = false);
  m.def("from_proto", &MoleculeFromProto, nb::arg("data"), nb::kw_only(),
        nb::arg("validate_fragment_membership") = false);
}
