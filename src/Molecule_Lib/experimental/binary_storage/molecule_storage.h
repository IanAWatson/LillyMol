#ifndef LILLYMOL_EXPERIMENTAL_BINARY_STORAGE_H_
#define LILLYMOL_EXPERIMENTAL_BINARY_STORAGE_H_

#include <optional>

#include "Molecule_Lib/experimental/binary_storage/molecule_storage.pb.h"
#include "Molecule_Lib/molecule.h"

namespace lillymol_binary_storage {
// Experimental representation: no read-speed advantage over SMILES was found.
// Output remains unchanged on validation failure. Optional geometry/fragments.
bool ToProto(Molecule& mol, lillymol_storage::Molecule& proto,
             bool include_coordinates = false, bool include_fragment_membership = false);
std::optional<lillymol_storage::Molecule> ToProto(
    Molecule& mol, bool include_coordinates = false,
    bool include_fragment_membership = false);
// Destination must be empty. Failure can leave a partially reconstructed graph.
bool BuildFromProto(Molecule& mol, const lillymol_storage::Molecule& proto,
                    bool validate_fragment_membership = false);
}  // namespace lillymol_binary_storage
#endif
