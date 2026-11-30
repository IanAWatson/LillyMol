# Molecular state protobuf (version 1)

`Molecule::ToProto()` returns `std::optional<lillymol_storage::Molecule>`.
Failure returns `std::nullopt` and writes a diagnostic to stderr. Reconstruct a molecule with
`molecule.BuildFromProto(proto)`. The destination must have no atoms; a nonempty
destination is rejected without alteration. Invalid input returns false with a
diagnostic and may leave a partially reconstructed molecule. Discard or clear it
before retrying. Reconstruction populates the destination directly without an
intermediate molecule or move assignment.

```cpp
auto proto = molecule.ToProto();
if (!proto) {
  return 0;
}
std::string binary = proto->SerializeAsString();
```

For repeated writes, use the output overload to reuse protobuf allocations:

```cpp
lillymol_storage::Molecule proto;
if (!molecule.ToProto(proto)) {
  return 0;
}
```

Both overloads take an optional `include_coordinates` boolean, default false.
When true, the geometry contains exactly three floats per atom, including
all-zero coordinates. Otherwise coordinates are neither examined nor stored.
Non-finite coordinates are rejected when geometry is requested.

The format preserves atom order, atomic numbers, signed charges, unsigned
isotopes, known implicit hydrogen counts (including known zero), molecule name,
Kekule bond orders, and ordered chiral attachments. Unknown/computed implicit
hydrogen counts are omitted and can be inferred by a future reader. Explicit
hydrogen atoms are ordinary atoms in the atom list.

The writer rejects custom elements, dummy atoms, radicals, atom maps,
permanently aromatic atoms/bonds, and bond directionality (including wedges).
Computed aromaticity is not stored, but its underlying Kekule bonds are.
Chiral centres preserve their known/unknown flag and distinguish atom zero
from implicit hydrogen and lone-pair attachments with a protobuf `oneof`.

Validation occurs before output is cleared. On validation failure an existing
output message remains unchanged. Empty molecules are supported. Derived
properties, external metadata and user pointers are not serialized. Version 1
stores no ring, fragment, aromaticity, or canonicalisation caches.

The optional-return overload constructs a proto in place. Returning the local
optional permits NRVO; if it is not elided, protobuf move construction is used
rather than a deep copy. The output overload also avoids that move and allows
allocations to be reused across calls. Neither API needs to allocate a separate
heap object for the optional wrapper.

Build and test with:

```shell
bazel test -c opt //Molecule_Lib:molecule_storage_test
```

## Reading serialized records

```cpp
lillymol_storage::Molecule proto;
if (!proto.ParseFromString(binary)) {
  return 0;
}
Molecule molecule;
if (!molecule.BuildFromProto(proto)) {
  return 0;
}
```

The reader accepts version 1 only. It checks element numbers, storage ranges for
charges and known hydrogen counts, bond types and endpoints, duplicate bonds,
chiral attachment completeness and connectivity, and geometry size and finiteness.
It assumes at most one chiral-centre record per atom. It does not impose a chemical valence filter or
require stereocentres to have chemically distinct substituents. Rings and
aromaticity remain lazily computed. Geometry absent from the record produces
zero coordinates; all-zero geometry is valid.
