# Experimental binary molecular storage

This working implementation is retained as an experiment, not part of default
LillyMol. The expectation was that a binary format would improve reconstruction,
as it does for RDKit. Measurements instead showed much greater storage use and
no LillyMol read-speed advantage. In the same Python interpreter, SMILES plus
ring/aromaticity perception took 1.94 seconds for 99,999 molecules, versus 2.40
seconds for protobuf plus the same work. RDKit benefited within its own framework
(13.55 seconds for sanitised SMILES versus 5.26 seconds for native binary).
The chemical processing is not identical across toolkits.

See [the experiment's motivation and conclusions](/docs/Molecule_Lib/binary_storage.md),
the [C++ and RDKit measurements](benchmarks/molecule_storage_benchmark.md), and
the [same-interpreter comparison](benchmarks/python_storage_comparison.md).
The original measurements preceded this archival refactor; the wire format and
results are preserved, but benchmarks now call the separate free-function API.

All targets are tagged `manual` and require explicit selection. No production
Molecule API, Python binding, or default build depends on this package.

## Build and use

```shell
bazel test -c opt --config=native \
  //Molecule_Lib/experimental/binary_storage:molecule_storage_test \
  //Molecule_Lib/experimental/binary_storage:python_test
bazel build -c opt --config=native \
  //Molecule_Lib/experimental/binary_storage:molecule_storage_benchmark \
  //Molecule_Lib/experimental/binary_storage:lillymol_binary_storage
```

C++ callers include `molecule_storage.h` from this directory and link the
`:storage` target. The schema's protobuf package and field numbers are unchanged,
so existing version-one records remain readable.

The Python extension is separate from `lillymol`. After staging a matching
standard LillyMol build, explicitly copy the experimental extension alongside
it if desired:

```shell
cp src/bazel-bin/Molecule_Lib/experimental/binary_storage/lillymol_binary_storage.so \
  "${LILLYMOL_HOME}/lib/"
```

The copy command is run from the repository root. It is not performed by normal
installation scripts. Both modules must use the same Python ABI and shared
LillyMol library. Then run via `${LILLYMOL_HOME}/run_python.sh`:

```python
import lillymol
import lillymol_binary_storage as storage

mol = lillymol.MolFromSmiles("N[C@@H](C)O")
blob = storage.to_proto(mol)
restored = storage.from_proto(blob)
assert restored.unique_smiles() == mol.unique_smiles()
```

Python passes only bytes to C++, with keyword-only `include_coordinates`,
`include_fragment_membership`, and `validate_fragment_membership` options.
Unsupported state or invalid records raise ValueError. No Python protobuf module
is required. The default Molecule class is not modified.

## Version-one format and C++ contract

`lillymol_binary_storage::ToProto(molecule)` returns `std::optional<lillymol_storage::Molecule>`.
Failure returns `std::nullopt` and writes a diagnostic to stderr. Reconstruct a molecule with
`lillymol_binary_storage::BuildFromProto(molecule, proto)`. The destination must have no atoms; a nonempty
destination is rejected without alteration. Invalid input returns false with a
diagnostic and may leave a partially reconstructed molecule. Discard or clear it
before retrying. Reconstruction populates the destination directly without an
intermediate molecule or move assignment.

```cpp
auto proto = lillymol_binary_storage::ToProto(molecule);
if (!proto) {
  return 0;
}
std::string binary = proto->SerializeAsString();
```

For repeated writes, use the output overload to reuse protobuf allocations:

```cpp
lillymol_storage::Molecule proto;
if (!lillymol_binary_storage::ToProto(molecule, proto)) {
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
hydrogen counts are omitted and recomputed lazily after loading. Explicit
hydrogen atoms are ordinary atoms in the atom list.

The writer rejects custom elements, dummy atoms, radicals, atom maps,
permanently aromatic atoms/bonds, and bond directionality (including wedges).
Computed aromaticity is not stored, but its underlying Kekule bonds are.
Chiral centres preserve their known/unknown flag and distinguish atom zero
from implicit hydrogen and lone-pair attachments with a protobuf `oneof`.

Validation occurs before output is cleared. On validation failure an existing
output message remains unchanged. Empty molecules are supported. Derived
properties, external metadata and user pointers are not serialized. Ring, aromaticity, and canonicalisation caches are not stored. Fragment
membership is an optional derived property.

The optional-return overload constructs a proto in place. Returning the local
optional permits NRVO; if it is not elided, protobuf move construction is used
rather than a deep copy. The output overload also avoids that move and allows
allocations to be reused across calls. Neither API needs to allocate a separate
heap object for the optional wrapper.

Build and test with:

```shell
bazel test -c opt //Molecule_Lib/experimental/binary_storage:molecule_storage_test
```

## Reading serialized records

```cpp
lillymol_storage::Molecule proto;
if (!proto.ParseFromString(binary)) {
  return 0;
}
Molecule molecule;
if (!lillymol_binary_storage::BuildFromProto(molecule, proto)) {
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

## Optional fragment membership

`lillymol_binary_storage::ToProto(molecule, false, true)` includes a packed fragment-membership array;
coordinates remain omitted. The output overload takes the same two booleans
following the proto argument. Requesting membership computes it if necessary.
When omitted, the reader retains lazy fragment perception.

Stored labels must be dense from zero, with exactly one entry per atom. The
common all-zero case sets one fragment's atom and bond totals directly. Multiple
fragments require counting atoms and internal bonds. These counts support
`atoms_in_fragment` and `rings_in_fragment` without another graph traversal.

By default, graph consistency is trusted. `BuildFromProto(molecule, proto, true)` explicitly
checks the supplied labels against connectivity; this is available in optimised
builds too. Without that option, `CC` labelled `0,1` is accepted as two groups,
and `C.C` labelled `0,0` is accepted as one. Such inconsistent caches can give
incorrect downstream results. Labels such as `1,1` are always rejected because
zero is missing. Relabel equivalent partitions densely before storing them.

`Fragment_Information::BuildFromMembership(molecule, labels, check_connectivity)`
provides the same initialisation for an uninitialised fragment-information object.

See [storage benchmarks](benchmarks/molecule_storage_benchmark.md) for the
SMILES comparison, methodology, and baseline measurements.
