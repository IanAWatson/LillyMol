# Julia and Python functionality

Julia should provide the useful molecular operations exposed by Python while
retaining Julia conventions: functions instead of member-method syntax, `!` for
mutations, owned result arrays and parent-retaining atom views. Similar
functionality does not require the same object hierarchy or every compatibility
alias. Both interfaces use **zero-based atom identifiers**; Julia arrays remain
one-based.

There are two complementary inventories:

- [python_parity.toml](python_parity.toml) maps every Julia export to its Python
  equivalent and records semantic differences. Tests check exports and help text.
- [python_members.toml](python_members.toml) lists every named method declared for
  Python `Molecule`, `Atom` and `Bond`, including overload counts, a functional
  group, a Julia alternative and an explicit status. Tests compare it with the
  nanobind C++ declarations, so additions/removals and new overloads require an
  inventory update. Constructors, inherited implementation details, free
  functions, and other Python classes are outside this inventory.

Statuses describe functionality rather than identical spelling:

- **implemented:** a useful Julia equivalent exists; see its help for argument,
  return and ownership conventions.
- **partial:** only a documented subset is available. For example, atom-ID-list
  removal is exposed but the per-atom flag-mask overload is not. Bond snapshots
  now expose bond orders, aromaticity, ring counts, direction flags and endpoint helpers.
- **deferred:** a gap to address in a later batch.
- **omitted:** an intentional API difference, compatibility alias or internal
  operation, with the reason recorded. This is a design decision that can be
  reconsidered, not an instruction never to implement the underlying capability.

The inventory contains 271 distinct class/method names. It does not count each
C++ overload as a separate capability. There are 232 implemented, 1 partial,
8 deferred and 30 deliberately omitted entries. These counts show that broad
Python parity remains substantial work; they are not a performance comparison.

## Graph inspection

```julia
m = Molecule()
build_from_smiles!(m, "CCCC.O")
are_bonded(m, 0, 1)               # true
bond_between_atoms(m, 0, 1)       # Owned BondSnapshot with order/ring/direction data.
bonds_between(m, 0, 3)            # 3
bonds_between(m, 0, 4)            # -1: different components.
atoms_on_shortest_path(m, 0, 3)   # [1, 2], endpoints excluded.
all_atoms_between(m, 0, 3)        # Union of internal atoms on shortest paths.
longest_path(m)                   # 3: graph diameter, not longest simple path.
most_distant_pair(m)              # (0, 3)
topological_distance_matrix(m)    # Owned matrix, diagonal 0, disconnected -1.
```

`atoms_on_shortest_path` follows native connection order when several shortest
paths exist. `all_atoms_between` returns their union in native discovery order;
its output is not an ordered path. Both return `nothing` for identical,
directly bonded or disconnected endpoints. Native path routines assume connected
endpoints, so Julia checks this before calling them even when a distance cache
already exists.

`most_distant_pair` resolves ties by input atom order. For empty molecules or
collections of isolated atoms it returns `nothing`; Python returns `(-1, -1)`.
`longest_path` returns zero for those cases. Only finite distances within a
connected component contribute. Neither routine solves the longest-simple-path
problem.

Distance matrices require quadratic output storage. Their Julia positions are
one-based: entry `[i+1, j+1]` describes zero-based atoms `i` and `j`. A returned
matrix or bond/path snapshot owns its data and survives edits, but describes the
old graph. Native caches are populated on demand; no standardisation is applied.
Concurrent operations on the same mutable molecule remain unsupported.

## Remaining work

The chemical-property batch now includes atomic symbols, bulk atomic numbers and
UInt32 isotope labels, bond-order sums, saturation/unsaturation, formal-charge
summaries, hybridisation, bond conjugation and all five native partial-charge
methods. [The package README](../README.md#chemical-properties-hybridisation-and-partial-charges)
contains examples and ownership/parameterisation conventions.

`MolFromSmiles` is now available as a scalar and bulk factory, along with
native `copy`/`deepcopy`, names, basic atom/bond edits, validated atom-ID-list
removal, induced subsets, fragment extraction and molecule addition. See
[factory and editing examples](../README.md#smiles-factories-copying-and-molecular-editing).
The bulk factory uses `nothing` for invalid entries instead of Python's empty
molecules. Fragment deletion/selection, atom reordering, scaffold extraction and native
graph conversion are also available, including per-atom UInt32 isotope arrays.
The atom-mask overload of Python `remove_atoms` remains deferred.

The geometry batch now exposes native Julia 3 × N Float32 coordinate arrays,
checked coordinate edits, a Float64 centroid vector, whole-molecule translation,
distances, angles, closest non-bonded pairs, bump counts and dimensionality.
See [coordinate/geometry examples](../README.md#native-julia-coordinates-and-geometry).
There is no custom Julia Coordinates class; returned matrices and vectors work
with ordinary Julia array operations. Rotation, selected-atom translation,
alignment and dihedral scans remain deferred.

The symmetry batch now exposes owned symmetry-class and canonical-rank arrays,
scalar/AtomView accessors, class counts and other-equivalent-atom lookup.
See [symmetry examples](../README.md#symmetry-classes-and-canonical-atom-ranks).
Labels/ranks are native values, not atom IDs or stable atom correspondence across
reordered molecules. Tests compare partitions across fixed SMILES permutations,
removing temporary isotope correspondence tags before perception.

Stored tetrahedral chirality is now available through immutable centre records,
count/lookup functions, per-centre inversion/removal and adjacency-order atom
chiral tags. See [chirality examples](../README.md#stored-tetrahedral-chirality).
Implicit hydrogen/lone-pair attachments use explicit symbols; tags and native
attachment order are not CIP R/S. These APIs inspect stored data, not actual
stereogenicity or chirality perceived from coordinates. Double-bond stereo and
additional chirality diagnostics remain separate work.

Element counting, native exact mass, element classifications, historical and
refined donor/acceptor counts, sticky hydrogen flags and explicit-H operations
are now exposed. See [chemistry/hydrogen examples](../README.md#element-counts-and-hydrogen-operations).
[The fraction-sp3-carbon benchmark](../benchmarks/README.md) exercises host-language
logic mixed with native atom-property calls across both languages/toolkits.

Everyday inspection now includes heavy-atom and aromatic atom/ring counts,
attached heteroatom counts (scalar, AtomView and owned array), fragment sizes,
largest-component/ring sizes and same-ring/bond-fused-system predicates.
See [inspection examples](../README.md#everyday-molecular-inspection).

Representation support now includes aromatic/random/canonical Kekule and
atom-labelled SMILES, rooted traversal, native traversal ranks and actual
appearance order, molecule/atomic SMARTS, and checked atom-map access/editing.
See [representation examples](../README.md#smiles-smarts-and-atom-maps). Canonical
Kekule output uses a copy because its native implementation rebuilds the receiver;
SMARTS uses separate output state to preserve ordinary SMILES caches.

Preparation now covers validated fragment selection/deletion, explicit-atom
largest-component selection, atom permutations/stable sorting, element movement,
scaffold copies/in-place extraction and default/configurable graph reduction.
The graph controls are typed keywords rather than a Mol2Graph object. See
[preparation examples](../README.md#fragment-editing-reordering-scaffolds-and-graph-form).

Bond inspection now returns immutable `BondSnapshot` records with separate
aromaticity and underlying Kekule order, native ring counts and directional flags.
Indexed capture and endpoint/connection helpers are available. Ring counts can
include non-SSSR rings; data stays valid after parent edits but is not live.
See [bond examples](../README.md#owned-bond-inspection).

Chemical diagnostics now include element-table atom masses, strict
isotope-ignoring molecular weight, lone-pair/pi-electron estimates, isotope
lookup/labelling, explicit aromaticity perception and validated Kekule repair.
Unsupported diagnostics are explicit nothing values instead of silent zeros.
See [diagnostics examples](../README.md#chemical-diagnostics-and-kekule-repair).

Metadata now includes owned text records, ordered SDF tag pairs and general-purpose
UInt keys on molecules and atom views. Read with `keep_sdf_tags=true` to retain
SDF records. See [metadata and native copy policies](../README.md#application-metadata-and-sdf-records).

The remaining inventory is mostly convenience operations and API decisions:

1. Atom-to-point distance and the few remaining low-level inspection helpers.
2. Decide which low-level helpers, operators and compatibility spellings merit
   a public Julia interface rather than an explicit omission.

Avoid a large mechanical port. Each batch should reuse the native implementation,
add edge-case and ownership tests, compare with Python where practical, and update
both inventories. Bulk operations are useful when they avoid repeated Julia/C++
crossings; they should supplement the equivalent individual operations.

Graph-region traversal now includes `atoms_by_radius` (minimum-distance shells)
and `down_the_bond` (directed bond-side selection). Both return owned atom IDs
without constructing the all-pairs distance matrix. See the Julia help for ring
behavior, endpoint inclusion and invalid-input checks.

Targeted editing includes bond disconnection, element-based removal, custom-element
removal and selective isotope clearing. Python RemoveHs delegates to the same
native method as remove_explicit_hydrogens!; no redundant Julia alias is added.

3D operations now include normalized axis rotation and selected-atom translation
(atom-ID or integer-mask selections), native dihedral scans as owned 3 by N by K
arrays, and carbon-only chirality perception from 3D coordinates. Rotation uses
radians; scan increments use degrees. Existing native perception limitations and
partial-failure behavior are documented in the Julia help.

Ring coverage now includes individual SSSR and non-SSSR snapshots, native fused
system IDs/sizes and an owned ring_info summary of SSSR atom/bond memberships.
Python RingInfo and NumPy-specific aliases use the corresponding Julia records
and arrays; no borrowed native ring objects are required.

Convenience coverage now includes same-parent AtomView distance/bondedness,
Boolean or integer flag-mask atom removal, checked bond-index removal and checked
last-N-atom removal. Atom subtraction remains an intentional spelling omission;
the distance operation is named explicitly. Atom-to-point distance remains a gap.
