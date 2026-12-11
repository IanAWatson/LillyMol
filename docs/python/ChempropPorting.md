# Chemprop integration with LillyMol

Treat Chemprop's molecular graph as a versioned data contract. Replacing RDKit
molecule construction is only one part of a port; its datasets, caches,
featurizers, splitting and auxiliary descriptors may also depend on RDKit.
Start from [RDKit migration](RDKitMigration.md) and inspect the exact Chemprop
version used by the project before choosing an integration point.

Chemprop documents separate
[atom](https://chemprop.readthedocs.io/en/main/tutorial/python/featurizers/atom_featurizers.html),
[bond](https://chemprop.readthedocs.io/en/main/tutorial/python/featurizers/bond_featurizers.html)
and [molecular-graph featurizers](https://chemprop.readthedocs.io/en/main/tutorial/python/featurizers/molgraph_molecule_featurizer.html).
These links track upstream documentation; they do not establish compatibility
with a locally installed version. The documented feature sets are useful as an
inventory, not a promise that a custom featurizer removes every RDKit dependency.

## Decide the compatibility goal

**Existing trained model:** reproduce feature categories, column order,
preprocessing, graph indexing and tensor conventions. Matching feature lengths
is insufficient. A different aromaticity, hydrogen, stereo or conjugation
assignment can change predictions without causing any shape error.

**New training with LillyMol:** chemically defensible differences are possible,
but name and version the feature scheme, use it consistently at training and
inference, and retrain models. Do not describe changed features as checkpoint
compatible without direct validation.

## Write down the contract before implementing

| Area | Decisions and checks |
| --- | --- |
| Atom rows | Preserve the parsed atom order through featurization and target alignment |
| Atom categories | Atomic number, degree, formal charge, hydrogen count, aromaticity, hybridization and mass definitions; unknown-category handling |
| Stereo | Explicit mapping from neighbour-order chirality to the required categories; CIP labels are not chiral tags |
| Bond categories | Aromatic first, then single/double/triple; define ring membership and conjugation separately |
| Bond stereo | Define supported stereochemical states; do not substitute a directional-bond boolean for E/Z categories |
| Directed edges | Each undirected bond becomes two edges; record the reverse-edge map and its relation to feature rows |
| Empty graphs | Correct array shapes/dtypes for zero atoms or bonds, including padding and null entries if required |
| Disconnected inputs | Preserve components unless the workflow explicitly chooses the largest fragment |
| Arrays/tensors | Exact dtypes, dimensions, padding, batching offsets, device placement and cache invalidation |
| Labels and extra features | Preserve row/atom/bond alignment after filtering, hydrogen removal or any topology edit |
| Auxiliary chemistry | Audit fingerprints, descriptors, scaffold splitting, standardisation, caching and reaction features separately |

The current bindings have useful indexed and bulk operations, but they are not
an RDKit compatibility layer. In particular, the Bond wrapper's directional
flag is not a complete bond-stereo API. Conjugation is available via the
bulk Molecule method described below. If a required property
is missing, implement and validate it rather than approximating it unnoticed.

## Executable starting point

The [molecule graph example](../../src/nanobind/examples/rdkit_migration/molecule_graph.py)
returns a small Python graph with explicit feature definitions and reverse-edge
indices. It is **not** a complete Chemprop featurizer and does not load a
Chemprop model. It omits mass, hybridization and stereo features;
it deliberately uses no Chemprop dependency and no assumed version-specific
MolGraph constructor. Adapt it only after establishing the contract above.

The examples also cover native file input and Python-owned annotations. Store
large feature arrays outside the C++ molecule; preserve the mapping explicitly.
For high-throughput production use, profile a C++ batch featurizer rather than
assuming a per-atom Python translation will match LillyMol CLI performance.

## Validation sequence

1. Pin the Chemprop version and save the original RDKit graph/features for a
   small corpus before changing the pipeline.
2. Match atom/bond identities, directed edges and reverse-edge invariants.
   Account for ordering differences with an explicit mapping.
3. Compare discrete features exactly where semantics are intended to agree;
   compare numerical values with documented tolerances.
4. Include aromatic heterocycles, resonance forms, charged atoms, explicit H,
   salts, stereoisomers, empty/single-atom molecules, and malformed inputs.
5. Classify disagreements as a porting bug, an intended chemistry difference,
   or a missing capability. Do not conceal differences by dropping feature
   columns or selecting only agreeing molecules.
6. Only then compare predictions, cached preprocessing, training behaviour and
   end-to-end timing. Prevent train/inference feature-scheme mismatches.

Passing the standalone example tests validates their limited contract; it does
not certify RDKit or Chemprop compatibility.

### Bond conjugation

`mol.bond_conjugation()` returns integer 0/1 flags in exactly the order of
`mol.bonds()`. Iterate each undirected bond once, then duplicate its features
for the two directed edges required by Chemprop:

```python
for bond, conjugated in zip(mol.bonds(), mol.bond_conjugation()):
    a, b = bond.a1(), bond.a2()
    # Use the same conjugation flag for (a, b) and (b, a).
```

No bond-number lookup or atom-index filtering is required. Recompute flags
after changing the molecule. This is graph-based conjugation, not a prediction
of orbital overlap from geometry. Aromatic bonds are conjugated; an isolated
alkene or carbonyl is not. Native neutral nitro and N-oxide representations
are supported without changing the molecule. In particular, `N(=O)=O` and
`[N+](=O)[O-]` receive the same nitro conjugation flags.

A comparison with RDKit 2026.09.2 on `rand10k.smi` examined 322,190 bonds
in 10,000 molecules. There were 46 differing flags: 42 involved different
charge representations (including neutral azides), and four involved different
aromaticity assignments. Exact RDKit equivalence is not guaranteed, especially
for radicals, metals and unusual valence states. The reproducible comparison
script is `src/nanobind/benchmarks/compare_bond_conjugation.py`.

## Remaining adapter work

Hybridization is available from the Molecule; the teaching graph does not yet
include it. Use the agreed atomic mass definition and ignore isotopes if that
is the application policy. The main unresolved chemistry features are atom
chirality and bond stereo: define explicit mappings to the pinned Chemprop
feature categories rather than substituting CIP labels or wedge flags.

The next implementation step is a complete adapter for that Chemprop version,
including categorical encoding and unknown values, mass scaling, directed-edge
indices, reverse edges, empty graphs and batching. Compare its feature arrays
on a small diverse corpus before testing a trained model. Profile the complete
pipeline before introducing a bulk C++ graph exporter; per-atom Python calls
may otherwise dominate. Training and inference must use the same adapter.
