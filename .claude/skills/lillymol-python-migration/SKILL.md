---
name: lillymol-python-migration
description: Port RDKit-based Python chemistry workflows to LillyMol nanobind, including graph featurization and Chemprop integration, with explicit semantic and performance checks.
---

# LillyMol Python migration

Read [RDKitMigration.md](../../../docs/python/RDKitMigration.md) for verified API
routes, runtime choices, semantic differences and performance guidance. For
Chemprop, read [ChempropPorting.md](../../../docs/python/ChempropPorting.md) and
inspect the application's installed Chemprop version. These are ordinary repo
documents so the same guidance works outside Claude.

## Runtime and discovery

- A compatible installed LillyMol wheel supports ordinary Python imports;
  `run_python.sh` is not required. See [Build.md](../../../docs/python/Build.md).
- For a staged checkout, select an interpreter matching `lib/lillymol.so.soabi`
  and use `$LILLYMOL_HOME/run_python.sh`. Locate `lillymol.__file__` before
  diagnosing a stale or incompatible API. Do not silently fall back to RDKit.
- Verify methods against the current installed module, `src/nanobind`, its tests
  and `docs/python`. `src/pybind` is historical. Do not invent methods from
  RDKit naming patterns or assume every LillyMol CLI has Python bindings.

## Preserve the intended chemistry

- Decide whether an existing model requires equivalent features or a new model
  will deliberately use LillyMol semantics. Equal dimensions are not enough.
- Parsing, valence validation, chemical standardisation and biological charge
  assignment are separate decisions. Do not add preprocessing implicitly.
- LillyMol perception is lazy. Ask Molecule-level accessors where possible;
  populate aromaticity/rings before reading those properties from Bond objects.
  Test aromatic bond type before underlying Kekule single/double bond type.
- Preserve atom numbering and label alignment through filtering and graph
  construction. Do not round-trip SMILES just to carry a molecule between APIs.
- Map chirality and bond stereo explicitly. CIP labels, chiral-tag integers and
  neighbour-order chiral centres are different representations. Report missing
  features instead of inserting chemically misleading substitutes.
- Keep Python annotations in sidecars unless a verified binding offers another
  supported mechanism. Molecule/Atom integer user-data accessors are available but neither own
  Python objects nor implement a registry. Arbitrary wrapper attributes and
  the hypothetical raw void-pointer registry API are not enabled. See
  [AttachingPythonVariables.md](../../../docs/python/AttachingPythonVariables.md).

## Performance and verification

- Prefer `slurp()` when data fits memory, then `MolReaderContext` for streaming;
  Python line reading/tokenisation is generally the least efficient route.
- Minimise Python/C++ crossings and repeated wrapper creation. Prefer indexed
  molecule accessors and verified bulk operations. Inspect copies in batch APIs.
- Most CLI tools are not bound. Bound tools often incur performance loss versus
  their CLI implementations. Measure before choosing a Python wrapper for a
  throughput-critical bulk task; use optimised builds for timing.
- Run the [migration examples](../../../src/nanobind/examples/rdkit_migration/README.md)
  and a small representative application corpus. Check graph features and
  alignment before predictions, then benchmark I/O and featurization separately.
- If an operation should be straightforward but is missing, inspect the C++ API
  and propose a focused nanobind addition with tests rather than an elaborate
  Python approximation.

The example target is `//nanobind:rdkit_migration_test`. It exercises I/O,
annotations and a deliberately limited graph schema, not Chemprop compatibility.
