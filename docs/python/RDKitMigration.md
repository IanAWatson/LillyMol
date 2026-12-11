# Porting RDKit Python code to LillyMol

Start with a small, tested translation of the application's chemistry operations.
Do not assume that similarly named methods or equal feature dimensions imply
equal chemical semantics. The active bindings are in `src/nanobind`; `src/pybind`
is a legacy reference, not the implementation to extend.

For graph learning, also read [Chemprop porting](ChempropPorting.md). The
[runnable migration examples](../../src/nanobind/examples/rdkit_migration/README.md)
and their tests illustrate the APIs below without requiring RDKit or Chemprop.

## Choose a Python installation

There are two supported routes:

- **Installed wheel:** build a wheel as described in [Build.md](Build.md#wheel-packaging),
  install it into a compatible environment, and use that environment's Python
  normally. `run_python.sh` is not required for a wheel installation.
- **Staged checkout:** use the matching interpreter with
  `${LILLYMOL_HOME}/run_python.sh`. The wrapper supplies module/library paths and
  checks the Python ABI recorded in `lib/lillymol.so.soabi`.

For example, after building a wheel:

```shell
python -m pip install /path/to/lillymol.whl
# Or, within a uv-managed environment:
uv pip install /path/to/lillymol.whl
python -c 'import lillymol; print(lillymol.__file__)'
```

Use the actual wheel filename. Build and target interpreter ABI, operating
system and CPU requirements must be compatible. Avoid `--config=native` for
artifacts intended for machines with different CPUs. A wheel supplies the
bindings; it does not make every command-line tool or runtime data directory
available to Python. Check the particular API's data requirements.

For a checkout, set `PYTHON=/path/to/venv/bin/python` when selecting an
interpreter for `run_python.sh`. Do not change Python environments blindly to
solve an ABI mismatch. First locate the imported module and check which build
and interpreter are in use.

## Read molecules efficiently

The preferred throughput order is:

1. `slurp()` when the collection fits in memory.
2. `MolReaderContext` for streaming, or when reader-specific features are needed.
3. Reading, tokenising and parsing lines in Python, only when the application's
   format actually requires it.

```python
from lillymol import slurp

molecules = slurp('input.smi', max_molecules=1000,
                  largest_fragment=True, skip_invalid_valence=True)
if molecules is None:
    raise RuntimeError('molecule input failed')
# An empty returned collection is different from a read failure.
```

The preprocessing above is optional, not a migration default: it changes the
dataset. The limit counts accepted molecules after filtering. `slurp` parses
and collects molecules natively, avoiding a Python iteration for each record.
It returns Python molecule objects, so the whole collection still costs memory.
SDF metadata options belong to `MolReaderContext`, not `slurp`.

```python
from lillymol import MolReaderContext

with MolReaderContext('input.sdf', sdf_identifier='CHEMBL_ID') as reader:
    for mol in reader:
        print(mol.name(), mol.natoms())
```

No global RDKit-style sanitisation pass is required simply to construct a
LillyMol molecule. Chemical standardisation and `valence_ok()` are distinct
operations; parsing successfully does not guarantee acceptable valence.

## Verified API starting points

These are routes into the current bindings, not an exhaustive compatibility
layer. Consult the [API reference](LillyMolPython.md) and run the examples in
the actual environment before extending an application.

| RDKit operation | LillyMol starting point | Semantics to check |
| --- | --- | --- |
| `Chem.MolFromSmiles(s)` | `MolFromSmiles(s)` | Returns `None` on parsing failure; validation is separate |
| `Chem.Mol(m)` | `Molecule(m)` | Copies the molecule and keeps atom numbering; incurs copying cost |
| `Chem.MolToSmiles(m)` | `m.unique_smiles()` for identity, `m.smiles()` for ordinary output | Different canonical SMILES across toolkits are expected |
| `m.GetNumAtoms()` | `m.natoms()` | Agree on explicit-hydrogen handling |
| Atom access | `m[i]` | Keep the molecule alive; prefer molecule-level indexed methods in hot loops |
| Atomic numbers | `m.atomic_numbers()` | Bulk call; avoids one call per atom |
| Degree | `m.ncon(i)` | Connection count, not sum of bond orders |
| Formal charge | `m.formal_charge(i)` | Does not implicitly assign biological charge states |
| Hydrogen count | `m.hcount(i)` | Compare implicit/explicit H policy on representative cases |
| Aromatic atom | `m.is_aromatic(i)` | Molecule-level accessor triggers perception as needed |
| Neighbours | `m.connections(i)` | One call returns neighbour indices |
| Iterate bonds | `m.bonds()` | Each undirected bond once; ordering need not match RDKit |
| Bond endpoints | `bond.a1()`, `bond.a2()` | Zero-based indices of this molecule |
| Bond ring membership | `bond.nrings() > 0` | Populate ring/aromaticity caches first |
| Substructure matching | `SubstructureQuery`, or tool-like `TSubstructure` | Check match-count and embedding policies; see [tsubstructure.md](tsubstructure.md) |
| Atom/bond properties or attached Python values | Python-owned sidecars | See [attaching Python variables](AttachingPythonVariables.md) |

## Lazy perception and aromatic bonds

LillyMol calculates rings and aromaticity on demand. `Atom` and `Bond` objects
cannot ask their owning molecule to populate those caches. Before reading
aromaticity or ring information directly from bonds, call:

```python
mol.compute_aromaticity_if_needed()
```

For indexed atom properties, prefer molecule-level accessors such as
`mol.is_aromatic(i)` over inferring aromaticity from a symbol or bond order.
Molecular edits can invalidate caches; repeat perception after an edit when
needed. Do not keep Atom/Bond/Ring views across topology-changing operations.

Aromatic bonds retain an underlying Kekule single/double order. Test
`bond.is_aromatic()` **before** single, double or triple predicates. Do not
translate an aromatic bond to a single or double feature accidentally.
The graph example demonstrates the ordering.

Ring counts can depend on SSSR choices. Compare the property the application
actually needs rather than assuming a particular ring list matches RDKit's.
LillyMol SMARTS also have different semantics in some cases: for example `-`
can match underlying Kekule single bonds. Consult the substructure skill and
validate patterns on positive and negative controls.

## Stereo, metadata and atom identity

A LillyMol `Chiral_Centre` stores an arrangement of neighbours. It is not an
RDKit chiral-tag integer or a CIP R/S label. Do not cast one representation into
the other's feature categories. Likewise, directional bonds alone do not define
a compatible RDKit bond-stereo feature. Record unsupported features explicitly
rather than silently filling their columns with zeros.

Use arrays or dictionaries keyed by atom indices, or sorted bond endpoint pairs,
for Python metadata. Those indices belong to one molecule and atom ordering.
Deleting/reordering atoms, extracting fragments, canonicalising by writing and
reparsing SMILES, and removing explicit hydrogens can invalidate alignment.
Copy or remap the metadata explicitly. Same-sized arrays do not prove alignment.
Molecule and Atom also support general-purpose unsigned integer user data via
`user_data_key` accessors, backed by existing C++ slots. These do not retain
Python objects or create a registry. The bindings do not expose the proposed
`set_void_ptr/get_void_ptr` API or arbitrary attributes on Molecule/Atom/Bond
wrappers; see the annotation guide for the supported integer methods.

## Minimise Python/C++ crossings

Often the expensive part is how many times Python enters C++, not the C++
chemistry. Prefer native I/O, bulk accessors, batch APIs and operations that
answer a complete question. Cache values that do not change within a loop.
Avoid constructing repeated Atom/Bond wrappers merely to retrieve properties
already available through `Molecule`.

Batching is not automatically faster: inspect ownership and copies. Passing
`vector<Molecule>` can copy every molecule; pointer-based interfaces avoid that
where supported. Profile the real workload before claiming improvement.
The teaching graph deliberately keeps a simple Python loop and documents its
remaining per-atom/per-bond crossings. A production featurizer may justify a
C++ batch operation returning arrays.

Only a small subset of LillyMol CLI tools has Python bindings. Exposing a CLI
algorithm through Python has usually incurred some performance loss, ranging
from small to more substantial. Do not assume every executable is importable,
or that a bound tool matches CLI throughput. For an existing bulk CLI task,
measure both paths; an appropriately batched subprocess can be a good choice.

## A practical migration loop

- Inventory RDKit calls and pin the application version (especially Chemprop).
- Decide whether the goal is equivalent inputs for an existing model, or a new
  model using LillyMol chemistry. Define preprocessing and feature semantics.
- Translate a small representative set: charged and aromatic structures, salts,
  explicit hydrogens, heterocycles, stereochemistry and invalid input.
- Compare graph alignment and feature arrays before comparing model predictions.
  Canonical SMILES equality across toolkits is not the acceptance criterion.
- Profile input, perception, feature generation, conversion to arrays and model
  execution separately. Benchmark optimised builds and record versions.
- If an operation should be straightforward but is unavailable, inspect the
  nanobind source/tests and consider a small reusable binding addition. Do not
  silently substitute another toolkit or a chemically different calculation.

For maintainers, add focused tests under `src/nanobind` when extending bindings.
The example target is `//nanobind:rdkit_migration_test`.

## Bond conjugation

Use `zip(mol.bonds(), mol.bond_conjugation())` to obtain each undirected
bond and its 0/1 conjugation flag. No bond-number lookup is needed. Duplicate
the flag when constructing two directed edges. Recompute after molecular edits.
Neutral and charge-separated nitro forms are supported without changing the
molecule. See [Chemprop conjugation notes](ChempropPorting.md#bond-conjugation)
for the definition, comparison results and remaining compatibility differences.

## Atom chirality tags

`mol.atom_chiral_tags()` provides stored tetrahedral orientation in connection
order, rather than CIP R/S. See [the conventions](ChempropPorting.md#stored-atom-chirality),
especially the virtual final connection for implicit hydrogen or lone pair.
