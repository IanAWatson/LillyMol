# Associating Python data with LillyMol molecules, atoms and bonds

Keep Python annotations in Python-owned dictionaries or arrays alongside the
molecule. This supports molecule metadata, per-atom features and bond labels
without placing Python object pointers inside C++ objects.

The current nanobind Molecule, Atom and Bond wrappers do **not** accept arbitrary
attributes such as `atom.score = 0.5`. They also do not expose the proposed
`set_void_ptr/get_void_ptr` registry methods. Earlier drafts of this document
and the unintegrated `ObjectRegistry` prototypes described such a proposal;
those prototypes are not an installed LillyMol Python API. Do not infer support
from examples that fall back to a stub object.

## Working example

```python
from lillymol import MolFromSmiles

mol = MolFromSmiles('CCO')
assert mol is not None
annotations = {
    'molecule': {'source': 'example'},
    'atoms': {0: {'score': 0.5}},
    'bonds': {(0, 1): {'selected': True}},
}
assert annotations['atoms'][0]['score'] == 0.5
```

Atom keys are zero-based molecule indices. For undirected bonds, use sorted
endpoint pairs so `(i, j)` and `(j, i)` identify the same bond:

```python
for bond in mol.bonds():
    key = tuple(sorted((bond.a1(), bond.a2())))
    annotations['bonds'].setdefault(key, {'selected': False})
```

For dense numerical features, an array with one row per atom or bond is often
more suitable than individual dictionaries. Keep the row-to-atom or
row-to-bond mapping with the array. Each molecule needs its own annotation
scope: atom 0 in one molecule is not atom 0 in another.

The tested [I/O and annotations example](../../src/nanobind/examples/rdkit_migration/io_and_annotations.py)
shows sidecars, molecule copying and independent metadata copies. The
[graph example](../../src/nanobind/examples/rdkit_migration/molecule_graph.py)
shows annotations attached to a Python graph record rather than to Atom or
Bond wrappers.

## Copying and alignment

`Molecule(mol)` copies the chemical object and preserves its atom order. It
does not copy an external annotations dictionary. Choose sharing deliberately,
or copy the annotations explicitly:

```python
import copy
from lillymol import Molecule

clone = Molecule(mol)
clone_annotations = copy.deepcopy(annotations)
clone_annotations['atoms'][0]['score'] = 0.9
assert annotations['atoms'][0]['score'] == 0.5
```

Any operation that deletes, inserts or reorders atoms can invalidate indices:
fragment extraction, largest-fragment selection, explicit-hydrogen removal,
reactions and SMILES round trips all need attention. Equal atom counts do not
prove that an old annotation array still aligns. Rebuild it or retain an
explicit old-to-new mapping supplied by the operation. Discard annotations
whose meaning no longer applies to the transformed molecule.

Retain the owning Molecule while using borrowed Atom/Bond/Ring objects, and
avoid retaining such views across topology changes. Sidecar arrays indexed by
integers avoid depending on wrapper identity, but do not solve index remapping.
Python owns the annotation values; normal Python references determine their
lifetime. They are not automatically saved in SMILES, SDF, or a molecule copy.

## Why not put a Python object in a C++ void pointer?

C++ user-data pointers are not a Python lifetime-management protocol. Assigning
a raw `PyObject*` would not make internal molecule/atom copies increment its
reference count. A safe future registry binding would need explicit ownership,
copy, release and registry-isolation semantics, and tests against actual
molecule operations. It would also need a separate design for bonds rather
than assuming Atom's implementation applies to every class.

The integer-key registry proposal avoids dereferencing Python object pointers,
but still has semantic traps: releasing one shared key invalidates every copy
using that key; independent registries can collide unless keys are isolated;
and surviving keys do not establish that annotations remain chemically valid
after edits. Those concerns are reasons to prefer explicit sidecars for the
current migration work, not instructions to add pointer bindings casually.
