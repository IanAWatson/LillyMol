# LillyMol Python API Reference

This document is the API reference for the public LillyMol Python modules. For an
orientation to the Python interface, performance model, and common workflows, see
[README.md](README.md). For build and packaging instructions, see
[Build.md](Build.md). For RDKit applications and graph-learning integrations,
see [RDKitMigration.md](RDKitMigration.md) and [ChempropPorting.md](ChempropPorting.md).
For Python-owned molecule, atom and bond annotations, see
[AttachingPythonVariables.md](AttachingPythonVariables.md).

The current Python bindings are built with nanobind. Earlier LillyMol Python
bindings used CLIF internally and then pybind11; those are historical details for
most users. The primary public module is `lillymol`. Compatibility modules such
as `lillymol_io`, `lillymol_tools`, and `lillymol_tsubstructure` re-export from
`lillymol` for older split-module imports.

## Philosophy
LillyMol has no concept of changeable and unchangeable molecules. Any molecule
can be altered at any time. This simplifies interaction with Molecules. In the
python implementation it does raise some risks of errors, while making certain operations
easier. Read on...

This works because the LillyMol Molecule is a very lazy object. It never computes
things like fragment membership, ring membership, aromaticity or canonical
ordering unless requested. So if you remove an atom, or bond, it will destroy any
information it has about those derived quantities. Only if requested will any
be recomputed.

This has many advantages. For example if a molecule is built from a smiles
and then the only thing ever requested is the number of atoms, that will be
very cheap. If the number of fragments is requested, then only fragment membership
is computed. Even if the most expensive derived property, the canonical order,
is requested, the actual unique smiles will not be generated unless requested.

While this generally works well, there is one caveat. Because of this, things
like Rings and Bonds, by default, do not know if they are aromatic or not, or
if they are in a ring or not. Since neither one knows anything about being in
a Molecule, the following does *not* do what it looks like
```
benzene.build_from_smiles('c1ccccc1')
benzene.ring(0).is_aromatic()    # False. Aromaticity has not been perceived.
```
Note that it does not raise - it returns a plausible wrong answer, quietly.
After anything that perceives aromaticity, it is right
```
if benzene.is_aromatic(0):       # Asking the Molecule perceives aromaticity
  ....
benzene.ring(0).is_aromatic()    # True
```
See [The lazy Molecule](README.md#the-lazy-molecule) for which call forces what.
In this case `benzene.is_aromatic(0)` meant that the Molecule needed to 
compute fragment membership, ring membership and aromaticity. Then
when the first ring, `ring(0)` was queried, it now knew that it was
aromatic.

Again, this is only an issue if you will be querying molecular properties
via Atoms, Bonds or Rings. If you get this information by asking the
Molecule, this happens automatically. If you are going to query individual
objects for things like aromaticity and ring membership start with
```
mol.compute_aromaticity_if_needed()
```
which will ensure that aromaticity information is propagated throughout
all parts of the molecule - and if that has already been done, this does
nothing.

Atoms do not know if they are in a ring or not, nor whether 
they are aromatic, or what fragment they are in. Fragment membership, 
ring  membership and aromaticity are molecular properties.
Same with chirality. Bonds are slightly different, in that Bonds do
know their ring membership, and if they are aromatic or not. But again
these quantities are not computed by default.

## Using LillyMol Python
The Molecule functionality must be imported
```
from lillymol import *
```
For those familiar with RDKit, this enables
```
m = MolFromSmiles('c1ccccc1')
```
and if an invalid smiles is encountered, None will be returned. There
is also a list form of this
```
mols = MolFromSmiles(["C", "CC", "C1CC1"])
```
which returns a list of molecules. This may offer speed advantages
depending on the structure of the program.

And for clarity
```
mol = LillyMolFromSmiles("C methane")
```
also works.


There are other means by which molecules can enter the system.

```
m = Molecule()
```
instantiates an empty molecule. That can then be constructed via something like
```
m.build_from_smiles('c1ccccc1')
```
which returns True if successful. The same Molecule can be re-used any number of
times with the `build_from_smiles` method, which first cleans out all atoms before
starting. See discussion of the addition operators later.

Molecules can also be read from files, which will likely be the most common case.

```
from lillymol_io import *

reader = Reader()
if not reader.open('/path/to/file.smi', FileType.SMI):
  logging.error('Cannot open...')

for m in reader:
  print(m)
```
This will print the smiles and name of each molecule. If reading a 
.sdf file, use `FileType.SDF`. LillyMol has a wide variety of directives
for reading .sdf files, many of which are now available via python.

Note that there will never be a None molecule returned. If a connection
table error is encountered, reading will cease. The Reader class has
a `set_ignore_connection_table_errors` method, which allows you
to set the number of otherwise fatal errors that are ignored. Warnings
will flash by on stderr, but nothing will show up in python. 

LillyMol has always operated on the principle that your input should
be correct. That said, it would not be hard to add an option to return
a None molecule in the event of an otherwise ignored error.

Note that in LillyMol a molecule with an invalid valence is a valid molecule.
If you don't want molecules with valence errors, use `skip_invalid_valence=True`
in `MolReaderContext`, or call `valence_ok()` yourself when more detailed control
is needed.

A more pythonic way of reading structures is available as
```
  with MolReaderContext('/path/to/file.sdf') as reader:
    for mol in reader:
      for atom in mol:
        ...
```
`MolReaderContext` is itself the iterator returned by the context manager. It also
has a `next()` method that returns a molecule or `None`, plus methods such as
`molecules_read()` and `set_ignore_connection_table_errors()`.

Common preprocessing can be applied while molecules are read. This uses the same
`MoleculePreprocessing` object used by LillyMol command line tools.
```
from lillymol_io import MolReaderContext

with MolReaderContext('/path/to/file.smi', largest_fragment=True,
                   remove_chirality=True, remove_isotopes=True) as reader:
  for mol in reader:
    ...
```
The preprocessing keyword options are `largest_fragment`, `remove_chirality`,
`remove_cis_trans_bonds`, and `remove_isotopes`. They default to `False`, so a
plain `MolReaderContext(fname)` preserves the input molecule as before.

`MolReaderContext` can also skip molecules that are syntactically readable but
not wanted in a downstream workflow:

```python
with MolReaderContext('/path/to/file.smi',
                      skip_invalid_valence=True,
                      skip_non_organic=True,
                      skip_non_periodic_table_elements=True) as reader:
  for mol in reader:
    ...

  print(reader.skipped_invalid_valence())
  print(reader.skipped_non_organic())
  print(reader.skipped_non_periodic_table_elements())
  print(reader.molecules_skipped())
```

Preprocessing is applied before the skip tests, matching tools such as
`fileconv`. For example, `largest_fragment=True` can remove a metal counterion
before `skip_non_organic=True` is checked. If more than one skip condition
matches a molecule after preprocessing, it is counted against the first matching
condition in this order: invalid valence, non-organic atoms,
non-periodic-table elements. The
`skip_non_periodic_table_elements` option temporarily enables LillyMol's
process-global auto-creation of element symbols and arbitrary-length atomic
symbols while the reader is active, so tokens such as `[Qq]` can be read and then
rejected by the filter.

SDF naming can also be controlled from `MolReaderContext`. By default LillyMol uses
the first SDF header line as the molecule name. To use a specific SD data tag as
the identifier:
```
with MolReaderContext('/path/to/file.sdf', sdf_identifier='CHEMBL_ID') as reader:
  for mol in reader:
    print(mol.name())
```
By default this produces names like `CHEMBL_ID:CHEMBL123`; use
`prepend_sdfid=False` if only the tag value should become the molecule name.

To retain SD tag data in the molecule name, ask for JSON form. With
`all_sdf_tags=True`, every SD tag is included in the JSON object.
```
with MolReaderContext('/path/to/file.sdf', sdf_tags_to_json=True,
                   all_sdf_tags=True) as reader:
  for mol in reader:
    print(mol.name())
```
There is also a `first_sdf_tag=True` option for using the first SD data item as
the molecule name.

If you want SD tag data as structured Python data, keep the SDF tags while
reading and call `sdf_tags()` on the molecule. Multi-line SD values are returned
as one string with embedded newline characters.
```
with MolReaderContext('/path/to/file.sdf', keep_sdf_tags=True) as reader:
  for mol in reader:
    tags = mol.sdf_tags()
    print(tags.get('CHEMBL_ID'))
```
Without `keep_sdf_tags=True`, `mol.sdf_tags()` returns an empty dictionary.

When the same read settings are reused, collect them in a `ReaderOptions` object.
This is often clearer than passing several keyword arguments repeatedly.
```
from lillymol_io import MolReaderContext, ReaderOptions

options = ReaderOptions(largest_fragment=True,
                        sdf_identifier='CHEMBL_ID',
                        prepend_sdfid=False)

with MolReaderContext('/path/to/first.sdf', options=options) as reader:
  for mol in reader:
    ...

with MolReaderContext('/path/to/second.sdf', options=options) as reader:
  for mol in reader:
    ...
```
`ReaderOptions` has the same fields as the keyword arguments: `largest_fragment`,
`remove_chirality`, `remove_cis_trans_bonds`, `remove_isotopes`,
`keep_sdf_tags`, `sdf_identifier`, `sdf_tags_to_json`, `all_sdf_tags`,
`first_sdf_tag`, `prepend_sdfid`, `mdlquiet`, `skip_invalid_valence`,
`skip_non_organic`, `skip_non_periodic_table_elements`, and `max_molecules`. The fields are
mutable, and an existing
`MolReaderContext` can be updated with `reader.apply_options(options)`.

`MolReaderContext` stores these SDF naming options on the reader, so separate
`MolReaderContext` objects can use different SDF identifiers at the same time. The
older module-level SDF functions still change the global MDL/SDF defaults used
by raw `Reader` objects and by newly created reader-local options.

`ReaderContext` remains available as a compatibility alias for `MolReaderContext`.
`ContextWriter` remains available as a compatibility alias for `MolWriterContext`.

`MoleculePreprocessing` can also be used directly when you want explicit control.
`process()` changes the molecule supplied, while `process_copy()` leaves the
original molecule unchanged.
```
from lillymol import MolFromSmiles
from lillymol_io import MoleculePreprocessing

mol = MolFromSmiles('C.CC example')
prep = MoleculePreprocessing(largest_fragment=True)
fragment = prep.process_copy(mol)
```

The loop above also shows that a molecule is iterable, and a stream
of Atom objects is returned. In LillyMol, Atoms know nothing about
a Molecule, so if you want the atom number something like
```
for atom_number, atom in enumerate(mol):
  print(f'atom {atom_number} atomic number {atom.atomic_number()}')
```
the atoms are iterated in sequential order, so enumerate works.

While an Atom does not know anything about being part of a Molecule,
the Molecule can query each of its atoms for properties associated
with each atom. Therefore
```
m.atomic_number(3)
m[3].atomic_number()
```
both report the atomic number of atom 3. The first queried the
molecule, and the second retrieved the third atom and asked it
for the atomic number. In terms of efficiency, the first method
will be more efficient in python.

Both `MolReaderContext` and `slurp` accept `max_molecules=N` to return at
most N molecules **after filtering**, in input order:

```python
from lillymol import slurp

with MolReaderContext("input.smi", max_molecules=1000) as reader:
    for mol in reader:
        ...

mols = slurp("input.smi", max_molecules=1000, skip_non_organic=True)
```

The default, `None`, means unlimited; zero returns no molecules and negative
values raise `ValueError`. The input must still be openable. Reading stops
without parsing records beyond the limit. Limited `slurp` calls do not count
the entire file or allocate storage for all its molecules.
The limit can also be specified in `ReaderOptions`. Updating a context via
`apply_options` applies the new limit to the total number already returned;
it does not reset that count. `molecules_read()` still counts input molecules,
including those skipped by filters.

For bulk reading, `slurp` reads all molecules into a Python list:

```python
from lillymol import slurp

mols = slurp("input.smi")
mols = slurp("input.smi", largest_fragment=True, remove_isotopes=True,
             skip_invalid_valence=True)
```

All options after the filename are keyword-only. The supported preprocessing
options are `largest_fragment`, `remove_chirality`, `remove_cis_trans_bonds`, and
`remove_isotopes`. Filtering options are `skip_invalid_valence`,
`skip_non_organic`, and `skip_non_periodic_table_elements`. They default to
`False`. Preprocessing runs before filtering, just as in `MolReaderContext`;
for example, largest-fragment selection can remove a non-organic counterion
before the organic-only check. Retained molecules remain in input order.

Reusable preprocessing and filtering settings can be supplied as `ReaderOptions`
instead of individual keywords:

```python
from lillymol import ReaderOptions, FileType

options = ReaderOptions(largest_fragment=True, skip_non_organic=True)
mols = slurp("input.smi", options=options)
mols = slurp("input.dat", options=options, file_type=FileType.SMI)
```

Do not combine `options=` with individual preprocessing/filtering keywords or
`max_molecules=`; put the limit in the options object instead.
`file_type=` may accompany either form and takes precedence over the filename
suffix. Without it, the format is inferred from the suffix, with SMILES as the
fallback for an unrecognized suffix. SDF structures can be read, but SDF tag and
naming controls remain with `MolReaderContext`; non-default SDF metadata fields
in an options object are rejected rather than silently ignored.

An empty file, or a file where all molecules are filtered out, returns `[]`.
An open or molecule-reading failure returns `None` instead of a partial list.
Filtering skips successfully parsed molecules; it does not enable skipping
malformed input records. Invalid option combinations raise an exception.
`slurp` requires a countable file and does not support stdin. Use
`MolReaderContext` for streaming or when skipped-molecule statistics are needed.

The bulk reader preallocates molecule storage and performs preprocessing and
filtering in C++ before constructing the Python list. With default options, it
uses the original direct-read loop without per-molecule preprocessing checks.

## Molecule Methods
Methods that answer a yes or no question return a Python `bool`, so `is True` works.
Atom, bond, ring and fragment numbers are checked: an out of range number raises `IndexError`
rather than reaching the C++ code. Methods that change a molecule and return nothing useful return `None`.

The most common methods for a Molecule currently implemented are

| Method | Description |
| ------ | ----------- |
| name() | The name of the molecule |
| set_name(string) | Set the name |
| natoms() | Number of atoms (explicit atoms only) |
| empty() | True if there are no atoms in the molecule |
| GetNumAtoms() | Number of atoms (explicit atoms only) |
| resize(n) | keep only the first n atoms |
| add_atom(z) | add an atom with atomic number z. Returns the atom number |
| nedges() | Number of bonds, that is the number of edges in the molecular graph |
| nbonds(atom) | Sum of bond orders at 'atom', aromatic bonds count 1.5. Not the number of neighbours; use the Atom's ncon() for that |
| bonds() | Iterable collection of Bonds |
| rings() | The SSSR rings as Ring objects, smallest ring first |
| copy() | Independent copy. Also `Molecule(other)`, `copy.copy(m)` and `copy.deepcopy(m)`; see [Copying a molecule](#copying-a-molecule) |
| nrings() | Number of SSSR rings |
| nrings(atom) | Ring membership of 'atom' |
| is_ring_atom(atom) | True if 'atom' is in a ring |
| IsInRing(atom) | True if 'atom' is in a ring |
| in_ring_of_size(atom, rsize) | True if 'atom' is in a ring of size 'rsize' |
| in_ring_of_given_size(atom, rsize) | Alias for `in_ring_of_size` |
| IsAtomInRingOfSize(atom, rsize) | True if 'atom' is in a ring of size 'rsize' |
| ring_bond_count(atom) | Number of ring bonds involving 'atom' |
| get_ring_membership() | Ring membership for each atom |
| number_ring_systems() | Number of ring systems in the molecule |
| fused_system_identifier(atom) | Fused system identifier for 'atom' |
| fused_system_size(atom) | Size of fused system containing 'atom' |
| label_atoms_by_ring_system() | Fused system identifier for each atom |
| label_atoms_by_ring_system_including_spiro_fused() | Ring systems span spiro fusions |
| ring(number) | Fetch a particular ring |
| rings() | Iterable collection of all rings |
| in_same_ring(a1, a2) | True if a1 and a2 are in the same ring | 
| in_same_ring_system(a1, a2) | True if a1 and a2 are in the same ring system |
| largest_ring_size() | Number of atoms in largest ring |
| number_ring_systems() | Number of ring systems - naphthalene counts as 1 |
| is_spiro_fused(atom) | True if 'atom' is a spiro fusion |
| amw() | Average Molecular Weight |
| molecular_formula() | Molecular Formula |
| natoms(atomic_number) | Number of atoms with atomic number |
| natoms(atomic_symbol) | Number of atoms with atomic symbol |
| exact_mass() | Exact Mass |
| ncon(atom) | Number of edges (bonds) to 'atom' |
| connections(atom) | List of all atoms attached to 'atom' |
| other_atom(atom, n) | Atom number of n'th connection to 'atom' |
| attached_heteroatom_count(atom) | Number of heteroatoms attached to 'atom ' |
| is_aromatic(atom) | True if 'atom' is aromatic |
| compute_aromaticity_if_needed() | Compute fragments, rings and aromaticity |
| aromatic_atom_count() | Number of aromatic atoms |
| aromatic_ring_count() | Number of aromatic rings |
| atomic_number(atom) | Atomic number of 'atom' |
| user_data_key() | Molecule-level general-purpose unsigned pointer-width integer; initially zero |
| set_user_data_key(value) | Store a molecule-level integer; zero clears it; no Python ownership |
| atom_user_data_key(atom) | Read an atom's integer user data without creating an Atom wrapper |
| set_atom_user_data_key(atom, value) | Store an atom's integer user data; invalid atom raises IndexError |
| clear_atom_user_data_keys() | Clear all atom slots, leaving the molecule-level slot unchanged |
| atomic_symbol(atom) | Atomic symbol of 'atom' |
| set_atomic_number(atom, atomic_number) | Change an element |
| add_bond(atom1, atom2, bond_type) | Add a bond. `bond_type` is a `BondType`, see [Bond types](#bond-types). Returns None. Raises `IndexError` for an atom number outside the molecule, `ValueError` if the two atoms are the same or already bonded |
| set_bond_type_between_atoms(atom1, atom2, bond_type) | Change an existing bond. Returns None. Raises `ValueError` if the atoms are not bonded, `IndexError` for an atom number outside the molecule |
| is_halogen(atom) | True if 'atom' is a Halogen |
| remove_atom(atom) | Remove an atom |
| remove_atoms(list, flag) | Remove all atoms where list[i] == flag |
| remove_atoms(Set_of_Atoms) | Remove the atoms in the set |
| remove_atoms(numpy_array, flag) | Remove atoms where numpy_array[i] == flag |
| remove_non_periodic_table_elements() | Remove any non-natural atoms |
| remove_all(atomic_number) | Remove all atoms with atomic_number |
| move_to_end_of_connection_table(z) | Move all atoms with atomic number z to end of connection table |
| chop(n) | Remove the last 'n' atoms in the molecule |
| organic_only() | True if only C, N, O, F, P, S, Cl, Br, I |
| remove_explicit_hydrogens() | Remove explicit Hydrogens |
| RemoveHs() | Remove explicit Hydrogens |
| implicit_hydrogens(atom) | Number of implicit Hydrogens on 'atom' |
| explicit_hydrogens(atom) | Number of explicit Hydrogens attached to 'atom' |
| make_implicit_hydrogens_explicit() | Make implicit Hydrogens into explicit Atoms |
| AddHs() | Make implicit Hydrogens into explicit Atoms |
| hcount(atom) | Sum of implicit and explicit Hydrogens for 'atom' |
| implicit_hydrogens_known(atom) | True if 'atom' has [] in smiles |
| saturated(atom) | True if 'atom' is fully saturated |
| pi_electrons(atom) | Pi electrons on 'atom' |
| lone_pair_count(atom) | Lone pairs on 'atom' |
| remove_all(atomic_number) | Remove all instances of that atom type |
| remove_bonds_to_atom(atom) | Remove all bonds involving 'atom' |
| remove_edge(edge) | Remove a bond by bond number |
| remove_bond_between_atoms(a1, a2) | Remove the bond between a1 and a2. Returns None. Raises `ValueError` if the atoms are not bonded, `IndexError` for an atom number outside the molecule |
| remove_all_bonds() | All atoms become their own fragment |
| smarts_equivalent_for_atom(atom) | Smarts for 'atom' |
| hybridization(atom) | RDKit-like computed atom hybridization; see [hybridisation](/docs/Molecule_Lib/hybridisation.md) |
| number_fragments() | number of fragments |
| fragment_membership(atom) | Fragment number for 'atom' |
| atoms_in_fragment(frag) | Number of atoms in a fragment |
| delete_fragment(frag) | Delete a fragment |
| delete_all_fragments_except(frag) | Keep only zero-based fragment `frag`, in place; return atoms removed. Empty/single-fragment molecules and invalid indices raise `ValueError`. |
| remove_fragment_containing_atom(atom) | Remove fragment containing atom |
| reduce_to_largest_fragment() | Discard all but the largest fragment |
| reduce_to_largest_fragment_carefully() | Contains heuristics to do a better selection |
| get_fragment_membership() | Return a list of fragment memberships |
| create_components() | Return a list of Molecules from a multi fragment molecule |
| to_scaffold() | Remove all non-scaffold atoms in place |
| scaffold() | Return a new molecule containing the scaffold |
| canonical_rank(atom) | Canonical rank for 'atom' |
| canonical_ranks() | Canonical rank of each atom |
| symmetry_class(atom) | Symmetry class for 'atom' |
| symmetry_equivalents(atom) | A list of the atoms equivalent to 'atom' |
| number_symmetry_classes() | Number symmetry classes |
| build_from_smiles(smi) | Build from smiles |
| smiles() | Smiles |
| unique_smiles() | Unique smiles |
| random_smiles() | Random smiles |
| isotopically_labelled_smiles() | Each atom has isotope according to atom number |
| unique_kekule_smiles() | Unique Kekule form (expensive to compute) |
| smarts() | Molecule as smarts - does not work for searching |
| smiles_starting_with_atom(atom) | smiles where 'atom' is the first atom |
| smiles_atom_order() | atom order in must recent smiles produced |
| renumber_atoms(new_number) | Renumber atoms in place. `new_number[i]` is the new atom number for current atom `i`. Returns None |
| are_bonded(a1, a2) | True if a1 and a2 are bonded |
| add(Molecule other) | Add the atoms and bonds of 'other' |
| remove_hydrogens_known_flag_to_fix_valence_errors | Remove problematic square brackets |
| unset_all_implicit_hydrogen_information(atom) | Discard the implicit Hydrogen count held for 'atom' |
| formal_charge(atom) | Formal charge on atom |
| set_formal_charge(atom, charge) | Set formal charge on atom |
| has_formal_charges() | True if any atom has a formal charge |
| number_formal_charges() | Number of formally charged atoms |
| net_formal_charge() | Net formal charge |
| number_chiral_centres() | Number of chiral centres |
| remove_all_chiral_centres() | Remove all chiral centres |
| chiral_centre_at_atom(atom) | Return the Chiral_Centre on 'atom' |
| invert_chirality_on_atom(atom) | Invert the chirality at 'atom'. Returns None. Raises `ValueError` if 'atom' is not a chiral centre |
| chiral_centres() | Iterable list of Chiral_Centre |
| isotope(atom) | Isotope on 'atom' |
| set_isotope(atom, iso) | Set isotope |
| set_isotopes(Set_of_Atoms, iso) | Set isotope for atoms in the set |
| set_isotopes(numpy_array) | Set each isotope |
| remove_isotopes() | Remove all isotopes |
| number_isotopic_atoms() | Number of atoms with non zero isotopes |
| bonds_between(a1, a2) | Bonds between atoms |
| longest_path() | Longest through bond path |
| atoms_on_shortest_path(a1, a2) | Set_of_Atoms holding atoms on one shortest path between a1 and a2. May return None |
| all_atoms_between(a1, a2) | Set_of_Atoms holding all atoms on shortest paths between a1 and a2, in breadth-first order. May return None |
| down_the_bond(a1, a2) | Return all atoms found by looking down the a1->a2 bond. May return None |
| atoms_by_radius(starting_atoms, max_radius) | List of Set_of_Atoms grouped by exact minimum bond distance |
| atom_map_number(atom) | Atom map number on 'atom' |
| set_atom_map_number(atom, nbr) | Set atom map number |
| reset_atom_map_numbers() | Remove all atom map numbers |
| atom_with_atom_map_number(number) | Atom with atom map number |
| bond_length(a1, a2) | Bond distance |
| bond_angle(a1, a2, a3) | Bond angle |
| dihedral_angle(a1, a2, a3, a4) | Dihedral angle |
| signed_dihedral_angle(a1, a2, a3, a4) | Dihedral angle, may be negative |
| distance_between_atoms(a1, a2) | Distance between atoms - bonded or not |
| longest_intra_molecular_distance() | Longest inter atom distance |
| shortest_nonbonded_distance() | Closest non-bonded pair as NonbondedDistance, or None if no pair exists |
| x(atom) | x coordinate of 'atom' |
| y(atom) | y coordinate of 'atom' |
| z(atom) | z coordinate of 'atom' |
| setx(atom, x) | Set x coordinate of 'atom' |
| sety(atom, y) | Set y coordinate of 'atom' |
| setz(atom, z) | Set z coordinate of 'atom' |
| setxyz(atom, x, y, z) | Set coordinates of 'atom' |
| centroid() | Geometric centroid of all atoms as Coordinates; ValueError for an empty molecule |
| translate(x, y, z) | Translate atoms |
| translate(delta) | Translate all atoms by a Coordinates displacement |
| translate_coordinates(delta) | Alias for translate(delta) |
| highest_coordinate_dimensionality() | Will be 3 of 3D coordinates available |
| discern_chirality_from_3d_structure() | Use geometry to discern chiral centres. Returns True if the molecule has 3D coordinates and every candidate centre was assigned, False otherwise. A False return can mean non-3D input (a zero coordinate dimension) or a centre that could not be assigned; a message is written to stderr |
| dihedral_scan(a2, a3, angle, bump_check=0.0) | Return a list of flat float32 NumPy coordinate arrays for rotations around the a2-a3 bond |
| non_sssr_rings() | Number of non Smallest Set of Smallest Rings rings |
| non_sssr_ring(i) | The i'th non-SSSR ring |
| partial_charges(method) | Return an independently owned float32 NumPy array of partial charges |
| \__eq__ | True if m1 == m2. Will use unique smiles if necessary |
| m1 += m2 | Adds atoms and bonds from m2 to m1 |
| m1 + m2 | Returns a new molecule containing m1 and m2 |
| \__iter__ | List of Atoms |
| \__getitem__ | Get i'th atom |
| \__len__ | Number of atoms |
| \__eq__ | True if molecules contain same structures |
| \__contains__ | True of molecule contains atomic number |
| valence_ok() | True if all atoms have an OK valence |
| ok | True if the internal state of the Molecule is ok |
| debug_string() | String representation of internal state: print(m.debug_string())|
| GetAtomWithIdx(atom) | Alias for `atom(atom)` |
| GetAtoms() | Alias for iterating over the molecule: an iterator over Atoms |
| GetBonds() | Alias for `bonds()` |
| GetBondWithIdx(bond) | Alias for `bond(bond)` |
| GetNumBonds() | Alias for `nedges()` |
| GetNumHeavyAtoms() | Number of atoms that are not hydrogen |
| GetRingInfo() | Alias for `ring_info()` |
| NumAtomRings(atom) | Alias for `nrings(atom)` |
| atom(atom) | The Atom object for 'atom' |
| bond(bond) | The Bond with bond number 'bond'. Bond numbers are set by `assign_bond_numbers_to_bonds()`. Raises `IndexError` for an out of range number |
| amw_ignore_isotopes() | Average molecular weight, ignoring isotope labels |
| aromatic_smiles() | Aromatic SMILES |
| assign_bond_numbers_to_bonds() | Number the bonds in place. Returns None |
| atomic_numbers() | List of atomic numbers, one per atom |
| atoms_in_largest_fragment() | Number of atoms in the largest fragment |
| bump_check(dist) | Number of non-bonded atom pairs closer than 'dist' |
| change_to_graph_form() | Convert to the default graph form in place. Returns None |
| compute_distance_matrix() | Compute or recompute the topological distance matrix. Returns None |
| find_kekule_form(atoms) | Find a Kekule form for the atoms in the list, in place. Returns True if one was found |
| first_atom_with_isotope(isotope) | First atom with the isotope, or -1 if there is none |
| get_coordinates() | Coordinates as a flat list `[x0, y0, z0, x1, ...]` |
| get_coordinates_numpy() | Coordinates as a flat float32 NumPy array |
| set_coordinates_numpy(coords) | Set coordinates from a flat float32 NumPy array |
| is_organic(atom) | True if 'atom' is an organic element |
| isotopes() | Isotope value for each atom |
| label_atoms_by_atom_number() | Set each atom's isotope to its atom number |
| label_atoms_by_ring_system_including_spiro_fused_np() | Ring system identifier for each atom, as a NumPy int32 array |
| most_distant_pair() | Tuple `(a1, a2)` of the most separated pair of atoms |
| non_organic_atom_count() | Number of atoms that are not organic |
| number_records_text_info() | Number of retained SDF/text records |
| text_info() | Retained SDF/text records, as a list of strings |
| ok() | True if the internal state of the molecule is consistent. Mainly a debugging aid |
| remove_fragment(fragment) | Remove a zero-based fragment. Returns the number of atoms removed. Raises `IndexError` for an invalid fragment |
| remove_hydrogens_known_flag_to_fix_valence_errors() | Remove implicit hydrogen known flags that cause valence errors |
| revert_all_directional_bonds_to_non_directional() | Remove all directional bond annotations |
| ring_bond_counts() | Number of ring bonds for each atom |
| ring_info() | A RingInfo view of the molecule's rings |
| rotate(axis, angle) | Rotate all atoms about 'axis' (Coordinates) by 'angle'. Returns True if atoms were rotated, False for a molecule with fewer than two atoms |
| rotate(to_move, flag, axis, angle) | Rotate only the atoms where `to_move[i] == flag`. `to_move` must have one entry per atom. Returns True or False as for `rotate(axis, angle)` |
| sort_atoms(order) | Sort atoms into ascending order of 'order', one value per atom. Returns None |
| to_graph(mol2graph) | Convert to graph form under Mol2Graph control. Returns None |
| transform_to_non_isotopic_form(unset_implicit_h=1) | Replace isotope labels with the non-isotopic form. Returns the number of atoms whose isotope was removed |
| unsaturation(atom) | Bond order sum for 'atom' minus its number of connections, so the number of multiple bonds |
| remove_chiral_centre_at_atom(atom) | Remove the chiral centre at 'atom'. Returns True if one was removed, False if there was none |
| ----- | ----- |

### Bond types

`add_bond` and `set_bond_type_between_atoms` take a `BondType`:

| Member | Meaning |
| ------ | ------- |
| `BondType.SINGLE_BOND` | single bond |
| `BondType.DOUBLE_BOND` | double bond |
| `BondType.TRIPLE_BOND` | triple bond |
| `BondType.AROMATIC_BOND` | aromatic bond |

```python
from lillymol import *

m = Molecule()
a = m.add_atom(6)
b = m.add_atom(6)
m.add_bond(a, b, BondType.DOUBLE_BOND)   # returns None; ValueError if already bonded
print(m.nedges())                        # 1
```

### Copying a molecule

Any of these gives an independent copy. Changing the copy does not change the
original:

```python
import copy
from lillymol import *

m = Molecule()
m.build_from_smiles("c1ccccc1CCN")

c1 = Molecule(m)          # constructor
c2 = m.copy()             # method
c3 = copy.copy(m)         # shallow copy protocol
c4 = copy.deepcopy(m)     # deep copy protocol; same result, Molecule has no nested state
```

Note that the copy keeps the atom numbering of the original.

### Integer user-data copy policy

User-data integers are application values, not chemical properties or necessarily
registry indices. Atom copies retain their integer values. Molecule-level user
data defaults to zero in a new copy. The module function
`set_copy_user_specified_void_ptr_in_molecule_copy_constructor(1)` enables
copying that molecule-level value; pass zero to restore the default. This is a
process-wide policy and does not transfer ownership. See
[integer user data](AttachingPythonVariables.md#general-purpose-integer-user-data)
for range, lifetime, slot-exclusivity and propagation details.

### Graph form: the reduced molecular graph

`change_to_graph_form()` converts a molecule in place to LillyMol's reduced
graph form. It keeps the element of every atom and the connections between
them, and it simplifies the rest:

* explicit hydrogens are removed;
* bonds become single bonds, so aromatic and multiple bonds are removed;
* formal charges are removed.

```python
m = Molecule()
m.build_from_smiles("c1ccccc1C(=O)[NH3+]")
m.change_to_graph_form()
print(m.unique_smiles())     # OC(N)C1CCCCC1
```

The atoms and bonds that remain are the heavy atom skeleton. Molecules that
differ only in bond orders, aromaticity, hydrogens or charge usually have the
same graph form, so it is a natural way to compare or pair molecules by
connectivity.

`to_graph(mol2graph)` does the same reduction under the control of a `Mol2Graph`
object. Create one with `Mol2Graph()`, set options with its `set_...` methods,
or call `turn_on_most_useful_options()`:

```python
g = Mol2Graph()
g.turn_on_most_useful_options()
m.to_graph(g)
```

The options are `set_exclude_triple_bonds_from_graph_reduction`,
`set_revert_all_directional_bonds_to_non_directional`,
`set_preserve_cc_double_bonds_no_heteroatoms`,
`set_preserve_cc_double_bonds_saturated`, `set_append_molecular_formula`,
`set_aromatic_distinguishing_formula`, `set_remove_chiral_centres` and
`set_all_atoms_carbon`.

`set_all_atoms_carbon(True)` is off by default. When it is on, every atom is
translated to carbon after the reduction, and charges are removed from the
result, so the molecule is a pure carbon skeleton with single bonds. This is
the connectivity-only form used for ring pairing and similar comparisons:

```python
blind = Mol2Graph()
blind.set_all_atoms_carbon(True)

def carbon_skeleton(m):
  s = Molecule(m)                 # copy, so m is unchanged
  s.to_graph(blind)
  return s

print(carbon_skeleton(m).unique_smiles())   # CC(C1CCCCC1)C
```

The default `change_to_graph_form()` and `to_graph` without this option keep
the elements, so existing tools that use graph form are unaffected by the option.

On a sample of 2000 molecules, `carbon_skeleton` gave the same unique SMILES as
a hand-built all-carbon, single-bond skeleton for every molecule.

## Partial charges

Calculate partial charges with an explicit method:

```python
from lillymol import MolFromSmiles, PartialChargeMethod

mol = MolFromSmiles("CCO ethanol")
gasteiger = mol.partial_charges(PartialChargeMethod.GASTEIGER)
rdkit_style = mol.partial_charges(PartialChargeMethod.GASTEIGER_RDKIT)
abraham = mol.partial_charges(PartialChargeMethod.ABRAHAM)
print(gasteiger)  # One value per atom, in molecule atom order.
```

The available methods are `ABRAHAM`, `GASTEIGER`, `GASTEIGER_RDKIT`, `HUCKEL`, and
`GASTEIGER_HUCKEL`. NumPy is required. Each call returns a new, writable
one-dimensional `float32` array. Its memory is independent of the molecule:
other calculations and destruction of the molecule do not invalidate it.
Changing the molecule's atoms or atom order makes the old array's atom
correspondence obsolete. Calculations do not change the molecular structure.
An empty molecule or a calculation failure raises `ValueError`.

`GASTEIGER` retains LillyMol's historical SYBYL parameter choices, including
its distinct planar/amide nitrogen, four-connected nitrogen, and oxidized
sulfur parameters. `GASTEIGER_RDKIT` uses hybridization-based parameters and
RDKit-style initial charge sharing. Choose the method explicitly when comparing
results with another toolkit. The historical parameters are retained as a
separate model, rather than claimed to be chemically superior.

Both Gasteiger modes account for implicit hydrogens without adding atoms and
perform 12 damped iterations. The returned array contains charges only for atoms
present in the molecule. Charges carried by implicit hydrogens are omitted, so
the sum of the array need not equal the molecular formal charge. To obtain all
hydrogen charges, first make hydrogens explicit.

These calculations correct the former F/Br denominator swap, invalid SYBYL
parameter indexing, and sulfonate charge initialization. Historical Gasteiger
numbers therefore change, even when using the historical parameter mode.
RDKit-style compatibility is subject to differences in aromaticity,
hybridization and conjugation perception; it is not a guarantee of identical
numbers for every structure. See [Gasteiger partial charges](../Molecule_Lib/gasteiger_partial_charges.md)
for the choices and limitations.

The molecule no longer stores partial charges. This replaces the old
`compute_*_partial_charges()`, `gasteiger_partial_charges()`,
`partial_charge(atom)`, `partial_charge_type()`, and
`invalidate_partial_charges()` methods. In C++, the equivalent interface is
`std::unique_ptr<charge_t[]> Molecule::PartialCharges(lillymol::PartialChargeMethod)`;
failure returns `nullptr`, and the successful array contains `natoms()` values.

Partial charges read from MOL2 or MRK files are discarded. Each format
issues a warning once per process when nonzero partial charges are discarded.
The explicit MOL2 option to interpret the charge column as formal charges is
unchanged. C++ charge-capable writers accept an optional external charge array;
without one they retain their usual no-partial-charge output behaviour.

## Binary Storage

An experimental protobuf representation was implemented and benchmarked. It
used substantially more storage without improving LillyMol read performance.
In the same Python interpreter, SMILES plus ring/aromaticity perception was
faster than protobuf reconstruction plus the same work. RDKit benefited from
its own binary format, but that advantage did not transfer to LillyMol.

Binary storage is therefore not part of the default Molecule API. The working
implementation, optional Python module, tests and comparisons are retained in
[the binary storage experiment](/src/Molecule_Lib/experimental/binary_storage/README.md).

## Coordinate geometry

`mol.centroid()` returns a new `Coordinates` object containing the arithmetic
mean of the stored atom coordinates. Every explicit atom contributes equally,
across all disconnected fragments; this is not a mass-weighted centre. The
method does not change the molecule and raises `ValueError` for an empty one.

`Coordinates` provides `x()`, `y()`, and `z()` accessors. Unary negation returns
a new displacement object without changing the original. To centre a molecule
at the origin, translate by the **negative** centroid:

```python
from lillymol import MolFromSmiles

mol = MolFromSmiles("CC.O")
mol.set_coordinates([1, 2, 3, 3, 4, 5, 8, 9, 10])
centre = mol.centroid()
print(centre.x(), centre.y(), centre.z())  # 4.0 5.0 6.0
mol.translate_coordinates(-centre)
print(mol.centroid())                     # (0,0,0)
```

`mol.translate(-centre)` is equivalent. Translation adds the supplied
displacement to every atom, so passing the positive centroid shifts the
molecule further in that direction rather than centring it at the origin.


### Shortest non-bonded distance

`mol.shortest_nonbonded_distance()` examines every atom pair with `atom1 < atom2`,
excluding directly bonded atoms. Pairs two bonds apart and pairs in different
fragments are included. It uses the stored spatial coordinates, accepts both
2D and 3D, and does not compute a topological bond-distance matrix.

The result is a `NonbondedDistance` object with read-only attributes `distance`,
`atom1`, and `atom2`. Distance is in the same units as the atom coordinates.
Exactly tied minimum distances retain the first pair in atom-index order.
The molecule is not modified.

```python
closest = mol.shortest_nonbonded_distance()
if closest is not None and closest.distance < 0.8:
    print("Close atoms:", closest.atom1, closest.atom2, closest.distance)
```

If there are no non-bonded pairs, the result is `None`. This includes empty
molecules, single atoms, and molecules where every atom pair is bonded.
Non-finite coordinates raise `ValueError`. If eligible pairs exist but **all**
their distances are zero, `ValueError` is also raised, since this commonly
indicates unassigned coordinates. A zero minimum is valid when some other
non-bonded pair has a positive distance, and identifies coincident atoms.
No separate coordinate-dimensionality scan is performed.

## Chirality

LillyMol stores chiral centres on the `Molecule`, not on `Atom` objects.
An `Atom` only becomes a chiral centre because of its relationship to 
other atoms in a `Molecule`.
`chiral_centre_at_atom(atom)` returns the stored `Chiral_Centre` for an atom,
if one is present. A stored chiral centre records molecular annotation; it does
not by itself prove that the atom is actually stereogenic.

A LillyMol ChiralCentre object has a central atom, and other atoms called
`top_front`, `top_back`, `left_down` and `right_down`.
```
m = MolFromSmiles("F[C@H](N)O")
m.number_chiral_centres()
1
c = m.chiral_centre_at_atom(1)
<Chiral_Centre atom 1 tf 0 tb H ld 2 rd 3>
```
These attachments can be accessed with `c.top_front()`, `c.top_back()`,
`c.left_down()` and `c.right_down()`. `c.atoms()` returns the same four values as
`[top_front, top_back, left_down, right_down]`, and `Chiral_Centre` objects can
be iterated in that same order. Each value is an atom number for an explicit
atom. For non-atom attachments it returns one of the module constants
`CHIRAL_CONNECTION_IS_IMPLICIT_HYDROGEN` or
`CHIRAL_CONNECTION_IS_LONE_PAIR`. The helper predicates
`is_chiral_implicit_hydrogen(value)` and `is_chiral_lone_pair(value)` are also
available when code wants to avoid comparing sentinel values directly.

`chiral_centre_at_atom(atom)` and `chiral_centres()` return copies of the stored
`Chiral_Centre` objects. This avoids lifetime problems if the parent `Molecule`
is a temporary. In Python, `Chiral_Centre` is intended as an inspection object;
operations that change chirality are exposed on `Molecule`, such as
`invert_chirality_on_atom(atom)`, `remove_chiral_centre_at_atom(atom)`, and
`remove_all_chiral_centres()`.

```python
from lillymol import MolFromSmiles, CHIRAL_CONNECTION_IS_IMPLICIT_HYDROGEN

c = MolFromSmiles("F[C@H](Cl)Br").chiral_centre_at_atom(1)
print(c.top_back() == CHIRAL_CONNECTION_IS_IMPLICIT_HYDROGEN)
for position, atom in enumerate(c):
    print(position, atom)
```

`is_actually_chiral(mol, atom)` performs the more expensive check for whether an
atom is actually chiral.

`tetrahedral_chirality(mol, atom, check_is_chiral=False)` returns a `ChiralType`
value for a stored tetrahedral centre, or `None` if there is no chiral centre at
that atom. Values include `ChiralType.CHI_TETRAHEDRAL_CW`,
`ChiralType.CHI_TETRAHEDRAL_CCW`, `ChiralType.CHI_UNSPECIFIED`, and
`ChiralType.CHI_OTHER`.

The CW/CCW designator is LillyMol-defined. It is computed relative to ascending
explicit atom numbers, with an implicit Hydrogen ordered after all explicit
atoms. This makes the result deterministic and independent of input bond order;
it is not intended to reproduce RDKit's bond-order-dependent `ChiralTag`.

If `check_is_chiral=True`, `tetrahedral_chirality` first calls
`is_actually_chiral`, which may trigger a more expensive scan of the molecule.
This is useful for filtering stored chiral annotations that are not actually
stereogenic.

```python
from lillymol import MolFromSmiles, ChiralType, tetrahedral_chirality

mol = MolFromSmiles("C[C@H](N)F")
print(tetrahedral_chirality(mol, 1) == ChiralType.CHI_TETRAHEDRAL_CCW)

mol = MolFromSmiles("N[C@H]1CCC1")
print(tetrahedral_chirality(mol, 1) is not None)                     # stored
print(tetrahedral_chirality(mol, 1, check_is_chiral=True) is None)   # checked
```


## Atom Hybridization

`hybridization(atom)` returns a `Hybridization` enum value computed from the
current molecular graph. There is also a module-level `hybridization(mol, atom)`
function and `hybridization_name(value)` for converting enum values to strings
such as `SP2` and `SP3`.

This is a small RDKit-compatibility convenience for Python workflows, not a
substructure-search feature. The detailed behaviour and known limits are in
[Molecule_Lib/hybridisation.md](/docs/Molecule_Lib/hybridisation.md).

```python
from lillymol import MolFromSmiles, Hybridization, hybridization_name

mol = MolFromSmiles("CC(=O)N")
print(mol.hybridization(3) == Hybridization.SP2)
print(hybridization_name(mol.hybridization(3)))
```

## Through-Bond Paths

`bonds_between(a1, a2)` returns the topological distance between two atoms.
`atoms_on_shortest_path(a1, a2)` returns atoms on one shortest path between the
endpoints. If multiple shortest paths exist, the path chosen is arbitrary.

`all_atoms_between(a1, a2)` returns all intermediate atoms that lie on shortest
paths between the endpoints. The atoms are returned in breadth-first order from
`a1`. Both path methods omit the endpoint atoms and return `None` when there are
no intermediate atoms.

`renumber_atoms(new_number)` changes atom numbering in place. The list must be a
permutation of `range(mol.natoms())`; `new_number[i]` is the new atom number for
the atom currently numbered `i`. Invalid length, duplicate atom numbers, or atom
numbers outside `[0, natoms)` raise `ValueError`.

```python
mol = MolFromSmiles("CNO")
mol.renumber_atoms([2, 0, 1])
print([mol.atomic_number(i) for i in range(mol.natoms())])  # [7, 8, 6]
```

```python
from lillymol import MolFromSmiles

mol = MolFromSmiles("C1CCC1")

# 0 and 2 are opposite atoms in cyclobutane. There are two shortest paths.
print(list(mol.atoms_on_shortest_path(0, 2)))  # one of [1] or [3]
print(sorted(mol.all_atoms_between(0, 2)))     # [1, 3]

mol = MolFromSmiles("C1CCCCC1")

# Opposite atoms in cyclohexane. Breadth-first order from atom 0.
print(list(mol.all_atoms_between(0, 3)))       # [1, 5, 2, 4]
```

## Atom Methods
As mentioned previously, LillyMol Atoms are fairly simple, and have no idea
that they are part of a Molecule. The only attributes an atom has is

* Pointer to an Element
* Isotope
* Coordinates
* Implicit Hydrogen info
* Formal Charge
* Number of bonds
* List of Bonds involving the Atom.
* Atom Map number

and some more obscure things.

The Atom object supports
| Method | Description |
| ------ | ----------- |
| atomic_number() | Atomic number |
| user_data_key() | General-purpose unsigned pointer-width integer stored with the atom; initially zero |
| set_user_data_key(value) | Store an integer, not a Python object or owned pointer; zero clears it |
| atomic_weight() | Atomic weight |
| exact_mass() | exact_mass |
| ncon() | Number of connections/edges |
| nbonds() | Number of bonds, single=1, double=2, triple=3 |
| formal_charge() | Formal charge |
| other(atom_number, ndx) | The atom at the other end of connection 'ndx' from 'atom_number'. Raises `IndexError` if 'ndx' is not a connection of the atom |
| is_bonded_to(atom) | True if atom is bonded to 'atom' |
| valence_ok(atom) | True if valence ok |
| fully_saturated() | True if nbonds() == ncon() |
| connections() | iterable list of atoms attached |
| implicit_hydrogens | number of implicit hydrogens attached |
| is_organic() | True if the atom's element is organic |
| unsaturation() | Bond order sum minus the number of connections, so the number of multiple bonds |
| \__iter__ | List of Bonds attached |
| \__contains__ | True if atom is bonded to |
| \__len__ | Number of connections |

It is important to note that `ncon()` returns the number of explicit atoms in
connected to an atom. Implicit Hydrogen atoms are not counted.

In addition an Atom object inherits from an object that holds coordinates. Subsequent
versions will enable more of that functionality. For now the subtraction operator
returns the distance between two atoms, although long term this must be changed
so that subtraction of two atoms returns the vector between them.
```
m.build_from_smiles("C{{0,0,0}}C{{1,1,1}}"))
m[0] - m[1]
```
reports sqrt(3). For now... Use `m.distance_between_atoms(atom1, atom2)` to
reliably obtain the geometric distance between two atoms in a molecule.
The same result will be obtained by the atom based method `m[atom1].distance(m[atom2])`.
That latter invocation would be very inefficient, since two `Atom` objects
would need to be instantiated in Python, whereas the `Molecule` based
method avoids that conversion entirely.

A common construct might be (count the number of carbon=,#nitrogen bonds)
```
  result = 0
  for i, atom in enumerate(m):
    if atom.atomic_number() != 7:
      continue
    for bond in atom:
      if bond.is_single_bond():
        continue
      other = bond.other(i)
      if m.atomic_number(other) == 6:
        result += 1
```
But as is often the case, there is a more efficient way of doing this. The
above will visit each Bond twice - since each atom knows about all Bonds.
Traversing the bond list results in each Bond being examined only once.
```
  result = 0
  for bond in m.bonds():
    if bond.is_single_bond():
      continue
    a1 = bond.a1()
    a2 = bond.a2()
    if m.atomic_number(a1) == 6 and m.atomic_number(a2) == 7:
      result += 1
    elif m.atomic_number(a1) == 7 and m.atomic_number(a2) == 6:
      result += 1
```
Knowing when to solve a problem by traversing atoms and when to traverse
bonds can be hard.

## Bond Methods
Again, the Bond class really does not know much.

* The two atoms that define the bond.
* The bond type
* Ring membership
* Directional or not

And a couple of other things.

| Method | Description |
| ------ | ----------- |
| a1() | The first  atom |
| a2() | The second atom |
| btype() | The bond type |
| other(atom_number) | The atom that is not 'atom_number'. Raises `ValueError` if 'atom_number' is not one of the two atoms of the bond |
| involves(atom_number) | True if 'atom_number' is a1 or a2 |
| is_single_bond() | True if the bond is a single bond |
| is_double_bond() | True if the bond is a double bond |
| is_triple_bond() | True if the bond is a triple bond |
| is_aromatic() | True if the bond is aromatic |
| nrings() | The number of rings involving this bond |
| IsInRing() | True if bond is in a ring |
| is_directional() | True if bond is directional |
| GetBeginAtomIdx() | Same as a1() |
| GetEndAtomIdx() | Same as a2() |
| GetBondType() | Same as btype() |
| is_aromatic_bond() | Same as is_aromatic() |
| bond_number() | The bond number, or -1 until bond numbers are assigned with `Molecule.assign_bond_numbers_to_bonds()` |
| bond_number_assigned() | True if the bond has been numbered |
| \__contains__ | involves() |

## Set_of_Atoms Methods
Set_of_Atoms objects are used extensively in LillyMol. Despite the name,
they are actually just vectors of atom numbers, with no requirement for
uniqueness. That said, it would be a very unusual application where a
Set_of_Atoms contained duplicate atom numbers.

| Method | Description |
| ------ | ----------- |
| empty() | True of the set is empty |
| size() | Number of items |
| set_vector(list, value) | Set list[i] to `value` for each atom i in the set |
| scatter(list, value) | Alias for `set_vector(list, value)` |
| increment_vector(list, value) | Increment list[i] by `value` for each atom i in the set |
| \__len__ | Number of items |
| as_list() | The atom numbers as a Python list |
| extend(atoms) | Append atom numbers from a list |
| any_atoms_in_common(other) | True if the set and 'other' share an atom |
| atoms_in_common(other) | Number of atoms the set and 'other' share |
| first_atom_in_common(other) | The first shared atom, or -1 if none |
| contains_both(a1, a2) | True if both a1 and a2 are in the set |
| \__getitem__ | Access via [i] |
| \__iter__ | Access atoms via iterators |
| \__contains__ | Is atom included |

`set_vector`, `scatter`, and `increment_vector` mutate normal Python lists.
They are useful for turning an embedding into per-atom flags without constructing
an intermediate molecule-sized array in Python.

## Ring Methods
A Molecule may have rings. Ring's are just Set_of_Atoms's that have some
extra information.

* Aromaticity
* Fused Ring neighbours.

In addition, the atoms in the Ring are ordered, so if they are iterated, they will
trace out a bonded path through the ring.

| Method | Description |
| ------ | ----------- |
| size() | size |
| ring_number() | unique ring number |
| fragment_membership() | fragment number containing ring |
| fused_system_identifier() | fused system number containing this ring |
| is_fused() | True if ring is fused to another ring |
| fused_ring_neighbours() | Number of fused neighbours |
| is_fused_to(ring) | True if fused to another ring number |
| largest_number_of_bonds_shared_with_another_ring() | for flat ring systems, this will be 1 |
| strongly_fused_ring_neighbours() | Rings sharing more than 1 bond |
| contains_bond(a1, a2) | True if Ring contains these adjacent atoms |
| is_aromatic() | True if ring is aromatic |
| \__contains__ | Is atom included |
| \__len__ | Size |
| as_list() | The atom numbers in ring order, as a Python list |
| extend(atoms) | Append atom numbers from a list |
| any_atoms_in_common(other) | True if the ring and 'other' share an atom |
| atoms_in_common(other) | Number of atoms the ring and 'other' share |
| first_atom_in_common(other) | The first shared atom, or -1 if none |
| contains_both(a1, a2) | True if both a1 and a2 are in the ring |

To count the number of isolated (not fused) 5 membered aromatic rings
```
  result = 0
  m.compute_aromaticity_if_needed()

  for ring in m.rings():
    if len(ring) != 5:
      continue
    if ring.is_fused():
      continue
    if ring.is_aromatic():
      result += 1
```

Counting the number of pyrrole type nitrogens, in isolated rings.
```
  result = 0
  for ring in m.rings():
    if len(ring) != 5:
      continue
    if ring.is_fused():
      continue
    if not ring.is_aromatic():
      continue
    for atom in ring:
      if m.atomic_number(atom) == 7 and m.hcount(atom) == 1:
        result += 1
```
However it is unclear whether this would be more/or less efficient than the 
equivalent.

```
  result = 0
  for i, atom in enumerate(m):
    if atom.atomic_number() != 7:
      continue
    if not m.is_aromatic(i):
      continue
    if m.hcount(i) == 0:
      continue
    if not m.in_ring_of_size(i, 5):
      continue
    if m.fused_system_size(i) == 1:
      result += 1
```

### Smallest ring containing a bond

`rings()` returns the SSSR rings in increasing size, so the first ring that
contains both atoms of a bond is the smallest SSSR ring through that bond. Use
`Ring.contains_bond(a1, a2)`, which is true when the ring contains two adjacent
atoms. For a bond `a1`-`a2` that is in a ring:

```python
def smallest_ring_size_for_bond(m, a1, a2):
  for ring in m.rings():
    if ring.contains_bond(a1, a2):
      return len(ring)
  return None   # not in a ring
```

The size is that of the smallest SSSR ring. A bond that is in more than one
ring of the same smallest size may have several candidate rings, but the size
is the same. This was checked against a breadth-first search for the shortest
cycle through every ring bond in the random 2000 molecule set, with no mismatches.

The same size can be read from the path length. Copy the molecule, remove the
ring bond, and count the bonds on the shortest path that remains between its
two atoms. Adding one closes the ring:

```python
def ring_size_for_bond(m, a1, a2):
  opened = Molecule(m)                  # copy, so m is unchanged
  opened.remove_bond_between_atoms(a1, a2)
  return opened.bonds_between(a1, a2) + 1
```

For a benzene ring, opening any ring bond gives a path of 5 bonds, so the
ring size is 6. This is the usual way to find the size of the ring that a
bond-breaking reaction would form or open.

## Chemical Standardisation
Any work with molecules should ensure that molecules are represented in a consistent
manner. For example, are all the acids in charged or neutral forms? How are the nitro
groups represented? Etc...

Trying to formulate substructure queries that can accommodate these variations is
challenging, and inefficient. LillyMol has a module that enforces consistent
molecular representations.

```
from lillymol_std import *
standardise = Chemical_Standardisation()
standardise.activate_all()
for mol in reader:
  standardise.process(m)
  # m is now in a consistent form for subsequent processing.
```

You may, or may not like how the molecules are changed, but they are all changed to
be consistent.

Within the C++ there are options for turning on just specific transformations, and
for transforming certain forms from LillyMol standard forms back to other forms;
transforming `N(=O)=O` to `[N+](=O)-[O-]` for example.

## Substructure Searching
LillyMol supports a rich set of substructure query capabilities. All involve a
`Substructure_Query` object that can be instantiate from

* smarts
* Molecule
* textproto file
* MDL query file

The current python implementation focuses on smarts and textproto forms.

Enable substructure searching via
```
from lillymol_query import *
```
Instantiate a new query for a para substituted methoxy group via the
one-line helper
```
query = QueryFromSmarts('[CH3]-[OD2]-c:c:c:[cD3]')
if query is None:
  logging.error('Invalid smarts')
```

This will generally be the most convenient way to build a query from SMARTS.
It returns a `SubstructureQuery` object on success and `None` if the SMARTS
cannot be parsed.

The equivalent two-step form is also available, which can be useful if you want
to allocate the object first and configure it explicitly
```
query = SubstructureQuery()
if not query.build_from_smarts('[CH3]-[OD2]-c:c:c:[cD3]'):
  logging.error('Invalid smarts')
```

To read a query from a textproto query specification
```
query = SubstructureQuery()
if not query.read_proto('/path/to/file.textproto'):
  logging.error('Cannot read query file %s...')
```

To perform a substructure search, not recording anything about the
atoms matched
```
m = MolFromSmiles('C(=N)(C1=C(O)C(=C(O)C=C1O)OC)CC1=CC=C(O)C=C1 CHEMBL503634')
query.substructure_search(m)
```
The number of matches will be returned. In this case it will frequently be 2 since
the query will match two times in a benzene like ring.

For a simple boolean test, use Python's `in` operator with the query on the
left and the molecule on the right
```
if query in m:
  print('matched')
```
This is equivalent to asking whether `query.substructure_search(m)` finds at
least one match, but it does not return the match count or matched atoms.

To iterate over matched atom indices, use `substructure_search_embeddings()`.
It returns a list of embeddings (each a list of atom indices), or an empty list
when nothing matches. The same method is available on `Reaction`:

```python
for embedding in query.substructure_search_embeddings(m):
  for atom in embedding:
    print(atom)
```

`substructure_search(m)` continues to return a match count. The older
`substructure_search_matches(m)` method below retains its existing return type
and returns `None` when nothing matches.

To get the matched atoms directly as a list of `Set_of_Atoms` objects, use:
```python
matches = query.substructure_search_matches(m)
```

For example if you wanted to place an isotope on each set of matched atoms that might look like
```
for match in query.substructure_search_matches(m):
  m.remove_isotopes()
  m.set_isotopes(match, 1)
  print(m)
```
Omit the `remove_isotopes` call to overwrite the new isotopes onto whatever isotopes might have already been there.

On the other hand if you need to know which matched atom is which, that might look like
```
for match in query.substructure_search_matches(m):
  m.remove_isotopes()
  for ndx, atom in enumerate(match):
    m.set_isotope(atom, ndx + 1)
  print(m)
```
Note that the isotope placed is incremented by 1 since isotope 0 does not mean anything.

For one-off SMARTS searches there are convenience functions whose names are
close to the common RDKit spelling. These build a temporary query, apply any
keyword options, search the molecule, and discard the query.

```python
m = MolFromSmiles("CCOC ethoxyethane")

if HasSubstructMatch(m, "[OD2]-C"):
  print("ether oxygen")

print(CountSubstructMatches(m, "C", max_matches_to_find=2))

for embedding in GetSubstructMatches(m, "[OD2]-C",
                                     unique_embeddings_only=True):
  print(embedding)
```

`GetSubstructMatches` returns a Python list of embeddings, where each embedding
is a list of atom numbers. The atom numbers within each embedding follow the atom
order in the query.

The keyword options accepted by these transient SMARTS helpers are
`max_matches_to_find`, `unique_embeddings_only`, `one_embedding_per_start_atom`,
and `perceive_symmetry_equivalent_matches`. Reusable `SubstructureQuery` objects
do not accept per-call overrides; their match policy remains a property of the
query and is controlled by the setter methods below.

The Substructure_Query class has a wide variety of options that control the matching. Those
are described in the `trxn` usage document. Here they are just listed

* set_only_keep_matches_in_largest_fragment
* set_embeddings_do_not_overlap
* set_find_one_embedding_per_atom
* set_find_unique_embeddings_only
* set_max_matches_to_find
* set_perceive_symmetry_equivalent_matches
* set_min_atoms_to_match
* set_max_atoms_to_match
* max_query_atoms_matched_in_search

### Building a query with isotope-defined attachment points

`build_from_molecule` normally retains isotope constraints. To use isotopes
as allowed attachment points instead:

```python
fragment = MolFromSmiles("C[1CH2]O")
query = SubstructureQuery()
query.build_from_molecule(fragment, substituents_only_at_isotopic_atoms=True)
parent = MolFromSmiles("CC(O)N")
results = SubstructureResults()
if query.substructure_search(parent, results):
  for embedding in results:
    parent.set_isotopes(embedding, 1)
```

Unlabelled fragment atoms retain their connection counts; labelled atoms allow
additional connections without requiring an isotope on the target atom. Extra
substituents at labelled positions are allowed, rather than required. The
keyword defaults to `False`.

### Examining atoms around a substructure match

A substructure search can populate an explicit `SubstructureResults` object. It
contains one or more embeddings, each represented by a `Set_of_Atoms` containing
the molecule atom numbers matched by the query. These embeddings can be passed
directly to `atoms_by_radius`:

```python
m = MolFromSmiles("CCOC")
query = QueryFromSmarts("[OD2]")
sresults = SubstructureResults()

if query.substructure_search(m, sresults):
  for matched_atoms in sresults:
    shells = m.atoms_by_radius(matched_atoms, 2)
    print("matched", list(shells[0]))
    print("one bond away", list(shells[1]))
    print("two bonds away", list(shells[2]))
```

`atoms_by_radius` performs one graph traversal and returns a list indexed by exact
minimum bond distance. Element zero is the starting set, element one contains
atoms one bond away, and so on. Each atom occurs in only one shell, even when it
is reachable from several matched atoms. Empty outer shells are retained. This
operation can therefore be embedded in a larger loop over molecules and query
embeddings without recomputing the inner shells for each radius.

## GFP fingerprint files and similarity search

`GFPList` provides read/search access to LillyMol GFP fingerprints. It can read
precomputed `.gfp`/TDT fingerprint files, and it can also generate the standard
LillyMol GFP fingerprint directly from Python `Molecule` objects. For a shorter
orientation, see the [GFP quickstart](fingerprints.md#gfp-quickstart).

### Reading an existing GFP file

```python
from lillymol import GFPList

gfp = GFPList.from_file("collection.gfp")

print(len(gfp))
print(gfp.tags())
print(gfp.smiles(0), gfp.id(0))

print(gfp.distance(0, 1))
```

The fingerprint schema is discovered from the tags in the first TDT in the file.
All subsequent fingerprints are interpreted with that same schema. Tag order in
the TDT is not significant, but all fingerprints in a `GFPList` must contain the
same components. Common tags include `MPR<` for molecular properties, `FP...<`
for fixed binary fingerprints, `NC...<` for sparse non-colliding fingerprints,
and `FC...<` for fixed counted fingerprints.

### Generating standard GFP fingerprints

The standard LillyMol GFP fingerprint can be generated directly from molecules.
This currently creates the long-standing standard GFP components:

- `FPIW<` path fingerprint
- `FPMK<` MACCS keys
- `FPMK2<` level-2 MACCS keys
- `MPR<` molecular properties

Use a `GFPContext` when you want standalone query fingerprints:

```python
from lillymol import Molecule
from lillymol import GFPContext

ctx = GFPContext.standard()

mol = Molecule()
mol.build_from_smiles("CCO ethanol")
fp = ctx.fingerprint(mol)

print(ctx.distance(fp, fp))
```

The same standard context can also be built explicitly from immutable generator
specifications. This is the extension point for adding more fingerprint
generators while keeping the context schema explicit.

```python
from lillymol import GFP, GFPContext

ctx = GFPContext.from_specs([
    GFP.iw(),
    GFP.maccs(level2=True),
    GFP.mpr(),
])
```

The component tags are generated by C++ from the full specification. Duplicate
tags are rejected, because a `GFPContext` cannot contain two indistinguishable
fingerprint components. The order of the specs is not significant; components
are canonicalized before the context hash is computed.

`GFP.maccs(level2=False)` generates only `FPMK<`; the default generates both
`FPMK<` and `FPMK2<`.

`GFP.alogp(replicates=9)` adds a sparse counted alogp component. The tag
contains the replicate count, for example `NCALOGP9<`, so contexts built with
different replicate counts are not compatible. The replicated bits all carry the
same bucketized alogp value as their count, matching the command-line alogp
fingerprint convention.

`GFP.xlogp(replicates=9)` adds the analogous sparse counted xlogp component
with tags such as `NCXLOGP9<`. It uses the xlogp command-line fingerprint
bucketization convention.

`GFP.tpsa(replicates=9)` adds a sparse counted topological polar surface area
component with tags such as `NCTPSA9<`. It preserves the command-line `psafp`
convention: TPSA is divided by 10, rounded to an integer bucket, and stored as
the count on each replicated bit, with a minimum count of 1.

`GFP.formula()` adds a fixed-size counted molecular formula fingerprint with
tag `FCFML<`. It uses the formula fingerprint log scaling defaults
recommended by the command-line tool, preserving the nonlinear count
scaling that emphasizes low element-count differences and compresses
differences among more abundant elements. The change going from one Oxygen
atom to two Oxygen atoms is much more important than going from 15 to 16
Carbon atoms.

The fingerprint has 18 counted positions: carbon, nitrogen, oxygen and sulphur
(each counted separately when aromatic), fluorine, phosphorus, chlorine, bromine,
iodine, other elements, the number of atoms bearing a hydrogen (separately for
heteroatoms, aromatic carbons and other carbons), and the number of ring atoms.
It is therefore a little richer than an element count, which matters when
searching with Tversky similarity (see below).

`GFP.formula(hydrogens=False)` leaves out the three counts of atoms bearing hydrogens,
which are then zero, and uses the tag `FCFMLNH<`. A query written as a fragment has
hydrogens on atoms that are substituted in a molecule that contains it, so with those
counts a molecule that contains the query can have fewer counts than the query and
will not be found by a Tversky search that requires at least the counts of the
query. The two forms have different tags, so they cannot be compared.

Files of formula fingerprints can be written by `formula_fingerprint` or
`gfp_make.sh -FORMULA`, whose default is the same fixed counted form (tag `FCFML<`)
with the same log scaling; see [formula_fingerprint](/docs/Molecule_Tools/formula_fingerprint.md).
They can be read with `GFPList.from_file()` and searched with fingerprints generated
here. The sparse form (`NCFML<`, from `-FORMULA,sparse`) has a different tag and
cannot be compared with these fingerprints.

`GFP.cats(max_path_length=10, include_hydrophobic_pairs=True)` adds the sparse
counted CATS pharmacophore-pair fingerprint. The tag is `NCCATS10<` when
hydrophobic-hydrophobic pairs are included and `NCCATSP10<` when they are
suppressed. The `P` suffix preserves the long-standing command-line convention
where the `jwcats -p` option suppresses hydrophobic-hydrophobic pairs. CATS
initialization requires `LILLYMOL_HOME` so the default charge and
donor/acceptor assigners can be loaded.

`GFP.atom_pair(min_separation=1, max_separation=10, atom_type="UST:Y",
include_out_of_range=False)` adds the newer sparse counted atom-pair
fingerprint. The default atom type matches the command-line tool. Setting
`min_separation=0` includes the single-atom atom-type bits. When
`include_out_of_range=True`, atom pairs beyond `max_separation` are collected in
the truncated out-of-range bucket, matching the command-line `-t` behavior.

`GFP.ec(radius=3, atom_type="UST:Z")` adds a sparse counted extended
connectivity fingerprint. The default atom type is atomic number (`UST:Z`). The
radius and atom-type specification are encoded in the tag, for example
`NCEC3USTZ<` or `NCEC3USTAY<`. Colons in atom-type specifications are omitted
from tags; other non-alphanumeric characters are rejected. Multiple EC
fingerprints with different atom types can be combined in one context.

Sparse/count-based generators also accept `fixed_width=N` to fold to binary
bits. For example, `GFP.ec(radius=3, fixed_width=2048)` generates tag
`FPEC3USTZFW2048<`. The default zero preserves the native form. Positive counts
set `feature_number % N`; counts are discarded and collisions merge. Widths are
part of context identity. See [binary folding](fingerprints.md) for supported
factories, storage padding, and the consequences of discarding counts.

`GFP.substructure(smarts, radius=0, atom_type="UST:ARY", no_match="empty")`
adds a fixed-width binary path fingerprint over the atoms matched by one SMARTS
query, optionally expanded by `radius` bonds around all matched atoms. The tag
starts with `FPSUB` and includes the radius, atom type, and a stable hash of the
query specification. When `no_match="empty"`, molecules that do not match the
query receive an empty fingerprint component. When `no_match="error"`,
fingerprint generation fails for non-matching molecules.

```python
ctx = GFPContext.from_specs([
    GFP.substructure("n1cncc1", radius=4),
])
```

`GFP.ring_substitution()` adds the ring-substitution fingerprint with tag
`NCRS<`. It uses the defaults used by `gfp_make.pl`: full substituent atom
typing and single-feature bits.

`GFP.spinach(label_join_points=False)` adds a fixed-width binary path
fingerprint over the molecular spinach, the atoms outside the scaffold. The tag
is `FPSPIN<`. When `label_join_points=True`, atoms at the scaffold/spinach join
are isotope-labelled before atom typing and the tag is `FPSPINI<`.

`GFP.scaffold(label_join_points=False)` adds the corresponding fixed-width
binary path fingerprint over the scaffold atoms. The tag is `FPSCAF<`, or
`FPSCAFI<` when join points are labelled. Both scaffold and spinach
fingerprints use the same `IdentifySpinachLabel` perception and the
`IWMFingerprint` atom include mask, so they can be combined in one context
without changing the input molecule.

For example:

```python
from lillymol import GFP, GFPContext

ctx = GFPContext.from_specs([
    GFP.spinach(label_join_points=True),
    GFP.scaffold(label_join_points=True),
])
```

Use `GFPList.standard()` when you want to build a searchable collection from
Python molecules:

```python
from lillymol import Molecule
from lillymol import GFPContext, GFPList

gfp = GFPList.standard()

for smiles in ["CC ethane", "CCC propane", "CCCC butane"]:
  mol = Molecule()
  mol.build_from_smiles(smiles)
  gfp.add(mol)

query = Molecule()
query.build_from_smiles("CCC query")
query_fp = GFPContext.standard().fingerprint(query)

hits = gfp.nearest_neighbours(query_fp, 3)
for hit in hits:
  print(hit.index, hit.distance, gfp.id(hit.index))
```

If the molecules are already available as a Python list, build the list in one
call. By default this does not store smiles/id metadata because the caller
already owns the molecules and can keep whatever metadata structure is most
convenient. Set `store_metadata=True` if the `GFPList` should retain smiles and
ids for later `smiles(index)` and `id(index)` calls.

```python
from lillymol import GFPContext, GFPList, MolFromSmiles

molecules = MolFromSmiles([
    "CC ethane",
    "CCC propane",
    "CCCC butane",
])

gfp = GFPList.standard_from_molecules(molecules, store_metadata=True)

# Later additions can also be batched. This defaults to not storing smiles/id
# metadata unless store_metadata=True is supplied.
gfp.add_molecules(more_molecules, store_metadata=True)
```

When an explicit context is useful, construct the list from that context and add
molecules in one batch:

```python
ctx = GFPContext.standard()
gfp = GFPList(ctx)
gfp.add_molecules(molecules, store_metadata=True)
```

If the input is a list of SMILES strings from another toolkit and no identifiers
are needed, use `add_smiles()`:

```python
gfp = GFPList.standard()
gfp.add_smiles(["CC", "CCC", "CCCC"])
```

`add_smiles()` never stores smiles/id metadata. Use `MolFromSmiles()` plus
`add_molecules(..., store_metadata=True)` when ids should be retained.

A `GFPList` either stores metadata for every entry or for none. Mixing the two
modes is rejected. Lists read from `.gfp` files and lists built with
`GFPList.add(mol)` store metadata. Batch construction defaults to no metadata.

Batch construction and `add_molecules()` pass pointers to the existing Python
`Molecule` objects into C++ rather than copying the molecules into a temporary
`std::vector<Molecule>`. This matters for large collections. Fingerprint
generation follows the standard GFP preprocessing used by the existing C++ GFP
server path, and may update normal LillyMol cached/perceived state on the input
molecule. It should not make destructive structural changes. If molecules have
already been standardised and preprocessed, this step can be skipped:

```python
ctx = GFPContext.standard(preprocess=False)
gfp = GFPList.standard(preprocess=False)
```

### Context compatibility

A `GFPFingerprint` is only meaningful with the `GFPContext` that generated it,
or with another context that has the same fingerprint schema. The Python binding
checks this compatibility before list/query distance calculations. Combining a
fingerprint generated by one context with a list using a different schema raises
`ValueError`.

This means a query fingerprint used against a `GFPList.standard()` collection
should be generated with `GFPContext.standard()` using the same settings. A
fingerprint generated with the standard context is not compatible with a list
read from a file that contains a different set of fingerprint tags.

### Nearest neighbours

Nearest-neighbour searches return `GFPNearestNeighbour` objects. The `index` is
the row number in the `GFPList`; use `smiles(index)` and `id(index)` to retrieve
the original molecule metadata.

```python
hits = gfp.nearest_neighbours(0, 10)
for hit in hits:
  print(hit.index, hit.distance, gfp.id(hit.index))

close = gfp.nearest_neighbours_within_distance(0, 0.25)
for hit in close:
  print(hit.index, hit.distance, gfp.smiles(hit.index), gfp.id(hit.index))
```

`nearest_neighbours(query, k)` returns up to `k` neighbours sorted by increasing
distance. `nearest_neighbours_within_distance(query, max_distance)` returns all
neighbours within the threshold, also sorted by increasing distance. When
`query` is a row number, the query fingerprint itself is not included in either
result. When `query` is a standalone `GFPFingerprint`, all list entries are
eligible neighbours.

#### Row numbers only, counts, and searching some of the rows

`nearest_neighbours_within_distance` makes a Python object for every result, which costs far
more than the search itself when many molecules are within the distance. If only the row numbers
are wanted, `indices_within_distance(query, max_distance, tversky=None, only_search=None,
return_distances=False)` returns them as an `int32` numpy array (so numpy is needed), and
`count_within_distance(...)` just counts them:

```python
rows = gfp.indices_within_distance(query_fp, 0.25)       # a numpy array of row numbers
rows, distances = gfp.indices_within_distance(query_fp, 0.25, return_distances=True)
count = gfp.count_within_distance(query_fp, 0.25)
```

The rows are in row order, not sorted by distance, so use `nearest_neighbours_within_distance` if
the order matters. As with the other searches, when the query is a row of the list that row is
not a result. For the 2.7 million molecules of ChEMBL, `Tversky(query=2, candidate=0)` at
distance 0 on the formula fingerprint (`GFP.formula(hydrogens=False)`):

| Query | Results | `nearest_neighbours_within_distance` | `indices_within_distance` | `count_within_distance` |
| --- | --- | --- | --- | --- |
| phenol | 2,299,198 | 649 ms | 73 ms | 64 ms |
| chlorobenzene | 472,173 | 170 ms | 71 ms | 64 ms |
| steroid core | 148,375 | 97 ms | 66 ms | 64 ms |

The scan itself takes 64 ms, so the saving grows with the number of results. The 2.3 million results
also need about 9 MB as an array, against about 300 MB as objects.

All four searches (`nearest_neighbours`, `nearest_neighbours_within_distance`,
`indices_within_distance` and `count_within_distance`) accept `only_search=`, a list, tuple or
numpy array of row numbers, in which case only those rows are examined and the others are not
touched. The results of `indices_within_distance` are then in the order of `only_search`. A row
listed twice is examined twice, a row number outside the list raises `IndexError`, and anything
that is not an integer raises `TypeError`, including a boolean mask, for which use
`numpy.flatnonzero(mask)`. This makes it possible to filter with one fingerprint and then examine
just the molecules that passed with another, whose list has the same molecules in the same order:

```python
rows = formula_list.indices_within_distance(formula_query, 1.0e-6, tversky=tversky)
best = path_list.nearest_neighbours(path_query, 10, tversky=tversky, only_search=rows)
```

That only pays when the second fingerprint is costly to compare, since the filter has its own cost.
With stored fingerprints for 500,000 ChEMBL molecules, a formula filter followed by a search of
the survivors, against searching everything (`Tversky(2, 0)`, ten nearest wanted):

| Second fingerprint | phenol (80% pass) | chlorobenzene (17%) | trifluoromethyl (6.5%) | steroid core (6.5%) |
| --- | --- | --- | --- | --- |
| EC, `GFP.ec()`, 193 ns per molecule | 1.0 times faster | 2.7 | 3.5 | 4.1 |
| path, `GFP.iw()`, 48 ns per molecule | 0.7 | 1.2 | 1.6 | 1.6 |

A stored path fingerprint is so cheap to scan that the filter gains little and can lose. The ten
nearest can differ from searching everything, because a small query sets few bits of a path
fingerprint, so many large molecules that lack the query's atoms tie with it at distance 0 (for a
CF3 query, 16,000 of the 45,000 molecules at distance 0 have no fluorine) and which of them come
first depends on the row order. The filter removes those.

### Tversky searching

Tanimoto distance treats the two fingerprints equally. Tversky similarity does
not, which makes it possible to ask questions such as "which molecules have at
least everything my query has?". For a query and a candidate, the similarity is

```
common / (query_weight * only_in_query + candidate_weight * only_in_candidate + common)
```

where `only_in_query` is what the query has that the candidate lacks, and
`only_in_candidate` is what the candidate has that the query lacks. Pass a
`Tversky` object to any of the distance and nearest-neighbour methods with the
`tversky=` argument:

```python
from lillymol import GFP, GFPContext, GFPList, MolFromSmiles, Tversky, slurp

ctx = GFPContext.from_specs([GFP.formula()])
gfp = GFPList(ctx)
gfp.add_molecules(slurp("haystack.smi"), store_metadata=True)

query_fp = ctx.fingerprint(MolFromSmiles("CC(=O)Nc1ccc(O)cc1 query"))

# Everything in the query is wanted, anything extra in the candidate is free.
contains_query = Tversky(query=2.0, candidate=0.0)
for hit in gfp.nearest_neighbours(query_fp, 10, tversky=contains_query):
  print(hit.distance, gfp.id(hit.index))
```

`Tversky(query=1.0, candidate=1.0, scale=True)` takes the two weights. They must
be non-negative and not both zero, otherwise `ValueError` is raised. A weight of
zero means that kind of difference is not penalised at all.

| Settings | Distance 0 for candidates that... |
| --- | --- |
| `query=1, candidate=1` | are identical to the query (this is Tanimoto) |
| `query=2, candidate=0` | contain everything the query has |
| `query=0, candidate=2` | have nothing that the query lacks |

By default the two weights are rescaled so that they sum to 2, so only their
ratio matters: `Tversky(query=1, candidate=0)` is the same as
`Tversky(query=2, candidate=0)`. Set `scale=False` to use the values as given.
The `query` and `candidate` properties report the values in effect.

The `tversky=` argument is accepted by `GFPList.distance` (both forms),
`GFPList.nearest_neighbours`, `GFPList.nearest_neighbours_within_distance` and
`GFPContext.distance`. Without it, behaviour is unchanged. Some things to know:

- The query is always the first argument: `fp` or row `i` in `distance`, the
  `query` in a neighbour search, and `lhs` in `GFPContext.distance`. A Tversky
  distance is not symmetric, so `gfp.distance(i, j, tversky=Tversky(2, 0))` equals
  `gfp.distance(j, i, tversky=Tversky(0, 2))`, not `gfp.distance(j, i, tversky=Tversky(2, 0))`.
- It applies to every component of the context, including binary, sparse counted
  and fixed counted components, and the per-component results are combined with
  the usual component weights. Molecular properties components are not affected
  by Tversky.
- For counted fingerprints, such as the formula fingerprint, the counts are
  used, so "contains" means at least as large a count in every position.
- It does not change the context identity, so it never affects compatibility.
- This is the same convention as the `-V a=.. b=..` option of the command line
  tools: `a` is `query` and `b` is `candidate`. See the Tversky section of
  [gfp.md](/docs/GFP/gfp.md). The command line options `optimistic`, `nc01` and
  `nset0s` are not available from Python.

#### Approximate substructure searching and pre-filtering

`Tversky(query=2, candidate=0)` on the formula fingerprint can be used to find
molecules that might contain a query as a substructure, very quickly, so that a more
precise method such as substructure searching need only be applied to the
candidates. Use `GFP.formula(hydrogens=False)` for this. The formula fingerprint is not
selective: it knows only about counts of atoms, so many molecules that do not contain
the query will also be found. Its advantage is speed.

With the hydrogen counts omitted, a molecule that contains the query as a SMARTS
substructure always has at least the counts of the query, so no molecules that contain
it are lost (apart from the effect of a tolerance on the distance, if one is used).
As a guide, for ten fragment queries (benzene, phenol, acetanilide, pyridine,
a carboxylic acid, naphthalene, a sulfonamide, chlorobenzene, indole and piperazine)
and 2000 ChEMBL molecules, at distance zero:

| `GFP.formula(...)` | molecules found that contain the query | molecules passing the filter |
| --- | --- | --- |
| `hydrogens=False` | 100% | 59% on average, from 15% (chlorobenzene) to 91% (benzene) |
| `hydrogens=True` | 71% (from 34% for piperazine) | 39% on average |

The filter removes most molecules only when the query has rarer elements. The path
fingerprint (`GFP.iw()`) is much more selective for the same purpose, at the cost of a
slower comparison, so the two can be used one after the other. Measure the recall on
your own data and queries before relying on any filter.

The saving cannot be more than one over the fraction of molecules that pass, because those
still have to be searched, however slow the precise method is. For the 2.7 million molecules of
ChEMBL a phenol query passes 84%, so at best the filter makes the whole job 1.2 times faster
(measured 1.18), whereas chlorobenzene and a sulfonamide pass 17% (5.7 times faster). Scanning
all 2.7 million fingerprints takes about 65 to 75 ms, 27 ns per molecule, about half the cost of
scanning stored path fingerprints. Use `indices_within_distance` to get the row numbers of the
molecules that pass, which takes about the same (73 ms for the 2.3 million that pass for phenol),
rather than `nearest_neighbours_within_distance`, which makes an object for each (650 ms). See the
[example README](/src/nanobind/examples/gfp/README.md) for the measurements.

##### The second stage need not be a substructure search

The molecules that pass can instead be examined with a better Tversky search, by making a richer
fingerprint (`GFP.iw()`, the path fingerprint, or `GFP.ec()`, the extended connectivity
fingerprint) from the smiles of each of them and comparing it with the same
`Tversky(query=2, candidate=0)`:

```python
rows = gfp.indices_within_distance(query_fp, 1.0e-6, tversky=Tversky(query=2.0, candidate=0.0))
path = GFPContext.from_specs([GFP.iw()])
path_query = path.fingerprint(MolFromSmiles(query + " query"))
found = [int(row) for row in rows
         if path.distance(path_query, path.fingerprint(MolFromSmiles(gfp.smiles(int(row)))),
                          Tversky(query=2.0, candidate=0.0)) < 1.0e-6]
```

For the 2.7 million molecules of ChEMBL, with the cost of each second stage estimated from a
random sample of 20,000 molecules (single thread, each molecule parsed from its smiles):

| Second stage | Cost per molecule | Query | On all | Filter, then second stage | Times faster |
| --- | --- | --- | --- | --- | --- |
| substructure search | 5 + 14 to 23 microseconds | phenol | 78 s | 66 s | 1.2 |
| | | chlorobenzene | 54 s | 9 s | 5.7 |
| path fingerprint | 5 + 116 microseconds | phenol | 5.5 min | 4.6 min | 1.2 |
| | | chlorobenzene | 5.6 min | 58 s | 5.8 |
| EC fingerprint | 5 + 46 microseconds | phenol | 2.3 min | 118 s | 1.2 |
| | | chlorobenzene | 2.4 min | 25 s | 5.8 |

* The speedup is the same whichever second stage is used, since it is set by the fraction of
  molecules that pass the filter (84% for phenol, 17% for chlorobenzene). A more expensive
  second stage saves more *time*, but not a larger *factor*. The time saved is what counts when
  the second stage is costly: 4.6 minutes for chlorobenzene with the path fingerprint.
* At distance 0 a fingerprint second stage finds only the molecules that have every feature of
  the query fragment. The extended connectivity environments reach beyond the fragment, to atoms
  that are substituted in a molecule that contains it, so for a fragment query no molecule has all
  of them (0 of 20,000 here) and a tolerance is needed. The path fingerprint is much less
  affected, and is the better choice.
* Two fingerprints can disagree, so a molecule that the second stage finds might be rejected by
  the filter. This is not an error as it is for a substructure search. None were rejected in
  these runs.
* The example script [formula_prefilter_timing.py](/src/nanobind/examples/gfp/formula_prefilter_timing.py)
  measures all of this on a collection of your own, with `--second-stage substructure`
  (the default), `path` or `ec`.

Two complete, tested examples are in [src/nanobind/examples/gfp](/src/nanobind/examples/gfp/README.md).
[formula_tversky.py](/src/nanobind/examples/gfp/formula_tversky.py) shows how the
distances change with the Tversky weights, and checks the fingerprint as a filter against
real substructure searching. [formula_prefilter_timing.py](/src/nanobind/examples/gfp/formula_prefilter_timing.py)
times the filter followed by substructure searching on a large collection.

### Component selection and weights

Fingerprint components can be selected and weighted by tag name.

```python
gfp.use_only(["FPIW<", "FPMK<"])
gfp.set_weight("FPMK<", 0.25)
gfp.use_all()
```

Weights affect subsequent distance and nearest-neighbour calculations. Changing
weights does not change the context compatibility hash, since the underlying
fingerprint schema is unchanged.

### Error handling

The Python API is designed to fail loudly in notebooks:

- unreadable GFP files raise `RuntimeError`
- trying to generate a fingerprint from a context that cannot generate
  fingerprints raises `RuntimeError`
- invalid row indices raise `IndexError`
- incompatible fingerprint contexts raise `ValueError`
- negative distance thresholds raise `ValueError`
- unknown component tags in `use_only` or `set_weight` raise `RuntimeError`

Repeated calls to `distance(i, j)` perform repeated distance computations. For
large all-against-all or repeated-nearest-neighbour workflows, prefer the
nearest-neighbour methods.

### Precomputed truncated distance matrices

`lillymol_tools.TruncatedDistanceMatrix` loads a TFDataRecord file of serialized
near-neighbour protos, normally produced by
`gfp_nearneighbours_single_file_tbb -S`, and provides repeated lookup of stored
pair-wise distances. Distances not present in the file are treated as omitted
long-range pairs: `distance(i, j)`
returns `None`, while `distance_or_default(i, j)` returns the matrix default
distance.

```python
from lillymol_tools import (
    TruncatedDistanceMatrix, TruncatedDistanceMatrixStorage,
    TruncatedDistanceMatrixProto,
)

dm = TruncatedDistanceMatrix(
    "file.nn.tfdata",
    storage=TruncatedDistanceMatrixStorage.ROW_SPARSE,
)

indexed_dm = TruncatedDistanceMatrix(
    "file.indexed.nn.tfdata",
    storage=TruncatedDistanceMatrixStorage.ROW_SPARSE,
    proto_type=TruncatedDistanceMatrixProto.NEARNEIGHBOURS_INDICES,
)

print(dm.index("CHEMBL123"))
print(dm.name(17))
print(dm.distance(10, 17))
print(dm.distance_or_default(10, 17))
```

Use `distances_or_default(i_values, j_values)` for batch lookup from Python.
See [Truncated Distance Matrix](/docs/GFP/truncated_distance_matrix.md) for the
file-generation requirements, storage modes, default-distance behaviour, and C++
API.

## Reactions

`Reaction` supports in-place transformations, individual products at selected
scaffold sites, and enumeration with sidechain reagent libraries. Import it
directly from `lillymol`:

```python
from lillymol import MolFromSmiles, Reaction

reaction = Reaction()
assert reaction.construct_from_smirks("[Cl:1]>>[F:1]")
molecule = MolFromSmiles("ClCCCCl")
assert reaction.in_place_transformations(molecule)
print(molecule.smiles())
```

The [reaction guide](reactions.md) explains construction, matching, reagent
loading, product generation, and enumeration, with
[standalone tested examples](../../src/nanobind/examples/reactions/).

### Making products by reagent identifier

`MakeTheseMolecules` loads reactions and external reagent files once, caches
their matches, then assembles individually requested products:

```python
from lillymol import MakeTheseMolecules

maker = MakeTheseMolecules(reactions=["amide.textproto"], standardize=True)
counts = maker.read_reagents(["acids.smi", "amines.smi"])
product = maker.make(["acetic_acid", "ethylamine"])
```

This example assumes a reaction with an acid scaffold and an amine sidechain.
See [MakeTheseMolecules](../Molecule_Tools/make_these_molecules.md#python-interface)
for options, return values, errors, embedded reagents, and a working example.
Products are owned by Python and remain valid after the generator is deleted.

## Formal Charge Assignment
LillyMol contains a set of formal charge rules primarily developed by Robert F Bruns
at Lilly during the 1990's. These rules have proven robust over the years, with strong
concordance with other rule sets, with seemingly better results in many cases. From
the command line the script assign_formal_charges.sh assigns formal charges to a file
of molecules.

In order to access this functionality from python, a ChargeAssigner object must
be instantiated.
```
chg = ChargeAssigner()
for mol in mols:
  chg.process(mol)
```
If needed, the return code from `chg.process` is the number of formal charges assigned
to the molecule.

## Donor Acceptor Assignment.
LillyMol contains a set of donor acceptor rules primarily developed by Robert F Bruns
at Lilly during the 1990's. Acknowledge that definitions of donors and acceptors is
very complex with instances of various weak forms being found in various circumstances.
The rules apply mostly to strong donors and acceptors. One possibly novel concept is
the idea of a dual mode atom - something that can function either as a donor or an
acceptor. An OH atom is the most common example.

Results are returned by placing isotopic labels on the atoms. By convention isotope
1 is applied for acceptors, isotope 3 for donors, and isotope 2 to atoms which
can function as either.

A typical use might be
```
donor_acceptor = DonorAcceptor()
for mol in mols:
  donor_acceptor.process(mol)
```
The `process` method returns the number of assignments made. Note that if an atom
is both acceptor and donor, it will count twice in the return code value.

## Ring precedent with BerkeleyDB

`RingDatabase` in the optional BerkeleyDB-dependent `lillymol_bdb` module can
identify molecules containing unprecedented or minimally precedented ring
systems. Build the ring database with `smi2rings_bdb`, then open it once for
repeated molecule lookups:

```python
from lillymol_bdb import RingDatabase

minimum_count = 4
with RingDatabase("rings.bdb", bare_ring_fallback=True) as ring_database:
    for mol in mols:
        count = ring_database.rarest_ring_count(mol)
        if count is not None and count < minimum_count:
            continue
        # Retain this molecule.
```

`rarest_ring_count(mol)` returns:

- `0` if any eligible ring system has no database precedent.
- A positive integer giving the count of the least common eligible ring system.
- `None` if there are no eligible ring systems, either because the molecule is
  acyclic or because extraction limits exclude all its rings.

This example retains molecules returning `None`; callers can instead discard
those molecules explicitly. Lookups preserve the input molecule. Database and
processing failures raise `RuntimeError` rather than returning a missing-ring
count. The context manager closes database handles automatically.

The constructor also accepts a sequence of database path strings. Across multiple
databases, the count for each matched ring key is the maximum, not the sum.
Preprocessing and extraction settings are keyword-only, for example
`standardize=True`, `remove_isotopes=True`, and `max_ring_size=8`. Settings should
match those used to build the database. `bare_ring_fallback=True` broadens
precedent to include a ring whose particular attachment pattern is unseen; it is
disabled by default.

See [smi2rings Python documentation](../Molecule_Tools/smi2rings.md#python-filtering-by-ring-precedent)
for the complete constructor options and matching semantics.

## Speed Comparisons
One speed comparison is described in [tsubstructure](/docs/Workflows/substructure_comparison.md).
That shows excellent speed from LillyMol python, but in that case there was not much
actually being done in python.

A more meaningful test was something to detect 4-pyridol groups and transform them to
4-pyridone types. Running across all of Chembl, this took about 6.5 minutes. Having
found an algorithm that worked, that was translated to C++ and runs in 1 minute 15
seconds. 

So, in cases where most of the calculation is being done with python, speed
may be significantly diminished.

## Miscellaneous functions

### count_atoms_in_smiles
Many times the only need to instantiate a molecule is to get an atom count.
This function is text only, and makes, what is usually a very good, count of the
number of heavy atoms in a smiles.

### set_auto_create_new_elements
Allow creation of arbitrary elements
```
[Th][Eq][U]IC[K][Br]O[W]NFO[Xj][U][MP]SO[Ve][R][Th][E][La][Zy][D]O[G]
```
to be a valid smiles. Substructure search this with
```
[#{Th}][#{Eq}]...
``` 

### set_atomic_symbols_can_have_arbitrary_length
Allow molecules such as
```
[Ala][Gly][Arg][Ser]
```
again substructure searching is with `[#{Ala}D1]~[#{Gly}D2]...`.

### interpret_D_as_deuterium, interpret_T_as_deuterium
Elements `D` and `T` are interpreted as Hydrogen isotopes.


## Substituent replacement context SMARTS

The optional BerkeleyDB-dependent `lillymol_bdb.SubstituentIdentificationLookup`
can return donor-derived matching context alongside generated replacements.
Call `open_context_smarts_database("context.bdb")` after opening the substituent
database, then read each result's `context_smarts` property. The database is
opened read-only and is closed with the lookup object. An empty string means no
context database was selected or no entry exists for the matched bit.

See [substituent identification](../Molecule_Tools/substituent_identification.md#showing-the-donor-matching-context)
for database-building and generation examples. Context annotations are independent
of the lost/added fragment fields.


## MinorChanges molecule generation

`lillymol.MinorChanges` generates small molecular variants using the shared C++
`minor_changes` library. The Python default enables carbon-to-nitrogen and
carbon-to-oxygen substitutions, methylene insertion and removal, with a soft
limit of 1,000 products per parent.

```python
from lillymol import MinorChanges, MolFromSmiles

generator = MinorChanges()
products = generator.generate(MolFromSmiles("CCC propane"))
```

Use `config_file="changes.textproto"` for an explicit configuration and optionally
`max_variants=N` to override its soft limit. `remember_products=True` selects
persistent duplicate suppression at construction; the default clears the single
cache before each call. `molecule_cache_size()` and `clear_molecule_cache()` inspect
and clear it without reloading configuration. Products are independently owned,
retain the parent name, and remain valid after the generator is deleted. Input
preprocessing is the caller's responsibility.

See [the MinorChanges Python interface](../Molecule_Tools/minor_changes.md#python-interface)
for configuration validation, cache semantics, ownership and errors.

### Bond conjugation

`Molecule.bond_conjugation()` returns a list of 0/1 flags in `bonds()` order.
Use `zip(mol.bonds(), mol.bond_conjugation())` to associate flags with bonds.
See [Chemprop porting notes](ChempropPorting.md#bond-conjugation) for semantics
and compatibility limits.

### Stored atom chirality

`Molecule.atom_chiral_tags()` returns one integer per atom: 0 unspecified,
1 clockwise, 2 counterclockwise. The orientation is relative to native atom
connection order, with implicit H or lone pair last; it is not CIP R/S.
Recompute after edits. See [Chemprop chirality notes](ChempropPorting.md#stored-atom-chirality)
for ordering conventions and known RDKit differences.
