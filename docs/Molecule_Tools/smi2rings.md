# Ring Rarity
`smi2rings_bdb` is a tool for identifying new, rare, or well
precedented rings and ring systems.

Using tools like AI generative models to make molecules can lead to
unrealistic molecules. One of the most effective ways of identifying
unrealistic molecules is to determine whether they contain unprecedented,
or minimally precedented rings, or ring systems.

Note that this tool was developed several decades ago, for the inverse
problem: when purchasing molecules from external sources, molecules that
provided unique rings and ring systems were considered desirable. Today,
computer tools that generate unique rings are undesirable.

Note too that most existing collections will have considerable numbers of what can
best be called data entry problems, and these will likely include
ridiculous looking rings. See below about prevalence.

This tool works on ring systems only, so in this document, all references
to 'ring' should also include 'ring system'.

## HOWTO
In order to assess precedent for a new molecule, database(s) of already
precedented rings must
first be built. Prefer to use collections of molecules where there is
high confidence that the molecules have been made. Profiling collections
of virtual molecules raises the possibility of introducing rings
that someone thought could be made, but in fact it was impossible.
A corporate collection would be a good candidate, as would Chembl molecules
where there is associated assay data. Etc...

There is of course no 'right' answer to what collections to consider. Perhaps
in a generative study, if people have speculated that a ring is possible,
maybe that is good enough - since this test will identify rings that
nobody has ever contemplated. But why has that ring not appeared in 
collections of actual molecules?
This is complex and you will need to make decisions.

### Granularity
What is a ring? This tool provides three descriptions of a ring - or
ring system.

1. The ring with zero information about substitution.
2. The ring with attachment points marked
3. The ring with attachment points marked by what kind of atom is attached.

There is no 'right' answer to which is most useful, it will depend
on the situation. All have proven to be useful at various times. You will
need to decide what resolution makes sense for your situation.

Of course if a new molecule contains a ring, where examples of that ring
with exactly the same kinds of substituents have been observed, there is high
probability this molecule could be made. If the ring has been observed,
but never with this substitution pattern, is that OK or not? Again,
there are no 'right' answers.

### Build
When building a rings database, extract all representations, which one
to use can be decided at lookup time.
```
smi2rings_bdb -d STORE -d /dev/shm/collection.rings.bdb -g all -v -n \
    -Y hash -j ring -j iso -j env -j env=UST:achry -j double -j spiro \
    -z 8 -N add collection.smi
```
Each `-j` form is stored under its own key, so a single database answers every
lookup form. The `-j env` and `-j env=UST:achry` pair is needed to store the
environment form; see below. The options used for the shared collections are the STORE rule in
`contrib/bin/Makefile.collection`. `contrib/bin/smi2rings_lookup.py` uses matching
lookup options.

### -d STORE -d /dev/shm/collection.rings.bdb
Specify the database to be built. Note that large Berkeley databases can
suffer performance problems if built on nfs mounted file systems.

### -g all -v -n
Chemical standardisation, verbose, and suppress normal standard output -
which is a list of the rings produced.

### -j options

-j double: Append exocyclic doubly bonded atoms to the ring. This will be very
important for aromaticity. This should be used all the time, perhaps it should
not be an option.

-j spiro: Ring systems span spiro fusions - by default in LillyMol ring systems
do not span spiro fusions. In this situation you probably do want this.

-j iso: Generate the version with an isotope (1) at the attachment point(s). During
lookup this means that a molecule will only match if all the ring atoms are the
same, but the substitution pattern must also match.

-j ring: store/retrieve the unsubstitued ring. No information about substitution.
During lookups, a ring will match regardless of the substitution pattern.

-j env=UST:achry: Generate a version where the atom type of the attached
atom is placed as an isotopic label in the ring. This will likely lead to
ridiculous looking isotopic labels, `N1C[12015CH2][4525CH2]CC1` for example.

The atom type to use, 'achry' in this case, can be any atom typing supported
in LillyMol. There is no 'right' or 'best' atom type to use. This one includes
the aromaticity, number of connections, number of hydrogens, ring and compressed
atomic number.

`-j env=UST:achry` only chooses the atom typing used for the environment labels.
On its own it also turns on environment labels, so `-j env=UST:achry` alone is the
same as `-j env -j env=UST:achry`. When another labelling qualifier such as
`-j ring` or `-j iso` is given, add `-j env` as well if the environment form is
wanted. Without it, the atom typing has no effect.

-z 8: do not store any ring with more than 8 atoms. Note that this means that
during lookup if a ring contains more than 8 atoms, it will not be found.

-N add: In the case of [n+] atoms, add the connected atom. You probably want this.

-Y hash
By default, smi2rings_bdb writes each ring to the database as it is found.
If that ring is found again, the number of examples already encountered
must be fetched from the database, the count incremented and the proto is
written back to the database. That can be quite inefficient. The `-Y hash`
combination holds all ring information in memory and only writes the
database once all molecules have been read.

For example processing a collection of about 2.7M molecules 6:31
minutes with the default invocation but only 5:09 using the hash.

-Y scaffold
The ring systems of a molecule are just a well defined subset of atoms.
The scaffold is another such well defined set, so instead of storing
ring systems, the scaffold can be stored and used for lookups.
Note that if you build a database with `-Y scaffold` and then want
to do scaffold lookups, you must also specify that during lookups
```
smi2rings_bdb -d /path/to/db.bdb -Y scaffold -d LOOKUP ... unknown.smi
```
It is an interesting thought experiment to consider what would happen if we
stored the scaffold complement, the molecular 'spinach' in the database
instead. Given an active molecule we could then find other molecules
that presented the same functional groups, but with different
cores. Kind of like ring replacement, but for scaffolds.

Other options to consider:

-c remove chirality.

This might depend on what you believe to be the reliability of chirality
information available, and whether or not a generative model is making
chiral molecules. I should probably implement the ability to store
both chiral and non-chiral forms...

#### Building databases

Since the identity of the first molecule exemplifying a given ring is 
stored in the database, it is usually desirable to sort the collection
by heavy atom count and use the sorted file. Use `msort`.

For each collection, build a rings database. Note that the data in the
database is a textproto representation, the unique smiles of the ring being the key.
Depending on the -j options used during the build, this may be an un-annotated
ring (-j ring), a ring with isotope 1 at the attachment points (-j iso), or isotopes
indicating the atom types of what is attached (-j env with -j env=...).
```
C1=C2C3CCCCC3CCC2CCC1 n: 25 ex: "CHEMBL116328" 
C1[1CH2]CC[1CH2]1 n: 3 ex: "CHEMBL168248"
[3518cH]1ccccc1 n: 77264 ex: "CHEMBL501101"
```
with the seemingly strange isotope, 3518, being an atom type.

Use `iwbdb_list` to
examine the contents of a Berkeley DB database. The resulting output is
a tabular text file and can be processed with many utilities. And since
the first column is a smiles, structure aware tools can be used. Beware however
that there will be instances of aromatic forms that cannot be decoded.

When operating in
lookup mode, `smi2rings_bdb` can open multiple databases, just specify
multiple -d options. But only one database during building.

### Concatenation
As we see above, the count is the second token in the database value. So
if you wish to concatenate multiple databases it can be done with
```
iwbdb_cat -d result.bdb -v -R 2 split1.bdb split2.bdb ...
```
Or if you have multiple collections, use this to make an aggregate
database, to avoid having to open multiple databases. Note that
using the column ordering is not robust, better would be to
write a tool that parsed the proto.

During lookup, it can be handy to know how the processing is progressing, use
`-Y rpt=<nn>` to have smi2rings_bdb report every <nn> molecules processed.

## Building collections
`contrib/bin/Makefile.collection` builds the files for a collection from a raw
SMILES file. The rings database is one of the products. The whole pipeline is
described in [collections](collections.md); this section covers the rings database. Each collection is a
directory `<root>/<name>/` containing `<name>.rings.bdb`, and that layout is what
`contrib/bin/smi2rings_lookup.py` expects.

1. Create the collection directory and put the raw SMILES in `<name>_raw.smi`.
   Each line is a SMILES, whitespace, then an identifier:
   ```
   CC(=O)Nc1ccc(O)cc1 CHEMBL112
   c1ccccc1 CHEMBL113
   ```
2. Put the LillyMol executables on `PATH`, since the Makefile calls `fileconv`,
   `tsubstructure`, `msort` and `smi2rings_bdb`:
   ```
   export PATH=$LILLYMOL_HOME/bin/Linux:$PATH
   ```
3. From the collection directory, build the rings database. `STEM` is the collection
   name and must be given:
   ```
   cd <root>/<name>
   make -f $LILLYMOL_HOME/contrib/bin/Makefile.collection STEM=<name> <name>.rings.bdb
   ```
   Add `-n` to print the commands without running them. The Makefile standardises
   the input (`fileconv -g all`), keeps molecules with carbon and no more than 70 atoms,
   writes `<name>gO.smi`, then builds the rings database with `-j ring -j iso -j env`
   and `-z 10 -R 8`. A 3,000 molecule test collection took about a second. Large
   collections take correspondingly longer.

   The temporary database is written to `/dev/shm`, so that must have room for the
   finished file. Other targets in the Makefile (`make ... all`) build the other
   collection databases, which the lookup wrapper does not use.

4. Make the collections visible to the lookup wrapper, either by setting
   `RINGS_COLLECTIONS_DIR=<root>` or by passing `--collections-dir=<root>`. Each
   collection then has a flag, `-<name>`, for example `-takeda`.

Build options in the Makefile and the lookup options in `smi2rings_lookup.py`
must agree. If you change one, change the other.

## Lookup
Once the known collections have been profiled, new molecules can be looked up
```
smi2rings_bdb -d LOOKUP -n -a -g all -j iso -d collection1.bdb -d collection2.bdb... -v unknown.smi
```
Use the same non-labelling options as the build (`-c`, `-N add`, `-z`, `-R`,
`-j double`, `-j spiro`). Standardise unknown molecules with `-g all`, since
collections built from standardised input will not match unstandardised query
structures.

### Choosing the lookup form
Choose a form with `-j`, one per lookup:

- `-j ring`: the unsubstituted ring. It matches regardless of the substitution pattern.
- `-j iso`: the ring with attachment points marked. The substitution pattern must match.
- `-j env`: the ring with the environment of each attachment marked, using the atom
  typing given by `-j env=UST:achry`.

If more than one labelling qualifier is given, lookup tries the most specific form
first and returns the first hit, in the order: environment, existing isotopes,
attachment points, then bare ring. Choosing one form keeps the result easy to
interpret.

`contrib/bin/smi2rings_lookup.py` applies these options for you. `--match` selects
one of `ring`, `substitution` (`-j iso`, the default) or `environment`, `-a` is
added so that only the rarest ring system is reported (`--all-rings` reports all),
and the build and standardisation options are fixed to match the collections. It
accepts collection flags such as `-chembl` and `-takeda`, one for each rings database
under the collections directory.

### Output
Apologies in advance, the default output is kind of horrible. We have just added
a textproto output format which should make parsing easier.

Current default output might look like
```
O1CC(N=C1C1=NC(=CC=C1)C1=NC(C(C)C)CO1)C(C)C PBCHM500120 URS:3 CHEMBL3652777 3, 6
```
The first tokens are the smiles and ID of the input molecule.

Following is a URS:<n> token that us the number of instances of the rarest
ring in PBCHM500120, in this case in that rarest ring was found
in the Chembl rings database, id CHEMBL3652777.

If the ring is found, the name of the exemplar structure in the database will
be reported.

Following that will be a variable number of tokens, according to the number
of ring systems in the input molecule, and the 'URS' score for each one.

Note that in practice most databases are built with a limit on the ring size
stored. This can create confusion if a query molecule with a ring larger than what
is stored in the database is used. The output will show 'URS:0' which means
the molecule contains a ring not in the database. But that molecule may have
been in the file from which the database was built. It may be convenient to
add `-Y applarge` which appends to each molecule with URS:0 the size of the
largest ring in that molecule.

#### -Y proto
This enables output of Smi2Rings::Results protos.
```
smiles: "N1(C)N(C)CC1N" id: "PBCHM134269649" result { urs: 64 ex: "PBCHM323358" }
```
In this case there are 64 examples of this ring in the database, with
PBCHM323358 being an exemplar of that ring. If the '-a' option is not
given, there will be a result for each ring system. These will be
sorted by rarity.

#### -Y smiproto
This writes a regular smiles file with the Smi2Rings::Results proto appended
to the molecule name
```
N1NC(N)CC1C PBCHM134081637 result { urs: 28305 ex: "PBCHM4867587" }
```
In this case the ring in that molecule is exemplified by PBCHM4867587
and there are 28k instances in the database.

### Prevalence
You can use the tool as a filter with the '-f' option. This allows specifying
a minimum 'URS' value for output. Note again that most collections contain
likely data entry errors. In practice, we have found a value of 5 or 10 for '-f' to
be a reasonable compromise. Adjust to taste.

## C++ library

The command-line tool now uses shared ring extraction and preprocessing code,
with separate database-building and molecule-lookup objects. Stored keys and
`Smi2Rings::Ring` values retain their existing format. Python bindings are a
separate next step; these interfaces provide the reusable C++ implementation.

### Molecule lookup

`Molecule_Tools_Bdb/ring_system_lookup.h` provides `smi2rings_bdb::RingSystemLookup`:

```cpp
smi2rings_bdb::RingSystemLookup lookup;
// Attachment-labelled keys are enabled by default. Enable bare-ring fallback:
lookup.extractor().options().set_always_process_unsubstituted_ring(1);
if (!lookup.Open({"rings.bdb"})) {
  return false;
}
std::vector<smi2rings_bdb::RingSystemMatch> results;
if (!lookup.Lookup(molecule, results)) {
  return false;
}
```

Configure the object once and reuse it. Extraction settings must match those
used to build the database; the database does not infer those settings.
`Lookup` preserves the input by making one working molecule copy.
`LookupInPlace` avoids that whole-molecule copy and can modify the supplied
molecule. Both still construct ring subsets when generating keys.

Each result describes an eligible ring system, whether it was found, the
representation and key that matched, and its database count and exemplar.
Missing keys are ordinary results with `_found == false`. Acyclic molecules,
or molecules whose ring systems are all excluded by extraction limits, succeed
with an empty result vector. Errors return false and clear the result vector.
Sorting, URS filtering, formatting, and reporting remain CLI responsibilities.

### Preprocessing and extraction

`ring_preprocessing.h` provides `RingPreprocessor`. Standardisation is disabled
by default. To explicitly activate the existing all-standardisations profile:

```cpp
if (!lookup.preprocessor().SetStandardisation(IWString("all"))) {
  return false;
}
lookup.preprocessor().options().set_remove_isotopes(true);
```

Other standardisation directives can be supplied in the same way. Preprocessing
runs in this order: optional largest-fragment selection, element transformations,
standardisation, optional input-isotope removal, directional-bond stripping, and
optional chirality removal. Largest-fragment selection, isotope removal, and
chirality removal are disabled by default; directional-bond stripping is enabled
to preserve the CLI default. Input-isotope removal happens before extraction and
does not remove attachment labels subsequently generated for database keys.

`ring_extraction.h` provides `RingExtractor` and `RingExtractionOptions` for both
building and lookup. Atom typing and functional-group queries belong to the
extractor. Key generation retains the existing ordering: environmental context,
existing isotopes where requested for lookup, attachment labels, then bare rings.
Only enabled representations are attempted, and lookup stops at the first match.
The existing CLI flags configure these shared objects.

### Database access and building

`ring_database_lookup.h` also exposes the lower-level `RingDatabaseReader` for
looking up an already generated unique-SMILES key. It owns read-only database
handles and never creates databases. `LookupStatus` distinguishes `kFound`,
`kNotFound`, and `kError`; missing keys and errors clear the result. Database
access errors and malformed stored textprotos are errors rather than misses.
Across multiple databases, counts use the maximum rather than the sum; equal
maxima retain the last database's exemplar. Failed replacement opens leave the
previous collection available, and handles close on destruction.

`ring_database_builder.h` provides `RingDatabaseBuilder`. It can own a database
opened with `Open`, or borrow a CLI-owned handle. `Store(key, exemplar)` updates
a key; the caller must suppress duplicate keys within each input molecule.
Call `Finish` explicitly to flush cached records and synchronise the database.
Successful repeated `Finish` calls are harmless, and cached memory is released.

Direct builds increment existing counts. Cached builds preserve the historical
CLI behaviour: cached counts replace existing counts for the affected keys.
Use a fresh database for cached builds when replacement is not intended.
The first exemplar is retained within each build's accumulated records.

Each object owns its configuration and working resources. Do not use the same
object concurrently. The legacy coordinate-SMILES formatting setting is restored
after extraction, but it remains a process-wide setting.

### Build and tests

Public Bazel targets include `:ring_extraction`, `:ring_preprocessing`,
`:ring_system_lookup`, `:ring_database_lookup`, and `:ring_database_builder` under
`//Molecule_Tools_Bdb`. Database-dependent libraries also have `_shared` variants
for consumers using shared BerkeleyDB, including Python bindings.

The three unit-test targets are `:ring_database_lookup_test`,
`:ring_system_lookup_test`, and `:ring_database_builder_test`. The executable
regressions under `test/smi2rings_bdb` build temporary databases rather than
checking binary database files into the repository. They cover direct and cached
builds, multiple-database fallback, and eight extraction configurations with text
and proto output checked against the pre-refactor optimised executable.

## Python: filtering by ring precedent

The optional BerkeleyDB-dependent `lillymol_bdb` module provides `RingDatabase`.
Open the database once, then query the least common eligible ring system in each
molecule:

```python
from lillymol_bdb import RingDatabase

with RingDatabase("rings.bdb", bare_ring_fallback=True) as ring_database:
    for mol in molecules:
        count = ring_database.rarest_ring_count(mol)
        if count is not None and count < 4:
            continue
        # Retain this molecule, including acyclic molecules in this example.
```

`rarest_ring_count(mol)` returns zero if any eligible ring system is missing,
a positive integer for the minimum precedent count, or `None` if there are no
eligible ring systems. Both acyclic molecules and molecules whose rings are all
excluded by the extraction limits return `None`. Counts across multiple databases
use the maximum for each matched ring key, then the minimum across ring systems.
The input molecule is preserved. Processing and database errors raise
`RuntimeError`; invalid option values raise `ValueError`.

The first argument accepts a database path string or a sequence of path strings.
All other arguments are keyword-only and configure the object at construction:

| Keyword | Default | Meaning |
|---|---|---|
| `standardize` | `False` | `True` activates `all`; a directive string or sequence of strings selects explicit standardisations. |
| `remove_isotopes` | `False` | Remove input isotope labels before extraction. |
| `remove_chirality` | `False` | Remove chirality before extraction. |
| `largest_fragment` | `False` | Process only the largest fragment. |
| `attachment_labels` | `True`, or `False` when `atom_typing` is given | Query attachment-labelled ring keys. |
| `bare_ring_fallback` | `False` | Also query unsubstituted ring keys after more specific keys miss. |
| `max_ring_size` | Maximum integer | Exclude systems containing a ring larger than this limit; minimum 3. |
| `max_rings_per_system` | Maximum integer | Exclude systems with more component rings; minimum 1. |
| `atom_typing` | `""` | LillyMol atom-typing specification enabling environmental attachment labels. Environment labels are queried first, and attachment labels only if `attachment_labels=True`. |

A database path can be given in three forms:

- A plain path, for example `rings.bdb`.
- A path containing `${VAR}`, which is replaced by the value of the environment
  variable `VAR`. `$VAR` without braces is not expanded. If the variable is not set,
  the constructor raises `ValueError`.
- `COLLECTION:<name>`, which refers to the rings database of a collection built with
  `contrib/bin/Makefile.collection`, at `$LILLYMOL_COLLECTIONS_DIR/<name>/<name>.rings.bdb`.
  `LILLYMOL_COLLECTIONS_DIR` must be set. The name must start with a letter and
  contain only letters, digits and underscores. An unknown collection raises `ValueError`.

```python
with RingDatabase("COLLECTION:chembl", bare_ring_fallback=True) as ring_database:
    ...
```

Choose settings compatible with the database build. In particular, enabling
bare-ring fallback broadens the definition of precedent: a ring may have
precedent even when its particular attachment pattern does not.

`close()` releases database handles and is idempotent. The context manager closes
them automatically, including when its body raises an exception. Queries after
closing raise `RuntimeError`. There are no database-building Python methods.
