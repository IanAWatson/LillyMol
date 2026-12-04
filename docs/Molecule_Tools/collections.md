# Building a collection

`contrib/bin/Makefile.collection` turns one raw SMILES file into the set of
files that the LillyMol collection tools use: standardised structures, similarity
fingerprints, ring databases, synthetic precedent, fragments and substituents.
This page describes the pipeline. Each tool has its own documentation, which is
linked below.

## Setup

Activate the LillyMol tools environment. This sets `LILLYMOL_HOME` and puts the
executables and `contrib/bin` on `PATH`, which the Makefile needs:
```
source /path/to/LillyMol/activate_lillymol
```
Deactivate with `deactivate_lillymol`.

Then make a directory named after the collection, `<stem>`, and put the starting
structures in it as `<stem>_raw.smi`. Each line holds a SMILES, whitespace, then an
identifier:
```
CC(=O)Nc1ccc(O)cc1 CHEMBL112
c1ccccc1 CHEMBL113
```

If the source is an SDF file, convert it to SMILES first. `fileconv` reads SDF and
writes SMILES, for example `fileconv -i sdf -S <stem>_raw.smi input.sdf`. See
[fileconv](fileconv.md) for the input options. Input from unknown sources often
needs the options described in [io](../Molecule_Lib/io.md).

## Running the pipeline

From the directory that holds `<stem>_raw.smi`:
```
make -f $LILLYMOL_HOME/contrib/bin/Makefile.collection STEM=<stem> <target>
```
`STEM` is required. Add `-n` to see the commands without running them. Targets
are described below. `make ... all` builds every product. `make ... bb` builds the products most often
needed for lookups: the standardised and organic files, the identifier database, the
unique SMILES databases, the fingerprints, the synthetic precedent and ring databases,
and `<stem>.vs`. It leaves out the split files, ring replacement, dicer and
substituent products.

`/dev/shm` holds temporary Berkeley DB files for several targets, so it needs
enough space for the finished databases. Berkeley DB files built on NFS are slow,
so run the build on local disk where possible.

## Products

### Standardised structures: `<stem>g.smi`
`fileconv -g all` applies the full chemical standardisation, see
[chemical standardisation](../Molecule_Lib/chemical_standardisation.md). This is
the only step that reads the raw file, so it also handles input errors:

- `-i smi -i mfc=9 -i mdlquiet -E autocreate` read SMILES, limit plausible formal
  charges, suppress messages about unrecognised records, and create elements that
  are not in the default set.
- `-i ICTE` skips connection table errors. Each skipped record is reported to
  stderr, and the unchanged records are written to `<stem>_fileconv_rejected.smi`
  (`-B log=`). A record that cannot be read has no molecule to write, so the rejects
  file holds the original text of each skipped record.

### Organic subset: `<stem>gO_70.smi` and `<stem>gO.smi`
`<stem>gO_70.smi` is the organic subset with at most 70 heavy atoms. It is made with
`fileconv` using:

- `-c 5 -C 70`: between 5 and 70 atoms.
- `-O B -O okOBO`: the organic elements, plus boron only in O-B-O form (boronic
  acids). Other boron is not organic.
- `-V`: skip molecules with abnormal valences.
- `-s xctb -s rmbad`: remove cis/trans information and chiral centres that are not
  really chiral.
- `-f lod`: keep the fragment with the most organic atoms, with a preference for
  desirable features.
- `-f rmxt=14`: discard mixtures, meaning molecules with two fragments of more than
  14 atoms each.
- `-I 0`: discard molecules with isotopic atoms.

A `tsubstructure -s '[#6]'` step then keeps molecules that contain carbon.

`<stem>gO.smi` is the 50 heavy atom subset, made from `<stem>gO_70.smi` with
`fileconv -c 5 -C 50`. Most tools use the 50 atom set. The 70 atom set is used for
`<stem>.vs`.

`<stem>gO.sorted.smi` is `<stem>gO.smi` sorted by atom count with `msort`, see
[msort](msort.md).

### Lookup from identifier to SMILES: `<stem>_selimsteg.bdb`
`iwbdb_load` builds a Berkeley DB database that maps the identifier, column 2, to the
SMILES, column 1. The `_selimsteg_raw.bdb` version is built from the raw file. These
are used to look up a structure from its identifier. The name is a bacronym for
"get SMILES".

### Unique SMILES abstractions: `<stem>.exact.bdb`, `.lf.bdb`, `.nc.bdb`, `.graph.bdb`
`buildsmidb_bdb` stores the unique SMILES of every molecule, with one abstraction
per database. An unknown molecule is abstracted the same way and looked up. See
[in_database](in_database.md) for the lookup side.

- `exact`: the unique SMILES, as it is.
- `lf`: largest fragment (`-l`).
- `nc`: largest fragment with chirality removed (`-l -c`). This answers "is this
  molecule in the collection if chirality is ignored?".
- `graph`: graph representation that treats tautomers and some bond orders as
  equivalent (`-H allg`).

`buildsmidb_bdb` is run through `contrib/bin/buildsmidb_bdb.sh`, which is a symlink
to `run_native.sh`. It is the only shell wrapper the Makefile needs.

### Similarity fingerprints: `<stem>.gfp.gz`, `split_gfp_<stem>/`, `split_smi_<stem>/`
`gfp_make.sh -STD` writes GFP fingerprints for `<stem>gO.smi`, compressed to
`<stem>.gfp.gz`. The fingerprints are used for chemical similarity calculations, see
[GFP tools](../GFP/gfp.md) and [gfp_make](../GFP/gfp_make.md). `iwsplit` writes the
fingerprint and SMILES files in chunks of 100,000 molecules into `split_gfp_<stem>/` and
`split_smi_<stem>/`, for parallel processing.

### Ring databases: `<stem>.rings.bdb`
`smi2rings_bdb` builds the ring database from `<stem>gO.smi`, storing bare rings,
rings with attachment points marked, and rings with the atom types of attachments.
It is the database used for ring rarity checks. See [smi2rings](smi2rings.md),
which includes the options and the lookup side.

### Ring replacement: `ring_replacement_<stem>/`
`ring_extraction` writes the ring-replacement files for `<stem>gO.smi`, twice: once
with all rings and once with the `noarom` variant. These feed the ring replacement
tool, see [ring_replacement](ring_replacement.md).

### Synthetic precedent: `<stem>.spc.bdb`
`iwecfp_database_load` stores circular fingerprints of `<stem>gO.smi`, with fragment
radius 3 and `-P sfx` atom types, in a database. An unknown molecule is fingerprinted
and its bits are looked up. Bits that are absent or rare in the collection point to
molecules that may be hard to make. This is "SyntheticPrecedent". See
[synthetic_precedent](synthetic_precedent.md).

### Descriptors for virtual screening: `<stem>.vs`
`iwdescr.sh` computes descriptors for `<stem>gO_70.smi`. Each line has the identifier,
SMILES, molecular weight, atom count, polar surface area, hydrogen bond donors and
acceptors, rotatable bonds, sp3 fraction and XLogP. See [iwdescr](iwdescr.md).

### Dicer fragments: `<stem>.fragstat`, `<stem>.dicer.bdb`, `<stem>.dicer_fragments/`
`dicer` cuts `<stem>gO.smi` into fragments and writes the fragment statistics.
`dicer2bdb` loads them into `<stem>.dicer.bdb`, and `dicer_to_topological_types`
writes the fragments as textprotos in `<stem>.dicer_fragments/`. See [dicer](dicer.md).

### Substituents: `<stem>.substituent.5.bdb`, `<stem>.substituents.textproto`
`substituent_identification` writes the substituents on ring atoms to
`<stem>.substituent.5.bdb`. `get_substituents` writes the substituents of aromatic
carbon atoms to `<stem>.substituents.textproto`. See
[substituent_identification](substituent_identification.md) and
[get_substituents](get_substituents.md).

## Targets

| Target | Products |
|---|---|
| `<stem>g.smi` | standardised structures, rejects log |
| `<stem>gO_70.smi`, `<stem>gO.smi`, `<stem>gO.sorted.smi` | organic subsets |
| `<stem>_selimsteg.bdb`, `<stem>_selimsteg_raw.bdb` | identifier to SMILES |
| `<stem>.exact.bdb`, `.lf.bdb`, `.nc.bdb`, `.graph.bdb` | unique SMILES abstractions |
| `<stem>.gfp.gz`, `split_gfp_<stem>`, `split_smi_<stem>` | similarity fingerprints |
| `<stem>.rings.bdb` | ring database |
| `ring_replacement_<stem>` | ring replacement files |
| `<stem>.spc.bdb` | synthetic precedent database |
| `<stem>.vs` | virtual screening descriptors |
| `<stem>.fragstat`, `<stem>.dicer.bdb`, `<stem>.dicer_fragments/DICER_1_3.textproto` | dicer fragments |
| `<stem>.substituent.5.bdb`, `<stem>.substituents.textproto` | substituents |
| `all` | everything above |
| `bb` | the lookup set: everything above except split files, ring replacement, dicer and substituents |

The rings and synthetic precedent databases can be used directly with the
lookup tools. `contrib/bin/smi2rings_lookup.py` can find the rings database under a
collections directory, see [smi2rings](smi2rings.md#lookup).

## Collections directory

The lookup wrapper expects each collection to be a subdirectory of one collections
directory, with the rings database inside it:
```
<collections>/<stem>/<stem>.rings.bdb
```
Set `LILLYMOL_COLLECTIONS_DIR=<collections>` or pass `--collections-dir=<collections>`.
Each collection then gets a flag, `-<stem>`.

## Keeping options in step

The options in `Makefile.collection` for the rings database, and the lookup options in
`contrib/bin/smi2rings_lookup.py`, must agree. If you change one, change the other.
