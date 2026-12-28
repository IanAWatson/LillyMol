# Retrosynthesis

Generate possible precursors for named target molecules by applying reversed
reaction templates as substructure searches. The driver runs single-step searches
at several context radii in parallel and combines their output. It does not construct multistep
routes or establish experimental synthetic feasibility.

**The driver needs prepared templates.** If these have not been provided, see
[Building the template library](#building-the-template-library) below. Detailed
ingestion rules and collection provenance are in the
[retrosynthesis data guide](../../data/retrosynthesis/README.md).

## Run the driver

Activate your checkout or installation to set `LILLYMOL_HOME` and put its tools
on `PATH`:

```bash
source "/path/to/LillyMol/activate_lillymol"
```

Given prepared templates, save named target molecules in `targets.smi`, for example:

```text
CC=O acetaldehyde
CCC=O propanal
```

run:

```bash
"$LILLYMOL_HOME/contrib/bin/retrosynthesis_driver.py" \
  -s my_collection -t /path/to/templates -S 2 -r 2,3,4 \
  -U unmatched.smi targets.smi > decompositions.txt 2> driver.err
```

Replace `my_collection` and `/path/to/templates` with the collection name and
its template directory. This command requires these existing files:

```text
/path/to/templates/selected_my_collection_s2_r2.rsmi
/path/to/templates/selected_my_collection_s2_r3.rsmi
/path/to/templates/selected_my_collection_s2_r4.rsmi
```

`-S 2` selects the filenames for support level 2. It does **not** apply a new
support cutoff while loading, and changing it requires the corresponding files
to have been generated. Every requested radius file must exist; missing files
are reported before any searches start. No prepared template files are bundled
with the raw reaction collections in `data/retrosynthesis`.

Targets must have names; they need not be unique. Supply a named SMILES file,
not stdin. Prepare targets under a standardisation policy compatible with the
templates; the driver does not automatically standardise them.

The driver uses standard-library Python 3 and calls the C++ executable. It does
not import the LillyMol Python bindings. By default it looks for
`$LILLYMOL_HOME/src/bazel-bin/Molecule_Tools/retrosynthesis`, then for
`retrosynthesis` on `PATH`. Use `--binary /path/to/retrosynthesis` to override it.

### Understanding the output

By default stdout contains SMILES-based text records, **not textprotos**:

| Record suffix | Meaning |
| --- | --- |
| `PARENT` | The input target, repeated before each written decomposition |
| `SMIRKS` | Generated precursor SMILES on the left of `>>`, target SMILES on the right; atom maps are removed and matched target atoms are labelled |
| `REACTION` | The mapped, reversed template used, in target-to-precursor direction |

Despite the `SMIRKS` suffix, those records contain molecule SMILES rather than a
reusable SMARTS reaction definition. Matched target atoms carry isotope 1 by
default; `--matched ISO` changes the label. Individual precursor-component and
`ALL` records are suppressed by the driver's `-X nsmfp` setting.

Radii are independent searches, not a largest-radius-first fallback. Output is
written in increasing radius order, and in target input order within each radius.
The same precursor can appear at several radii or through different templates;
these are not necessarily independent synthetic routes.

`-U unmatched.smi` collects targets that matched **no template at any radius**.
Matches are counted before no-op filtering. A target whose only decompositions
reproduce itself can therefore have neither precursor output nor an entry in the
unmatched file. See [No-op decompositions](#no-op-decompositions).

### Worked output

The [small template-building example](#building-the-template-library) below
creates the `example` collection. With its support-2 files in the current
directory, use the targets above and run:

```bash
"$LILLYMOL_HOME/contrib/bin/retrosynthesis_driver.py" \
  -s example -S 2 -r 1,2 -U unmatched.smi targets.smi \
  > decompositions.txt 2> driver.err
```

Current output is:

```text
CC=O acetaldehyde PARENT
OCC>>[1O]=[1CH][1CH3] acetaldehyde via ethanol_oxidation:duplicate_ethanol R 1 SMIRKS
[CH3:1][CH:2]=[O:3]>>[CH3:1][CH2:2][OH:3] acetaldehyde via ethanol_oxidation:duplicate_ethanol R 1 REACTION
CC=O acetaldehyde PARENT
OCC>>[1O]=[1CH][1CH3] acetaldehyde via ethanol_oxidation:duplicate_ethanol R 2 SMIRKS
[CH3:1][CH:2]=[O:3]>>[CH3:1][CH2:2][OH:3] acetaldehyde via ethanol_oxidation:duplicate_ethanol R 2 REACTION
```

Acetaldehyde gives ethanol at both radii, with the matching target atoms labelled.
Propanal appears in `unmatched.smi`. After building support-1 files, rerunning with
`-S 1` also recovers the propanol template. Merely changing `-S` without preparing
those files is insufficient.

## Driver controls

| Option | Meaning |
|--------|---------|
| `-s`, `--set` | collection name (required) |
| `-S`, `--min-support` | positive support level selecting prepared template files (default 2) |
| `-r`, `--radii` | comma-separated radii (default 2,3,4) |
| `-t`, `--template-dir` | directory with the template files (default `.`) |
| `-U`, `--unmatched` | write molecules that matched at no radius to this file |
| `-thr`, `--threads` (or `-j`, `--jobs`) | number of processes (default: one per radius). If more than the number of radii, it must be a multiple of it; the targets file is then split among the processes |
| `-tmpdir`, `--tmpdir` | directory for temporary files (default: the current directory) |
| `-c`, `--min-change` | skip templates with fewer than N changed atoms, excluding atoms that disappear; default: no extra threshold |
| `-E`, `--exact-connections` | require the template's exact connection count |
| `-m`, `--matched ISO` | label template-matched target atoms with isotope ISO in the SMIRKS records (default 1, always on) |
| `--retro-args` | pass further options to `retrosynthesis`, e.g. `--retro-args='-i do=5'`. With `-thr`, `do=` applies to each part of the file, not the whole file |
| `-b`, `--binary` | override the C++ executable; otherwise use the Bazel binary under `LILLYMOL_HOME`, or `retrosynthesis` on `PATH` |
| `-v`, `--verbose` | print a summary and `retrosynthesis` messages to stderr |

By default the driver passes `-X relaxncon`: each template atom requires at least
its template connection count in the target. `-E` restores exact connection
counts. Other atom and context constraints still apply.

Without `-thr`, there is one process per radius. With `-thr N`:

- If N is at most the number of radii, at most N radius searches run concurrently.
- If N is larger, it must be a multiple of the radius count. Targets are split at
  line boundaries into N/R parts for each of R radii.

For example, `-r 2,3,4 -thr 6` runs two target-file parts per radius. Output order
is preserved. Each process loads its own templates, so additional processes can
increase memory consumption and repeated loading work.

Temporary files go in the current directory unless `--tmpdir DIR` is specified;
that directory must exist and be writable. Files are removed on success. If a
task fails, remaining tasks are stopped and logs/temporary files are retained;
the error identifies their location.

Use `--retro-args='-X noop=keep'` for additional C++ options. Values beginning with
`-` need the equals form so the driver parser treats them as one argument. The
C++ options are applied separately to each task; `-i do=5`, for example, limits
each part rather than the complete input file.

## Choosing the context and changed-atom threshold

The changing atoms form the reaction core. Templates include atoms within a
chosen radius of that core, plus the shared context completion described below.
Small radii give broader matches but can omit chemically important surroundings;
large radii give more specific matches but may transfer to fewer targets.
There is no universally correct radius. The driver's `-r` option lets you compare
several without rebuilding the underlying reaction collection, provided the
radius-specific template files have been prepared.

A match means the local transformation may be applicable. It does not guarantee
that the recorded forward reaction will work on the target. The method was the
basis of [A Retrosynthetic Analysis Algorithm Implementation](https://link.springer.com/article/10.1186/s13321-018-0323-6#Sec14),
with subsequent updates and fixes to this implementation.

`-c N`/`--min-change N` filters out templates with fewer than N changing atoms,
not counting atoms that disappear. This can remove small, unhelpful changes in
large targets, such as a proposed transformation limited to a terminal group.
It is independent of `-S`, which selects files based on template support. The
recorded measurements below illustrate the effects; they are not universal
performance or chemical-coverage guarantees.

## Changed-atom threshold and no-op decompositions

The table summarises runs on the first 2000 molecules of a random sample of
forward reactions, matched against the Takeda template set at radii 2 to 5.
Each row is one driver run with `--min-change` set to the first column, using
`-thr 4` for the four radii. "Matched" is the number of molecules that matched a
template at one or more radii. A molecule whose only matches were no-ops (see
below) still counts as matched, so it can have no precursor written. The precursor
columns count molecules with at least one precursor written. The decomposition
columns show how many decompositions were written by default, and how many no-op
decompositions were removed. The matched, precursor and decomposition counts are
the same with and without the element prescreen. The `noop=keep` column is from an
earlier run and was not repeated. Elapsed and CPU times are for one run at a time
on an otherwise idle machine, with and without the element prescreen
(`-X prescreen=off`).

| Min changed atoms | Matched | Precursors written, default (`noop=drop`) | Precursors written, `noop=keep` | No-op decompositions | Decompositions written, default | Elapsed (s), with prescreen | Elapsed (s), without prescreen | CPU (s), with prescreen | CPU (s), without prescreen |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1632 | 1171 | 1632 | 5588 of 9467 | 3879 | 70.9 | 155.3 | 256 | 542 |
| 2 | 1101 | 1099 | 1101 | 71 of 3324 | 3253 | 64.0 | 138.4 | 219 | 490 |
| 3 | 236 | 234 | 236 | 7 of 948 | 941 | 29.2 | 62.2 | 91 | 222 |
| 4 | 64 | 62 | 64 | 4 of 89 | 85 | 12.8 | 29.6 | 43 | 97 |
| 5 | 22 | 20 | 22 | 4 of 41 | 37 | 8.9 | 19.1 | 32 | 64 |
| 6 | 17 | 17 | 17 | 0 of 22 | 22 | 7.0 | 11.9 | 24 | 42 |
| 7 | 7 | 7 | 7 | 0 of 11 | 11 | 5.9 | 8.3 | 19 | 28 |
| 8 | 6 | 6 | 6 | 0 of 9 | 9 | 5.6 | 7.4 | 18 | 25 |

![Molecules matched and decompositions written, by radius](../Workflows/Images/retro_matches_vs_min_change.png)

![Run time against the minimum number of changed atoms](../Workflows/Images/retro_runtime_vs_min_change.png)

The number of matched molecules falls steeply as the threshold rises: 82% of
molecules match at 1 changed atom, 12% at 3, and under 1% at 6. At low thresholds
the matches are mostly at radius 2 and 3. Radius 4 and 5 matches disappear by 5
and 6 atoms.

Run time falls from about 71 s at 1 atom to about 6 s at 8 atoms, with the element
prescreen. That is about 13-fold, against about 270-fold for the matches and 430-fold
for the decompositions written. The prescreen saves about 2.2 times at 1 to 5 atoms
and less at higher thresholds (1.3 times at 8), since fewer searches remain to skip.

Where the time goes depends on the threshold. At 1 atom, template matching for the
2000 molecules dominates. At 8 atoms, most of the run time is loading the templates
for the four radii: one molecule alone takes about 4.6 s at 8 atoms and 8.5 s at 1
atom, with or without the prescreen. The `-X minchange` filter discards templates
when they are loaded, which is why loading costs less at higher thresholds.

The fixed cost was measured by running one molecule through all four radii with
`-i do=1`:

| Min changed atoms | One molecule, with prescreen (s) | One molecule, without prescreen (s) |
|---:|---:|---:|
| 1 | 8.5 | 8.4 |
| 8 | 4.6 | 4.6 |

The timings in the table were taken with the driver's `-thr 4`, one run at a time
on an idle machine. Each figure is one run, so differences of a few percent are
not meaningful. Memory use was about 1.8 GB at 1 atom and 0.1 GB at 8 atoms, and
was the same with and without the prescreen.

### No-op decompositions

A no-op decomposition is one where the reversed template returns the target
itself: one of the precursors is identical to the target, ignoring atom map
numbers. A chirality-only no-op is identical once stereochemistry is ignored.
With `-X noop=drop`, the default, these decompositions are removed. `-X noop=keep`
writes them, and `-X noop=warn` writes them and reports each one on stderr.

No-ops are concentrated at low thresholds. At 1 changed atom, 5588 of 9467
decompositions (59%) are no-ops. At 2 atoms there are 71 of 3324, and from 3 atoms
upward there are 7 or fewer. Matches are counted before the drop, so the matched
column is the same for both settings. Dropping no-ops reduces the number of
molecules with output at every threshold, but the effect is large only at
threshold 1, where 461 molecules have no output by default. At thresholds 2 to 5
it is 2 molecules each. With `noop=keep` every matched molecule has output.

In the example we inspected (radius 2, threshold 1), a template returned the
target with an unmapped formic acid split off, so the mapped part of the precursor
reproduced the target. Whether this points to a fault in the template needs a
chemical check.

## Building the template library

This is a separate preparation workflow: mapped forward reactions are cleaned
and reversed, grouped by radius-specific signatures, and reduced to supported
representatives. Once the selected files exist, normal driver users need not
repeat it. See the [data guide](../../data/retrosynthesis/README.md) for full
ingestion policies and the bundled raw demo collection.

### Environment

Work in a separate directory for generated files and keep the original reaction
collection unchanged. If the tools environment is not already active:

```bash
source "/path/to/LillyMol/activate_lillymol"
```

Deactivate with `deactivate_lillymol` when finished, or before switching to
another LillyMol environment. Ingestion imports LillyMol
Python bindings, so use an interpreter matching the installed wheel or staged
modules. `run_python.sh` sets the checkout library paths and checks the staged
module ABI. Select a matching interpreter with `PYTHON=/path/to/python` if
necessary. See the
[Python build guide](../python/Build.md). This requirement is for ingestion,
not the standard-library-only driver. In the development environment this is the
venv's `python3`, version 3.12.

The signature helper currently calls the installed
`$LILLYMOL_HOME/bin/Linux/rxn_signature`. Ensure that it and the driver's chosen
executable are from the same LillyMol build; on other platforms use the C++
commands below with the appropriate executable location.

### Forward reaction input

Prepare one forward reaction per line, using a **unique, whitespace-free identifier**:

```text
mapped_reactants>agents>mapped_products reaction_id
```

The atom maps must identify corresponding atoms across the reaction. These tools
do not perform atom mapping. Unmapped or inconsistent reactions need separate
investigation. Use plain reaction SMILES, normalise any supplier-specific
annotations, and keep the original metadata separately. For a real collection,
assign short unique IDs first if the source identifiers are missing, repeated or
contain whitespace. Ingestion can assign `line<N>` to missing IDs, but meaningful,
unique IDs make grouping and provenance easier to audit.

Agents are ignored and can be absent.

The examples below use this three-reaction file, named `example.smi`. The second
record is the same transformation as the first, with different atom order and map
numbers, so it is a duplicate.

```text
[CH3:1][CH2:2][OH:3]>>[CH3:1][CH:2]=[O:3] ethanol_oxidation
[OH:13][CH2:12][CH3:11]>>[O:13]=[CH:12][CH3:11] duplicate_ethanol
[CH3:1][CH2:2][CH2:3][OH:4]>>[CH3:1][CH2:2][CH:3]=[O:4] propanol_oxidation
```

### 1. Ingest the reactions

```bash
$LILLYMOL_HOME/run_python.sh $LILLYMOL_HOME/contrib/bin/ingest_reactions.py example.smi
```

Ingestion cleans the reactions (deprotection, standardisation, valence, stereo,
duplicate detection) and writes `example.reversed.smi`, with rejects, unanchored
and duplicate files alongside. Each output record is `products>>reactants name`,
and the name of a duplicated reaction lists its members, here
`ethanol_oxidation:duplicate_ethanol`. The rules and reject reasons are in
[data/retrosynthesis/README.md](../../data/retrosynthesis/README.md).

For this example the output is:

```text
Wrote 2 representative reactions to example.reversed.smi
Duplicates: 1 in example.duplicates.tsv
```

### 2. Compute signatures

`rxn_signature` does not accept the `#` header line that ingestion writes, so
remove it first, then run one pass over the radii:

```bash
grep -v '^#' example.reversed.smi > example.reversed.body.smi
$LILLYMOL_HOME/contrib/admin/retrosynthesis/run_rxn_signature.sh \
  example.reversed.body.smi example.signatures.txt example.signature_skipped.smi 1 10
```

The output has one row per reaction: the changed-atom count, the reaction ID, and
one signature per radius. Reactions that fail to parse go to the skipped file.

### 3. Group the signatures into templates

```bash
$LILLYMOL_HOME/contrib/admin/retrosynthesis/make_templates.sh \
  example example.reversed.smi example.signatures.txt 2
```

For each radius from 1 to 10, reactions are grouped by signature, reactions with
zero changed atoms are excluded, and the first reaction in input order is the
representative. Support counts input reactions, and a duplicated name counts each
of its members. The script writes:

- `templates_example_r<R>.tsv`: every class, with columns support,
  representative ID and reversed record, sorted by support.
- `selected_example_s2_r<R>.rsmi`: classes with support at least 2, the
  minimum-support argument. The default is 2.

For this example, every radius has two classes. At support 2, only the ethanol
class is selected. To also create the files selected by `-S 1`, rerun the helper:

```bash
"$LILLYMOL_HOME/contrib/admin/retrosynthesis/make_templates.sh" \
  example example.reversed.smi example.signatures.txt 1
```

Both support levels can coexist because the support value is part of each
selected filename. The driver does not generate or refilter these files.

### 4. Run the prepared collection

The files are now ready for the [driver example](#worked-output). Use `-t` if they
are stored somewhere other than the current directory. For example:

```bash
"$LILLYMOL_HOME/contrib/bin/retrosynthesis_driver.py" \
  -s example -S 2 -r 1,2 -t . -U unmatched.smi targets.smi \
  > decompositions.txt 2> driver.err
```

## C++ reference

The recommended route is built from these executables. They are shown one at a
time, for inspecting an individual radius or for work outside the scripts. Run
them in a new directory, and keep the original reaction data unchanged.

### Optional: standardise the forward reactions

`rxn_standardize` can remove agents, unmapped components and nonparticipating
fragments before reversal:

```bash
rxn_standardize -v -d p \
  -D rmaa -D rmnmap -D rmrnp -D rmfnp -D rmdup \
  -X rmdmap -X rmncma \
  example.smi > cleaned_example.smi 2> cleanup.log
```

`-d p` writes `+` between components, which distinguishes separate reactants from
`.`-separated fragments within one component. Charges inside brackets, such as
`[K+]`, are not separators. `rmnmap` removes whole components with no mapping, and
`rmdup` removes unchanged whole components present on both sides. Unmapped K+ or
Ca2+ spectators are removed, but a mapped unchanged ion inside a larger component
survives. Preserve participating organometallic material when needed. Do not
standardise each side independently without checking its effect on atom
correspondence.

If you use the cleaned output, add `-p` to `rxn_reverse` below, because its
components are `+` separated.

### Reverse the reactions

```bash
rxn_reverse -i rsmi -v -S reverse.rsmi example.smi 2> reverse.log
```

Reversal also removes nonparticipating
material and cis/trans bond information. It discards reactions with multiple
remaining product components, or a disconnected remaining product, because they
cannot supply a single connected starting structure. Review the discard counts in
`reverse.log`. Parse errors are fatal, not skipped.

For the example, `reverse.rsmi` has three records, with the molecule to deconstruct
on the left:

```text
[CH3:1][CH:2]=[O:3]>>[CH3:1][CH2:2][OH:3] ethanol_oxidation
[O:13]=[CH:12][CH3:11]>>[OH:13][CH2:12][CH3:11] duplicate_ethanol
[CH3:1][CH2:2][CH:3]=[O:4]>>[CH3:1][CH2:2][CH2:3][OH:4] propanol_oxidation
```

### Fingerprint the environments (diagnostic)

Fingerprints are a diagnostic. The recommended route does not use them.

```bash
rxn_fingerprint -i -r 1 -K NC -K MD5 -K sep=tab \
  -P UST:AZUCORS -h -M cbc -M ebch -M aromb \
  reverse.rsmi > fingerprints_r1.tsv 2> fingerprint.log
```

There is no header. The three tab-separated fields are the reaction SMILES, the
identifier and the fingerprint MD5. Here `-i` selects reaction-SMILES input; it
does not take the `rsmi` argument used by `rxn_reverse`.

- `-r 1` selects the changing atoms and nearby context.
- `-K NC` selects sparse circular fingerprint output, and `-K MD5` writes a digest
  of its feature counts.
- `-h -M cbc` enables neighbour and bond-change considerations when identifying the
  reacting core.
- `-M ebch` adds features distinguishing changing atoms.
- `-M aromb` avoids treating aromatic Kekule bond assignments as reaction changes.

The two ethanol records have the same fingerprint, and propanol differs at radius
1. Fingerprint identity is not proof of reaction identity: different
transformations can share features. The fingerprint describes the reversed
left-side environment, not both sides. Properly reversed records have one
left-side component. Do not use `-m first` to hide unexpected multireactant input,
because it deliberately ignores the other reactants.

### Compute signatures

```bash
rxn_signature -a -O b -r 1 -P UST:AZUCORS \
  -F signature_rejected.rsmi reverse.rsmi \
  > signatures_r1.txt 2> signature.log
```

`-a` includes all components, and `-O b` includes both sides. Without these, the
default describes only the first reactant. `-F` records failed reactions and
continues, so inspect that file rather than assuming every record has a signature.

Each output line has the reaction SMILES, the changed-atom count, the reaction ID
and one signature. Signatures use internal isotope annotations, so keep the mapped
record from `reverse.rsmi` as the representative, not the SMILES printed here.
Records with zero changed atoms are excluded from grouping.

To group these signatures into templates, use the combined radius-1-to-10 signature file from
[Building the template library](#building-the-template-library) with
`make_templates.sh`. The single-radius diagnostic output above is not sufficient
input for that helper.

### Retrosynthesis

Select the templates for one radius with `make_templates.sh` or by hand, then run:

```bash
retrosynthesis -R 1 -P UST:AZUCORS -I selected_example_s2_r1.rsmi -X proto -X relaxncon \
  -U unmatched_r1.smi targets.smi \
  > decompositions_r1.textproto 2> retrosynthesis.log
```

`-I` reads the selected reversed reaction SMILES and builds the transformations.
`-R 1` sets the query context. **Use the same radius** that defined the
classes. Deduplicating at radius 1 and then building at radius 2 would keep an
arbitrary one of several larger contexts. The tools share a radius concept, but
do not assume every detail of query construction and signature construction is
identical.

`-X relaxncon` matches the driver's default. Without it, `retrosynthesis` requires
the template's exact connection count, so the results differ from the driver's.

`-X proto` writes one textproto record per target, described by
[`retrosynthesis.proto`](../../src/Molecule_Tools/retrosynthesis.proto). Each record
gives the starting molecule, reaction, family, radius and precursor SMILES. These
are text records, not a TFDataRecord binary stream. Without `-X proto`, the output
is human-readable SMILES-based text.

A reaction can have several embeddings, and different templates can produce the
same precursors. The number of generated records is not the number of independent
synthetic routes. The `-m` option skips, or writes to a file, molecules with several
scaffold embeddings. `-b` allows each molecule to be deconstructed by one reaction
only. Neither should be enabled silently in an exploratory run.

## Options reference: `retrosynthesis`

This table lists the options used in this workflow. `retrosynthesis -X help` and
the [source](../../src/Molecule_Tools/retrosynthesis.cc) give the full list.

| Option | Meaning |
|--------|---------|
| `-R <rad>` | maximum radius around the changing atoms |
| `-I <fname>` | reaction SMILES input |
| `-P ...` | atom typing for changing atoms (default `UST:AZUCORS`) |
| `-u reac` | remove redundant square brackets on input molecules |
| `-U <fname>` | write molecules with no reaction to this file |
| `-X proto` | write textproto records |
| `-X smirks` | also write each decomposition as a reaction SMILES, with atom maps removed |
| `-X nsmfp` | do not write the ALL line or the individual components |
| `-X relaxncon` | template atoms match at least as many connections (used by the driver) |
| `-X minchange=<n>` | do not use reactions with fewer than n changing atoms |
| `-X matched=<iso>` | label matched target atoms with isotope iso in SMIRKS records |
| `-X report=<fname>` | write a table of molecules read, matched and unmatched, by radius. A molecule counts as matched even if its only decompositions were no-ops removed by `noop=drop` |
| `-X noop=<drop\|keep\|warn>` | handle decompositions where the target is itself a precursor (default drop) |
| `-X prescreen=<on\|off>` | before searching a template, skip it if the element counts of its query exceed those of the target (default on). Off runs every search. Outputs are the same either way |
| `-X rpt=<n>` | report progress every n molecules |
| `-X rmwidow` | remove widow atoms |
| `-m .` or `-m <fname>` | skip, or write to a file, molecules with several scaffold embeddings |
| `-b` | allow each molecule to be deconstructed by one reaction only |
| `-z` | ignore reactions with no changing atoms |
| `-Z` | ignore reactions that cannot be constructed |
| `-L` | strip products to the largest fragment |
| `-Q <fname>`, `-n <header>` | save the queries, with an optional header on each name |
| `-S` | suppress file names in output (for regression tests) |
| `-v` | verbose output |

## Input formats other than reaction SMILES

This workflow, and the scripts and examples above, use reaction SMILES only.
The tools also accept reactions in RXN files, RDF files and other MDL-derived
forms, through their input options. For example, `rxn_reverse` reads RXN files by
default and reaction SMILES with `-i rsmi`. Those forms are supported by the
tools but are not exercised by this workflow, so they are not covered by the
examples or the checks in this document.

## Shared context completion

Fingerprinting, signatures and retrosynthesis all complete the radius-selected
atom set with the same rule: any atom outside the set that is connected to an
included atom by a nonaromatic double or triple bond is added. This adds carbonyl
oxygens, nitrile nitrogens, both oxygens of LillyMol's neutral `O=N=O` nitro group,
and the other end of alkene, alkyne and imine linkages. The added atom need not be
terminal. Input is assumed to be standardised, so alternative charge-separated nitro
representations are not handled.

Completion is a single step, independent of atom order. All additions are collected
before the atom set is updated. Added atoms are context, not new radius origins, so
they do not trigger further expansion through conjugated systems or cumulenes. The
radius is still measured from the original reacting core, so multiple-bonded
neighbours can lie beyond the nominal radius, including at radius zero. Singly
bonded amide and ester neighbours are not added.

The shared C++ helper `reaction_context::CompleteContext` has an optional second
step, `complete_functional_groups=true`, which is off by default and is not
available from the command line. When enabled, it also adds excluded N and O atoms
singly bonded to an included centre that carries a terminal `=O`, `=N` or `=S`, including
ring bonds, so lactams and lactones are covered along with acyclic amides and esters.

Regenerate saved fingerprints, signatures and templates whenever the completion
policy changes, and use one LillyMol version throughout a workflow.

## Validation

Before using a collection:

1. Apply each reverse template to its original product and check that the expected
   precursors are recovered. Compare structures under an explicit salt,
   stereochemistry and standardisation policy, not by literal SMILES text.
2. Check that results are invariant to atom order, map-number relabelling and
   component order.
3. Include substitutions, couplings, bond-order changes, cyclisations and spectator
   ions in the validation set, and separate chemistry that reversal does not
   support.
4. Track input, rejected, reversed, signed, unique and selected record counts, and
   keep each log and rejection file.
5. For predictive evaluation, separate related source reactions before selecting
   templates. Duplicate records on both sides of a split inflate apparent
   performance.

Support counts are counts of input records, not independent experiments. Repeated
publications, database duplicates or replicated measurements can inflate them. A
high-support template is not thereby a good reaction: inspect representatives,
mapping and inferred bond changes before large-scale use.

The signature classes are **radius-specific**. They are not guaranteed to be
identical whole reactions or exact mapped graph-edit templates, because each side
is canonicalised separately. They deliberately group reactions that differ outside
the chosen local context. They are not merged with the forward signature.

The regression tests `rxn_signature_test.py` and `rxn_reverse_test.py`, in
`src/Molecule_Tools`, check radius independence, invalid mapping, reversal,
rejection, output failures and preservation of the input file. They are
infrastructure checks, not validation of a new collection's chemical coverage.
