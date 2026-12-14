# Local-context substituent activity analysis

`substituent_activity` finds measured activity changes associated with replacing a
substituent in a specified local chemical context. It uses a database built by
[substituent_identification](substituent_identification.md), generates replacement
products, and looks for those **complete product structures** in the measured set.
Activities belong to the starting molecule and measured product, never to the
molecule that donated the replacement fragment.

## First run

Prepare a SMILES file with identifiers and a whitespace-separated activity file:

```text
Id activity
propane 1
ethanol 3
ethylamine 5
ethane 0
```

The corresponding molecules are `CCC propane`, `CCO ethanol`, `CCN ethylamine`
and `CC ethane`. A header is optional; recognised identifier header names are
`Id`, `ID` and `Name`. The first word of each molecule name is its identifier.
One endpoint is supported, with no scaling or interpretation of its values.

Build a fragment database and its context SMARTS database:

```shell
substituent_identification -B -d fragments.bdb -R 2 -w 1 -M 4 \
  -g all -Y dbproto -Y bit2smt=context.bdb measured.smi
```

Analyse at one exact radius:

```shell
substituent_activity -d fragments.bdb -Y bit2smt=context.bdb \
  -R 2 -c -g all -X measured.activity -M 4 \
  -S transformations.tsv -O observations.tsv measured.smi
```

Use the same preprocessing and atom typing for database building and analysis.
The builder currently removes chirality automatically; **use `-c` when analysing
such a database**. The analysis tool retains tetrahedral chirality unless `-c` is
specified. Both tools discard directional bond stereo and reduce to the largest
fragment. `-g` controls standardisation, and `-P` controls atom typing (default
`UST:AFUY`). Atom typing and preprocessing are not verified against database
metadata: matching them is the user's responsibility.

Existing isotope labels are rejected because generation reserves isotopes for
attachment points. If ignoring isotopic identity is appropriate, explicitly add
`-g isotope` to **both** database building and analysis. This can merge distinct
measured structures, and conflicting activities will then be reported.

`-R` is required and selects exactly one radius available in every supplied
fragment database. There is no fallback to smaller radii. Run separately to
compare radii. Multiple `-d` databases may be supplied; all must use compatible
atom typing and preprocessing and the context SMARTS database must cover the
observed contexts.

## Observations and summaries

`-O` writes individual observations; `-S` writes a summary. Both are tab-separated
and include a header. Either can use `-` for stdout, but both cannot do so together.
Floating point output uses `fmt` with three decimal places, omitting trailing
zeros and normalising negative zero to `0`. Calculations retain full precision;
rounding happens only when writing output. Consequently, a displayed delta may
differ slightly from the difference of the two displayed activities.

Summary rows are ordered by fragment names and context bit, making output
reproducible. Each row describes a fragment change in one context at the selected
radius. Isotope `1` in fragment SMILES marks the attachment atom; `H` denotes
hydrogen. This first version replaces non-ring single bonds and grows at atoms
with hydrogen; multiple-bond additions are excluded.

The direction is the lexicographic ordering of canonical fragment SMILES:

```text
delta = activity(to) - activity(from)
```

Positive means numerically larger, without assuming that this is better. The
observation file includes the two identifiers, their activities and the delta.
For the four-molecule example above, radius 1 gives six measured pairs, including
ethane to ethanol (`H` to `[1OH2]`, delta 3).

The summary reports the number of distinct pairs and molecules, mean, median,
sample standard deviation, quartiles, minimum, maximum and fraction of positive
deltas. Standard deviation is `NA` for a single pair. Quantiles use linear
interpolation between adjacent sorted values. All individual deltas and endpoint
indices are retained in memory until output is written; the optional observation
file makes their provenance available for further analysis.

The context SMARTS is the saved donor environment from the bit-to-SMARTS database,
not a newly inferred exact common core. Groups are identified by radius, bit and
fragment change. Fingerprint collisions and coarse atom typing can group different
chemical environments; the complete product identity check establishes that each
reported measured pair exists, but does not eliminate this grouping limitation.
Missing SMARTS for an otherwise retained observation is an error.

## Protobuf export

Use the exported evidence with
[substituent_activity_generate](substituent_activity_generate.md) to propose
independent single-substitution products in a requested endpoint direction.


Use `-B` to write a binary protobuf, or `-T` for the equivalent readable textproto:

```shell
substituent_activity -d fragments.bdb -Y bit2smt=context.bdb \
  -R 2 -c -g all -X measured.activity -M 4 \
  -e CHEMBL233_Ki -Y 'units=log10(Ki)' \
  -B activity_changes.pb -T activity_changes.textproto \
  -S transformations.tsv measured.smi
```

All four outputs (`-S`, `-O`, `-B`, `-T`) are optional individually; request at least
one. Any one output can use `-` for stdout. Proto filenames ending in `.gz` are
compressed with gzip. Binary output is **one complete `Analysis` message**, not
a TFDataRecord stream. The schema is
[substituent_activity.proto](../../src/Molecule_Tools_Bdb/substituent_activity.proto),
with C++ and Python Bazel targets `substituent_activity_cc_proto` and
`substituent_activity_py_proto` in `//Molecule_Tools_Bdb`.

The version 1 message contains:

- Configuration: exact radius, atom typing, chirality and fragment policies,
  standardisation and aromaticity directives in command-line order, attachment
  isotope convention, fingerprint algorithm identifier, and generation limits.
- A shared measured-molecule table containing identifiers, preprocessed unique
  SMILES and full-precision activity values.
- Transformation records containing the from/to fragment SMILES, context bit,
  context SMARTS, summary statistics and every retained observation. Observation
  endpoints are **zero-based indices into the shared molecule table**. Their
  deltas are `activity(to) - activity(from)` in the stored fragment direction.
- Provenance: source files, database filenames, generated-candidate and observation
  counts, collapsed duplicate count, and indices of molecules reaching the
  generation cap. These cap hits mark potentially incomplete evidence.

`-e` supplies an endpoint name; otherwise the second activity-file header token is
used when a recognised header is present. Without either, the endpoint is
unspecified. `-Y units=...` is an optional description of the units or scale.
Neither option changes the input values.

Both binary and textproto exports retain unrounded `double` values, independent
of the three-decimal tabular reports. Sample standard deviation is absent for a
single pair. Positive, negative and exactly-zero delta counts are all retained:
when reversing a transformation, the original negative fraction becomes the
positive fraction, rather than necessarily `1 - fraction_positive`.

The configuration records the analysis settings; it does not verify how the donor
databases were built. Empty directive lists mean LillyMol defaults. External query
or standardisation files referenced by directives are not embedded in the export.
A consumer must check the format version and configuration, then match
contexts and departing fragments using compatible fingerprinting. The SMARTS is
explanatory metadata. Version 1 is intended to support **one substitution per
product**; alternative sites or changes produce separate products, and effects
must not be added to predict sequential transformations.

## Evidence and limitations

Symmetry-equivalent hydrogen growth sites are processed once. Bond cuts use the
existing endpoint symmetry filtering. For molecules containing tetrahedral chiral
centres, analysis conservatively keeps all sites instead of applying these
symmetry shortcuts. Sites sharing a local fingerprint but differing elsewhere in
the molecule remain eligible.

Repeated donors, symmetry and reverse discovery do not increase support: the
same measured pair contributes once per transformation/context group. Different
valid fragment explanations for a pair are retained in their respective groups;
counts across groups are therefore not counts of independent pairs. Pairs that
share a molecule or chemical series are also statistically dependent. Broad
activity distributions are part of the result, not evidence of a single reliable
effect. No significance test or predictive validation is implied.

Identical preprocessed structures with exactly equal activities are collapsed,
retaining the first identifier and reporting the count. Conflicting activities
for identical structures, repeated activity identifiers, repeated molecule
identifiers and missing activities are errors. Resolve replicate measurements
explicitly before running the tool.

`-M` limits added fragment size (default 4 atoms); `-u` requires a minimum number
of donor examples (default 1). `-Y maxgen=N` caps generated candidates per starting
molecule (default 10000). Cap hits are reported, including the molecule identifier;
results may then be incomplete and depend on generation order. A cap hit is
conservative: reaching exactly the limit is reported even if no further products
would have existed. Database construction filters also affect which pairs can
be discovered. An absent observation does not prove a transformation is absent.

## Initial pilot

On the 3,141-molecule CHEMBL233 Ki training set, a database built with `-R 2 -M 4
-w 1 -g all -g isotope` and analysed at radius 2 with `-c -g all -g isotope`
generated 903,461 candidates and retained 13,529 observations in 11,093 groups.
There were no generation-cap hits. There were 348 groups with at least three
pairs and the largest contained 59; 9,960 groups contained only one pair.
These counts refer to group-specific observations, not globally unique pairs.
The pilot took approximately 1.1 seconds to build and 41.6 seconds to analyse on
the development system. It demonstrates feasibility and substantial sparsity,
not predictive utility or a general performance guarantee.

## Build and tests

This tool requires BerkeleyDB, like the generator:

```shell
cd src
bazel build -c opt --config=native //Molecule_Tools_Bdb:substituent_activity
ruby test/run_all_test.rb -bindir "$PWD/bazel-bin/Molecule_Tools_Bdb" substituent_activity
```

The executable regression also needs `substituent_identification` in the same
binary directory. Library tests exercise the streaming analysis interface and
ensure the ordinary generation interface continues to work.

Binary/textproto round trips, full precision, metadata, zero deltas, sample
statistics, generation caps and compressed exports are tested with:

```shell
bazel test -c opt --config=native //Molecule_Tools_Bdb:substituent_activity_proto_test
```
