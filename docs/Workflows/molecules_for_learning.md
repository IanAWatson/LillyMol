# Generating Molecules for Pretraining

This HOWTO describes LillyMol tools that generate virtual molecules from a set of
starting molecules. The workflows are aimed at data augmentation and pretraining,
where the goal is a large, chemically plausible population of molecules around
compounds of interest, not an exhaustive enumeration of analogues.

The generated molecules are intended for augmenting training sets and for
pretraining AI models.

The workflows below assume that you have a starting SMILES file, `start.smi`,
containing molecules worth augmenting. Timings and product counts quoted in this
document were measured on an Intel Xeon Platinum 8488C server with 32 logical
CPUs and 61 GB of memory. They depend on the input, the options and the hardware,
so treat them as indicative only.

To run several generators as one workflow, use
[`generate_molecules.sh`](generate_molecules.md). It provides common cleanup,
optional staged distance filters, provenance, parallel deduplication, local
concurrent jobs, and prepare/collect modes for cluster execution.

## Choosing a Generator

Several LillyMol tools can generate new molecules from a starting set. They use
very different strategies, and it is usually worth trying more than one method.

| Tool | Strategy | Behaviour | Typical scale |
| -------------------------------------------------- | ------------------------ | -------------------- | -------------- |
| [medchem_wizard](/docs/Molecule_Tools/medchemwizard.md) | reaction-driven transformations | exhaustive, deterministic | moderate |
| [minor_changes](/docs/Molecule_Tools/minor_changes.md) | small local edits to one molecule | exhaustive | moderate |
| [random_molecular_permutations](/docs/Molecule_Tools/random_molecular_permutations.md) | larger random edits from fragment rules | stochastic | tunable |
| [sidechain_switcheroo](/docs/Molecule_Tools/sidechain_switcheroo.md) | swaps sidechains found within the input set | exhaustive, deterministic | can blow up combinatorially |
| [safe_generate](/docs/Molecule_Tools/SAFE.md) | text-based SAFE fragment replacement and breeding | stochastic by default, exhaustive with `-e` | high, library dependent |
| [substituent_identification](/docs/Molecule_Tools/substituent_identification.md) | local matched-pair-like substituent replacement | exhaustive | library dependent |
| [ring_replacement](/docs/Molecule_Tools/ring_replacement.md) | exact ring replacement from a ring library | exhaustive | moderate |
| [ring_replacement_inexact](/docs/Molecule_Tools/ring_replacement.md) | broader ring replacement from a ring library | bounded by `-x`, which variants are kept is arbitrary | moderate to high |

"Exhaustive" means the tool explores every opportunity allowed by its options and
limits. "Stochastic" means it samples, so a run explores only part of the
possible space, so repeat runs can give different products.

Some tools operate on individual molecules, while others operate on a set of
molecules and so can create hybrids within the starting set. Tools that make
intermolecular combinations, such as `sidechain_switcheroo` and `safe_generate`,
can grow rapidly with the diversity and size of the input set. For those tools,
splitting the input changes the products generated. For tools that operate
primarily on each molecule independently, splitting large inputs is usually a
good way to manage long runs.

The tools do not all produce identical output conventions. Product names may
contain different annotations, duplicate suppression varies by tool, and some
outputs may contain residual isotopic labels. Treat the raw output as an
intermediate file and use the common cleanup step below before combining
products.

Many generators form products with impossible valence states while searching.
Most such products are discarded, but the warnings can be noisy. For large runs,
redirect standard error to a log file.

```bash
command ... start.smi > products.smi 2> products.log
```

All tools have many additional options. The commands below are starting points;
consult the linked tool documentation before large production runs.

## Immediate Generators

These tools are the easiest to run because they do not need a precomputed
fragment or ring database.

### Medchem Wizard

[medchem_wizard](/docs/Molecule_Tools/medchemwizard.md) applies reaction-like
medicinal chemistry transformations from the reaction set in
`${LILLYMOL_HOME}/data/MedchemWizard`.

```bash
medchem_wizard.sh -U all -m 20 -M 50 -c -V . -y -l -v start.smi > products.smi
```

`-m` and `-M` set the lower and upper product atom counts. `-U all` suppresses
duplicate products across all starting molecules. This is useful, but memory use
increases with the number of products retained. `-V .` discards products with bad
valences, `-y` standardises the products, and `-l` keeps the largest fragment.

On a random set of 2000 ChEMBL molecules, this generated 683k products in about
40 seconds.

### Minor Changes

[minor_changes](/docs/Molecule_Tools/minor_changes.md) makes small, chemically
conservative changes to each input molecule. `minor_changes.sh` supplies the
default configuration and fragment library from `${LILLYMOL_HOME}/data/minor_changes`.

```bash
minor_changes.sh -c -l -x start.smi > products.smi
```

This tool does not discard duplicate products, so post-process its output with
[unique_molecules](/docs/Molecule_Tools/unique_molecules.md) or the common
cleanup workflow below.

```bash
minor_changes.sh -c -l -x start.smi | unique_molecules -g all -S - - > products.smi
```

Starting with 2000 random ChEMBL molecules, this generated 795k products in 54
seconds. There were 656k unique products.

### Random Molecular Permutations

[random_molecular_permutations](/docs/Molecule_Tools/random_molecular_permutations.md)
makes more substantial changes than `minor_changes`. It uses installed fragment
libraries, and additional libraries can be supplied with `-L`.

```bash
random_molecular_permutations.sh -r 5 -R 7 -c 15 -C 50 -y 1 -Y 6 -G +1 -G -1 start.smi > products.smi
```

This example constrains the generated molecules by ring size, atom count and ring
count:

- `-r 5 -R 7` never forms a ring of 5 or fewer atoms, or of 7 or more atoms, so
  only six-membered rings are formed.
- `-c 15 -C 50` limits the atom count.
- `-y 1 -Y 6` limits the number of rings.
- `-G +1 -G -1` allows at most one ring to be added and one ring to be removed.

Tighten these limits if the output becomes too broad for the intended learning
task. Adding `-U all` removes duplicates across the whole run.

Starting with 2000 random ChEMBL molecules, this generated 1.4M products in 54
seconds. There were 953k unique products.

## Collection-Dependent Generators

These tools use relationships among molecules or fragments. They can generate
many more products, but the product set depends strongly on the input collection
or on a prebuilt library.

### Sidechain Switcheroo

[sidechain_switcheroo](/docs/Molecule_Tools/sidechain_switcheroo.md) identifies
sidechains and swaps them among the molecules in the input set.

```bash
sidechain_switcheroo -s '[R]!@-*' -z i -x 2 -I -V -c -v start.smi > products.smi
```

`-s` gives the SMARTS that defines the join between scaffold (first matched
atom) and sidechain (second matched atom). `-x 2` permits up to two sites to be
permuted at once. `-X <n>` keeps only the `<n>` smallest sidechains found, which
is a useful way to reduce the number of products.

The tool is exhaustive and deterministic, so every permitted combination is
generated. On large, diverse sets of starting molecules this can blow up
combinatorially: the number of products grows with the number of distinct
sidechains in the input, and the limits `-x` and `-X` are the main controls.
Because the operation exchanges sidechains within the input, splitting the input
changes the accessible sidechain combinations, so do not split it unless that is
intentional.

On a random set of 2000 ChEMBL molecules, which are by definition diverse, the run
had produced about 16M molecules after 20 minutes and 55.4M after 1 hour 15
minutes. It was not stopped, and the count was still rising. This tool is best
suited to focussed sets of related molecules.

### SAFE Generate

[safe_generate](/docs/Molecule_Tools/SAFE.md) works on SAFE SMILES, where
isotopically marked connection points make fragment replacement a text
operation. First convert the starting molecules to SAFE form and write a summary
of their fragments.

```bash
mol2SAFE -I 1 -S start.lib.textproto start.smi > start.safe.smi
```

It is possible to run on the starting set alone, but the output is usually more
interesting when external fragments are also supplied. LillyMol ships dicer
fragment summaries in `${LILLYMOL_HOME}/data/dicer_fragments`. The
`FRAG_1_1` to `FRAG_1_5` files contain ChEMBL fragments with a single attachment
point, up to five heavy atoms. Aggregate them with
[dicer_fragments_collate](/docs/General/dicer_fragments_collate.md):

```bash
dicer_fragments_collate -p 10 -nosmi -v \
        ${LILLYMOL_HOME}/data/dicer_fragments/FRAG_1_[1-5].textproto > frag.textproto
```

`-p 10` keeps fragments seen at least 10 times. `-nosmi` is required for these
files, whose records do not have a leading SMILES. The output is already in the
library form that `safe_generate` reads, so it is passed directly with `-L`; it
does not need to go through `mol2SAFE`.

```bash
safe_generate -n 1000 -b 1000 -L frag.textproto -L start.lib.textproto \
  start.safe.smi > products.smi
```

- `-n 1000` requests up to 1000 products from each starting molecule by replacing
  SAFE fragments with randomly chosen library fragments. This mode is stochastic.
- `-b 1000` requests up to 1000 products by breeding fragments between input
  molecules.
- `-e <n>` adds exhaustive replacement from each library, writing at most `<n>`
  accepted variants per input molecule per library. `-e 0` removes the limit, which
  can produce very large outputs, so it is not used in this example. `-e` needs a
  fragment library.
- `-C <file>` optionally supplies a `safe_generate` textproto configuration. The
  example runs without one.

The three modes run one after another in a single invocation, so `-n`, `-b` and
`-e` can be combined.

Using only the starting set as the library (no `frag.textproto`), with the same
2000-molecule input, `safe_generate` produced 171k products in 4 minutes 48
seconds.

### Substituent Identification

[substituent_identification](/docs/Molecule_Tools/substituent_identification.md)
is a local matched-pair-like generator. During a database build, it fragments
known molecules and stores each substituent keyed by the circular-fingerprint
context in which it occurred. During lookup, a starting molecule is fragmented in
the same way, and compatible substituents from the database are proposed as
replacements.

Build the database from a large collection of real molecules, such as ChEMBL or
an internal collection:

```bash
substituent_identification -B -d chembl.frags.bdb -R 5 -w 10 -M 12 -v \
  -Y dbproto -Y rpt=10000 chembl.smi
```

This may take a while. `-Y rpt=10000` reports progress every 10,000 molecules.
The database size depends strongly on the maximum radius (`-R`) and the maximum
substituent size (`-M`).

`Makefile.collection` builds `substituent.5.bdb` in the same way from a large
compound collection. That database is very broad, so for many tasks it will
contain substituents that are too diverse for the starting set.

Once the database has been built, use it to replace substituents in the starting
set:

```bash
substituent_identification -d chembl.frags.bdb -s '[r]-!@*' -k -I \
  -Y maxgen=100 start.smi > products.smi
```

This breaks a bond between a ring atom and an exocyclic atom and replaces the
removed fragment with database fragments seen in similar contexts. Use a more
specific SMARTS (`-s` or `-q`) to replace only particular substituents. `-I`
removes isotopic labels from products before writing. `-Y maxgen=100` limits the
number of products per input molecule, which is a useful guard for broad queries
and large databases.

Starting with 2000 ChEMBL molecules, restricting replacement to aromatic
substituents of up to 4 atoms and not limiting output, this generated 939k
molecules in 2 minutes 35 seconds.

Lifting those restrictions and allowing substitutions at more positions, 835
input molecules generated 12.4M products in about 20 minutes. A broader variant
is:

```bash
substituent_identification -v -d substituent.5.bdb -M 8 -y -k -r 2 -I \
  -Y maxgen=100 start.smi > products.smi
```

This allows substituents of up to 8 atoms, processes all atoms with hydrogens
and all non-ring single bonds (`-y`), and uses a radius-2 context for comparable
fragment swaps (`-r 2`). `-Y maxgen=100` is kept as a guard against very large
output.

## Ring Generators

These tools replace ring systems using curated ring libraries. They are often a
good way to generate realistic scaffold variants, but their products may look
further from the starting molecules by fingerprint similarity than the chemical
change suggests.

The ring libraries are distributed in `${LILLYMOL_HOME}/data/ring_replacement`.
Install them first with `install.py` in that directory (see the README there).

### Ring Replacement

[ring_replacement](/docs/Molecule_Tools/ring_replacement.md) performs precise
replacement of rings matched by a query. A very generic ring query plus a broad
replacement-ring library can generate many plausible variants.

Replacement rings are the files written by `ring_extraction`. `ring_extraction`
can write the names of all the files it creates with `-X list=<file>`, and
`-R F:<file>` then uses every ring file in that list. `-n <ex>` keeps only
replacement rings with at least `<ex>` examples, so no separate pre-filtered
list is needed.

```bash
ring_replacement -R F:rings.list -n 10 -s '[R]' -z i -u -d -I . start.smi > products.smi
```

`-s '[R]'` selects any ring atom. `-u` writes unique products only.

By default a replacement ring is used only if it has been observed with the same
substitution pattern as the starting ring. So a para-substituted ring is replaced
only by rings seen with a para substitution pattern. `-d` relaxes that
requirement, so a substitution pattern can be generated on a ring that has never
been observed with it. This gives many more products, some of them chemically
unusual. To limit how much the molecular formula can change, use `-f <n>`, which
allows a ring replacement only when the formula differs by at most `<n>` (minimum
2, must be even).

The names in `rings.list` are resolved relative to the list's directory unless
they are absolute, so keep the list beside the ring files. `Makefile.collection`
does this.

Running with the rings restricted to at least 10 exemplar structures, this
generated 178k molecules in 2 minutes 28 seconds.

### Ring Replacement Inexact

[ring_replacement_inexact](/docs/Molecule_Tools/ring_replacement.md) allows
broader replacement than exact ring replacement. Ring sizes can change and
substitution patterns are not necessarily preserved.

```bash
ring_replacement_inexact -R F:rings.list -n 10 -s '[R]' -z i -I . start.smi > products.smi
```

`-I .` is required, although its argument is not otherwise used. Use `-x <n>`
to limit the number of products per starting molecule; it is worth setting for
exploratory runs. Use `-e` to keep same-ring attachment relationships from the
starting molecule.

`ring_replacement_inexact` output will include many of the products of exact
`ring_replacement`, as well as replacements with different ring topologies. The two
tools use different code paths, so the overlap is not guaranteed and has not been
tested. Run both if you need the exact products.

Starting with 2000 random ChEMBL molecules, `ring_replacement_inexact` generated
10.9M molecules in about 26 minutes. These molecules are likely to be further
removed from the starting set than the output of some of the other tools.

### Others

[trxn](/docs/Molecule_Tools/trxn.md) applies reactions. For a given set of
starting molecules there may be project-specific transformations that generate
useful variants of the starting set.

`replace_sidechain.sh` replaces an identified sidechain with sidechains that were
previously identified. It overlaps in function with several of the other tools
here. If your objective is to replace one specific sidechain, use a focussed
operation; see [sidechain replacement](/docs/Workflows/sidechain_replacement.md).

`smiles_mutation.sh` randomly permutes SMILES strings, and most of the results are
invalid. It can be entertaining to see what it produces, but it is seldom useful
for generating training molecules.

## Common Cleanup

Generated products from different tools can be identical. They can also contain
residual isotopic labels, multiple fragments, or structures that should be
rejected by normal LillyMol standardisation and valence checks.

Run each raw product file through `fileconv` before combining product streams:

```bash
fileconv -V -g all -I change -v -f lod -S products_ok products.smi
```

This writes `products_ok.smi`. The options discard molecules with abnormal
valences (`-V`), standardise them (`-g all`), remove isotopic labels (`-I change`)
and keep the best fragment (`-f lod`). Atom-count and ring limits are available
with `-c`, `-C`, `-r` and `-R`.

If you need to keep track of which generator produced each molecule, record that
before combining the product files. `medchem_wizard -W <sep>` appends reaction
names to its products. For other tools, append a tag to each record:

```bash
awk -v g=minor_changes '{ print $0, g }' products.smi > products_tagged.smi
```

This adds the tag as a further word on each line, so it becomes part of the name
field.

These virtual molecules were not generated with a general reactivity or
undesirable-functionality filter, so this is also a good stage to apply
[Lilly Medchem Rules](/docs/GettingStarted.md#medchem-rules) or project-specific
filters.

After cleanup, combine the product files and deduplicate them. For large files,
use [unique_molecules_parallel](/docs/Molecule_Tools/unique_molecules_parallel.md):

```bash
unique_molecules_parallel.sh -thr 16 -S unique generated.smi
```

Use a thread count appropriate for the machine. Depending on how many molecules
were generated, this may be the longest step in the workflow.

## Triage and Substructure Filtering

Generated sets are usually much larger than needed, so a fast first pass on
simple properties and substructures is worth doing before the slower steps.

[molecule_filter](/docs/Molecule_Tools/molecule_filter.md) applies hard limits on
simple molecular descriptors, such as atom count, ring count and alogP, set in a
textproto file. It writes the molecules that pass. It can also score the survivors
with utility functions.

```bash
molecule_filter -F config.textproto products_ok.smi > passed.smi
```

For large inputs, `molecule_filter_parallel.sh` runs the same filter on several
threads with the same options. It accepts only one input file.

```bash
molecule_filter_parallel.sh -thr 16 -F config.textproto products_ok.smi > passed.smi
```

For positive or negative substructure filtering, use
[tsubstructure](/docs/Molecule_Tools/tsubstructure.md) through
`tsubstructure_parallel.sh`. `-m` writes the matching molecules and `-n` writes the
non-matching ones, so one run splits the set in two. Both need named files rather
than stdout.

```bash
tsubstructure_parallel.sh -thr 16 -m matched.smi -n unmatched.smi -s 'c1ccccc1' products_ok.smi
```

Omit `-n` if you only want the matches. The [tsubstructure](/docs/Molecule_Tools/tsubstructure.md)
documentation describes the query options for more complex queries.

## Proximity to Starting Molecules

Some workflows require generated molecules to remain close to the starting set.
This is project-dependent. For example, exact ring replacements may be chemically
conservative even when a fingerprint Tanimoto distance changes substantially.
`ring_replacement` also has options (`-f`) that limit molecular formula changes
during replacement.

Use `gfp_distance_filter` to remove products that are too far from every starting
molecule. The starting molecules are supplied as a fingerprint file with `-p`,
and the products are read from standard input:

```bash
gfp_make.sh start.smi > start.gfp
gfp_make.sh products.smi | gfp_distance_filter -p start.gfp -T 0.25 -N 1 -f - > okdistance.smi
```

`-T 0.25` counts a product as close to a starting molecule when their distance is
below 0.25. `-N 1` requires at least one such starting molecule, so the output
keeps products within 0.25 of at least one starting molecule. `-f` writes SMILES.
The right threshold depends on the objective of the enumeration and should be
tuned empirically.

## End-to-End Example

This sequence combines a generator, cleanup, deduplication and a distance filter.
Each step is one of the commands above.

```bash
minor_changes.sh -c -l -x start.smi > minor.smi
fileconv -V -g all -I change -f lod -S minor_ok minor.smi
unique_molecules_parallel.sh -thr 8 -S minor_unique minor_ok.smi
gfp_make.sh start.smi > start.gfp
gfp_make.sh minor_unique.smi | gfp_distance_filter -p start.gfp -T 0.25 -N 1 -f - > minor_final.smi
```

Replace `minor_changes.sh` with any other generator, and combine the cleaned
output of several generators before the deduplication step.

## Summary

The generators discussed here take different approaches to molecule generation.
Some operate on each molecule independently, some depend on the whole input
collection, and some require prebuilt fragment or ring libraries. Expect overlap
between methods, and plan a common cleanup and deduplication pass before using
the generated molecules for training.
