# LillyMol and RDKit fragment descriptor comparison

This report predates adoption of the ring-bond-count defaults. It compares the
85 earlier adapted LillyMol queries with RDKit 2026.09.3's **original**
fragment SMARTS, using the same four local ChEMBL samples as the coverage study.
Both matching and timing use the Python bindings. Counts are unique embeddings;
a difference below means a different numeric count, not only hit versus no hit.

* [Per-descriptor comparison counts](comparison.tsv)
* [Individual timing measurements](timings.tsv)
* [Representative differences and atom/bond annotations](comparison_examples.tsv)
* [RDKit input/sanitization failures](rdkit_parse_failures.tsv)
* [Original RDKit SMARTS snapshot](../../../data/queries/fragment_descriptors/queries_rdkit_original.smt)
* [Exact LillyMol query snapshot used for this report](../../../data/queries/fragment_descriptors/queries_before_ring_bonds.smt)
* [Reproducible comparison/timing script](compare_bindings.py)
* [Same-query annotation diagnostic script](diagnose_comparison.py)

## What is compared

The following labels are the columns in `comparison.tsv`:

| Label | Left | Right | Purpose |
| --- | --- | --- | --- |
| `operational` | Adapted LillyMol queries after `Standardise.activate_all()` | Original RDKit queries on original input, parsed/sanitized by RDKit | Compare the normal workflows |
| `standardized_original` | Adapted LillyMol queries after standardization | Original RDKit queries on the SMILES written by standardized LillyMol | Control for LillyMol standardization |
| `same_original_queries` | Original SMARTS in LillyMol on standardized molecules | Original SMARTS in RDKit on standardized SMILES | Check the original query definitions in both engines |
| `same_adapted_queries` | Adapted SMARTS in LillyMol on standardized molecules | The same adapted SMARTS in RDKit on standardized SMILES | Check adapted query interpretation |
| `standardization_changes_rdkit` | Original RDKit queries on original input | Original RDKit queries on standardized SMILES | Measure the effect of the standardization step within RDKit |
| `query_adaptation_changes_rdkit` | Original RDKit queries on standardized SMILES | Adapted queries in RDKit on standardized SMILES | Measure the two query changes within RDKit |

Parsing SMILES written by LillyMol does **not** force RDKit to adopt LillyMol's
aromaticity, ring membership, or neutral hypervalent representations. RDKit still
sanitizes that graph, including rewriting nitro, N-oxide, and azide forms. These
controlled comparisons therefore separate preprocessing effects but cannot make
the two toolkits' molecular representations identical.

## Results

| Sample | Molecules read | RDKit failures | Comparable descriptor values | Operational differences | Differences with standardized input |
| --- | ---: | ---: | ---: | ---: | ---: |
| `rand100k.smi` | 100,000 | 1 | 8,499,915 | 4,151 | 2,474 |
| `rand50k.smi` | 50,000 | 2 | 4,249,830 | 2,153 | 1,141 |
| `rand10k.smi` | 10,000 | 0 | 850,000 | 463 | 217 |
| `rand2k.smi` | 2,000 | 0 | 170,000 | 65 | 50 |

On `rand100k.smi`, the operational comparison agrees on 99.95116% of comparable
values. Using LillyMol-standardized input for RDKit raises this to 99.97089%.
The 4,151 operational differences affect 1,569 molecules; after controlling the
input standardization there are 2,474 differences affecting 1,295 molecules.

The high overall percentage partly reflects the sparsity of these descriptors.
On the 100k sample, 1.569% of comparable molecules have at least one operational
difference. The comparison table also reports disagreements conditional on
either implementation finding the feature; those columns make differences in
rare descriptors easier to see without dilution by shared zeros.

RDKit could not sanitize one molecule in `rand100k.smi` and two in `rand50k.smi`.
These are excluded from paired comparisons and recorded separately, not treated
as zero matches. They are rejected from both original and standardized SMILES.
For example, `CHEMBL3924478` is rejected for a nitrogen with explicit valence 5.
The files may overlap; these samples are not assumed to be independent.

No molecule reached the common 1,000-match cap in either implementation.
The Python binding molecule-hit totals agree exactly with the preceding
`tsubstructure -g all -u -M nokekule -a` coverage counts on all four files.

### Largest residual differences

These are per-descriptor differences on standardized input, with the original
RDKit queries on the RDKit side:

| Descriptor | Differing counts in rand100k | Molecules with feature in either implementation | Differences among those molecules |
| --- | ---: | ---: | ---: |
| `fr_bicyclic` | 1018 | 56640 | 1.80% |
| `fr_Ar_N` | 193 | 63956 | 0.30% |
| `fr_aniline` | 124 | 47288 | 0.26% |
| `fr_amide` | 119 | 53604 | 0.22% |
| `fr_C_O` | 117 | 68316 | 0.17% |
| `fr_C_O_noCOO` | 117 | 64281 | 0.18% |
| `fr_Imine` | 90 | 2453 | 3.67% |
| `fr_Ndealkylation2` | 85 | 13539 | 0.63% |
| `fr_Ar_NH` | 81 | 14511 | 0.56% |
| `fr_Nhpyrrole` | 81 | 14511 | 0.56% |
| `fr_urea` | 67 | 5672 | 1.18% |
| `fr_amidine` | 64 | 2090 | 3.06% |

## Investigating matching discrepancies

Every same-query disagreement was checked on freshly parsed standardized SMILES,
using direct substructure searches as well as the batch descriptor calculation.
The diagnostic compares atom counts, formal charges, attached hydrogens,
aromaticity, bond types, and SSSR atom-ring membership. It also records example
embeddings. This was done for both the original and adapted query sets on all
four samples.

For the adapted-query comparison on `rand100k.smi`, the annotation screen gives:

| Annotation differences present | Descriptor-count disagreements |
| --- | ---: |
| Ring membership (in a query containing ring predicates) | 1,059 |
| Aromaticity and/or bond representation | 1,251 |
| Formal charge and/or attached hydrogen representation | 295 |

There was no observed disagreement with identical basic annotations, no change
in LillyMol counts on a SMILES round trip, and no discrepancy between RDKit's
batch fragment-count API and its direct SMARTS search. No clear matcher bug was
isolated by these checks.

This is a diagnostic screen, **not a proof** that every disagreement is caused
by the differing annotation: an unrelated property can differ elsewhere in the
same molecule. Representative embedding checks support the categories, and the
example table retains cases for closer investigation.

Some concrete cases:

* `CHEMBL1982767`, `O=C1C2C3C2CC1C3CC#N`: `fr_bicyclic` is 2 in LillyMol and
  0 in RDKit. The graph's ring membership counts differ, so `[R2][R2]` selects
  different bonds.
* `CHEMBL111466`, `N1(C2=C(NC=N2)C2=NCCN2C1=O)CCC`: `fr_amide` is 0 versus
  2. The relevant nitrogen/carbonyl ring atoms are aromatic in LillyMol but not
  in RDKit; uppercase `C(=O)N` is sensitive to that distinction.
* `CHEMBL329494`: `fr_lactone` is 1 versus 0. RDKit's query explicitly requires
  `R1` atoms, and the carbonyl/ester-ring atoms receive different ring counts.
* `CHEMBL79824`, `C1(C)(C)CCC=N1=O`: `fr_N_O` is 0 versus 1. RDKit rewrites the
  N-oxide representation; its original hydroxylamine query then matches a
  single N-O bond, while LillyMol retains the double-bonded N=O representation.

### The two intentional adaptations

The trivalent-N nitroso query removes 3,247 disagreements that arise when the
original nitroso SMARTS is used unchanged in both engines on `rand100k.smi`.
With the adapted query, its same-query comparison agrees everywhere. There are
still 15 differences versus RDKit's *original* nitroso descriptor. Those cases
have tetravalent nitrogen, e.g. `[N+](=O)(N...)N...`, which the adapted trivalent-N
definition intentionally excludes. `CHEMBL90081` is one example.

The neutral azide query agrees with RDKit's original azide descriptor throughout
`rand100k.smi`, including all 146 azide-containing molecules. Applying the
neutral-only query inside RDKit does not reproduce that count because RDKit
converts those azides to charge-separated forms during sanitization. This is
why a literal identical-SMARTS comparison alone is not sufficient.

## Ring-bond-count alternatives

A [follow-up experiment replacing R predicates with x predicates](ring_bond_predicates.md)
substantially reduces ring-dependent discrepancies. It also documents the
chemical definition changes, including ring-junction counts in cubane and
bridged systems. The ring-bond-count definitions are now the defaults, including
`fr_junctionbond` in place of `fr_bicyclic`. The comparison above remains a record
of the earlier catalog; use its saved query snapshot to reproduce it.

## Timings

Measurements were sequential, single-process searches on an Intel Core
 i7-8700K CPU, Linux x86-64. Molecules were memory-resident during searches.
LillyMol uses `TSubstructure.num_matches(list_of_molecules)`, a batch C++ search;
RDKit uses `CalcFragmentDescriptors(molecule)`, which evaluates its 85 original
patterns in C++ once per molecule. This uses the efficient public interfaces
rather than a Python loop over every molecule/query pair. NumPy result conversion
is included. Query setup, file I/O, result analysis, and report writing are
excluded from the search measurements.

The original/adapted distinction above applies to this practical timing comparison:
LillyMol evaluates the two adapted queries, RDKit the two original queries.
No general performance claim is inferred beyond this workload and machine.

| Sample | LillyMol search, seconds | RDKit search, seconds | Measurements |
| --- | ---: | ---: | --- |
| `rand100k.smi` | 20.176 | 42.343 | Median of 3 runs |
| `rand50k.smi` | 10.589 | 22.122 | One run |
| `rand10k.smi` | 2.097 | 4.390 | One run |
| `rand2k.smi` | 0.402 | 0.847 | One run |

The three 100k search runs ranged from 20.174 to 20.531 seconds for LillyMol,
and 42.298 to 43.061 seconds for RDKit. The median search ratio is 2.10x.

For 100k molecules, the separately measured preparation costs were:

| Phase | Seconds |
| --- | ---: |
| LillyMol SMILES parsing | 0.643 |
| LillyMol standardization (`-g all` equivalent) | 1.798 |
| RDKit original SMILES parsing, including sanitization | 11.685 |
| Writing standardized LillyMol SMILES for the controlled comparison | 0.551 |
| RDKit parsing/sanitizing those standardized SMILES | 11.693 |
| RDKit searching standardized input (one run) | 42.714 |

The standardization and SMILES-writing times are outside the search timings.
RDKit's original-input workflow does not perform LillyMol standardization.

## Reproduction

Use a Python environment matching the LillyMol bindings' ABI, with NumPy and
RDKit 2026.09.3 installed. The benchmark uses that RDKit version's C++ batch
fragment-descriptor API and original SMARTS introspection.

```shell
${LILLYMOL_HOME}/run_python.sh \
  ${LILLYMOL_HOME}/docs/Molecule_Tools/rdkit_fragment_descriptors/compare_bindings.py \
  --queries ${LILLYMOL_HOME}/data/queries/fragment_descriptors/queries_before_ring_bonds.smt \
  --out /tmp/fragment_comparison --repeats 3 rand100k.smi
```

The benchmark writes per-file JSON timings/statistics, compressed count matrices,
and all differing rows as TSV. It runs the standardized-input RDKit control once;
`--repeats` repeats the two principal search timings. Subsequent counts must
agree exactly across repeats.

To inspect same-query discrepancies:

```shell
${LILLYMOL_HOME}/run_python.sh \
  ${LILLYMOL_HOME}/docs/Molecule_Tools/rdkit_fragment_descriptors/diagnose_comparison.py \
  /tmp/fragment_comparison/rand100k.npz \
  --queries ${LILLYMOL_HOME}/data/queries/fragment_descriptors/queries_before_ring_bonds.smt \
  --mode original --out /tmp/fragment_comparison/original_diagnostics.json
```

Use `--mode adapted` to examine the adapted queries in both engines.
