# Kalgutkar/Soglia-derived bioactivation alerts

An exploratory collection of 35 queries transcribed from Table 5.1 of
[Przemyslaw Piechota's 2015 thesis](https://researchonline.ljmu.ac.uk/id/eprint/4554/3/158243_2015_Przemyslaw_Piechota_PhD.pdf),
printed pages 122–123. The table attributes the definitions to OCHEM and
Kalgutkar and Soglia, *Minimising the potential for metabolic activation in drug
discovery* (2005), [DOI 10.1517/17425255.1.1.91](https://doi.org/10.1517/17425255.1.1.91).
These are potential bioactivation alerts, not toxicity predictions or automatic
rejection rules. They are separate from the 25 Kalgutkar-derived DNA-binding alerts.

## Assessment and scope of further work

This collection is retained as an exploratory comparison, not adopted as a
LillyMol rejection filter. ChEMBL is treated here as a collection of broadly
acceptable medicinal chemistry compounds, rather than a negative-control set
of undesirable molecules. Flagging a substantial fraction of it makes a query
set unconvincing as a general rejection filter. High prevalence is not proof
that a query is wrong, but these results do not establish useful discrimination.

There is little value in pursuing every published rejection list. Comprehensive
debugging, rewriting or reconciliation of this collection is not a priority.
Further investigation should be limited to individual queries that either:

- identify genuinely problematic molecules or features missed by the existing
  Lilly Medchem Rules; or
- define an already recognised problematic feature more precisely, improving
  specificity without losing important cases.

Matching a molecule that no Lilly rule matches does not by itself demonstrate
a useful new alert. The matched feature and its chemical context need review.
The existing definitions, known defects and sample matches are preserved so
such targeted comparisons remain possible. No existing Lilly Medchem Rules
are changed.

## ChEMBL prevalence

The experiment used 100,000 molecules from `/home/ian/rand100k.smi`, processed
with `fileconv -g all -f large`. All records were retained. Explicit hydrogens
were added for these queries because several definitions require hydrogen
atoms as matched substituents. The source/sample hashes and exact changes are
recorded in `provenance.json` and `adaptations.tsv`.

At least one query matched **46,509 molecules (46.509%)**. Of those, 14,204
matched no query in the active Lilly Medchem rejection/demerit lists, and 9,950
matched neither those lists nor QED alerts. These are query-presence comparisons,
not results from the full Medchem Rules pipeline or evidence of toxicity.

A separate run of the full Lilly Medchem Rules pipeline on the same random
100,000-molecule set, reported by Ian Watson, found that **71% passed**
(approximately 29% were rejected). This is substantially more permissive than
treating every individual alert match as a rejection. In particular, the 54,310
molecules matching at least one active Lilly query in our comparison must not
be interpreted as 54,310 Medchem Rules rejections: a demerit query can match
without the accumulated score reaching the rejection threshold.

The two most prevalent definitions are anilines/anilides and carboxylic acids.
Omitting both reduces the number flagged by the remaining queries to 29,605;
omitting the five most prevalent definitions reduces it to 18,440. This shows
that common functional groups account for much of the broad coverage, without
establishing that the remaining queries are useful rejection criteria.

Each count below is the number of molecules with at least one match, not the
number of embeddings. Queries are sorted by decreasing prevalence. A molecule
can match several queries, so counts must not be added.

| ID | Alert | Molecules matched | Percentage of 100,000 |
| --- | --- | ---: | ---: |
| 1 | Anilines/anilides | 15,887 | 15.887% |
| 34 | Carboxylic acids | 8,388 | 8.388% |
| 32 | Michael acceptors | 5,205 | 5.205% |
| 24 | Thiophenes | 5,075 | 5.075% |
| 23 | Furans | 3,716 | 3.716% |
| 33 | Alkylhalides, including fluorides | 3,241 | 3.241% |
| 3 | Aromatic nitro groups | 3,060 | 3.060% |
| 19 | Ortho/para alkylphenols | 2,573 | 2.573% |
| 35 | Fluoroethyl ethers/amines | 1,994 | 1.994% |
| 22 | “3-Methylene indoles” (includes ordinary 3-ethylindoles) | 1,543 | 1.543% |
| 31 | Alkynes | 1,497 | 1.497% |
| 5 | Benzylamines | 1,465 | 1.465% |
| 30 | Heterocycles with C-2 leaving groups | 1,258 | 1.258% |
| 13 | Thioureas | 1,161 | 1.161% |
| 29 | 2-/4-Halopyridines (repaired para alternative) | 854 | 0.854% |
| 18 | Ortho/para quinones | 637 | 0.637% |
| 17 | Catechols/hydroquinones | 611 | 0.611% |
| 2 | Hydrazines/hydrazides | 553 | 0.553% |
| 25 | Thiazoles/2-amino derivatives | 440 | 0.440% |
| 7 | Cyclopropylamines | 279 | 0.279% |
| 15 | Thiols | 216 | 0.216% |
| 16 | Disulfides | 139 | 0.139% |
| 12 | Thioamides | 119 | 0.119% |
| 14 | Sulfonylureas | 80 | 0.080% |
| 11 | Hydantoins | 78 | 0.078% |
| 20 | Quinone methides | 36 | 0.036% |
| 10 | Formamides | 33 | 0.033% |
| 9 | N-substituted arylpiperidinols | 32 | 0.032% |
| 26 | Thiazolidinediones | 31 | 0.031% |
| 8 | N-substituted aryl tetrahydropyridines | 26 | 0.026% |
| 27 | Hydrocarbon-only arenes | 11 | 0.011% |
| 4 | Dibenzazepines | 2 | 0.002% |
| 6 | “Propargyl amines” (query matches ynamines) | 2 | 0.002% |
| 28 | C/H/Br-only bromoarenes | 2 | 0.002% |
| 21 | Hydroxylated benzodioxolanes | 0 | 0.000% |

Alert 29 uses the documented repair of the para-halopyridine alternative;
the published version matched 702 molecules rather than 854. Other labels may
also overstate or misdescribe the actual query scope, as noted above and in the
[detailed evaluation](../../../docs/Molecule_Tools/kalgutkar_alerts.md).

See `coverage.tsv` for per-query overlap with existing alerts and
`sample_matches.smi` for examples to inspect. The evaluation describes the
chemical controls, known definition problems and how to reproduce the searches.

## Search

Run from the LillyMol root:

```shell
tsubstructure -g all -l -M imp2exp -x 1 \
  -q S:data/queries/kalgutkar/queries.smt -a input.smi > alerts.txt
```

**`-M imp2exp` is required.** Several definitions explicitly match hydrogen atoms
as substituents. An implicit hydrogen will not satisfy a query atom `[#1]`.
Hydrogens are expanded after chemical standardisation. Nitro groups in LillyMol's
neutral `N(=O)=O` representation are already accepted by the supplied query.
The `-a` output contains embedding counts; treat any positive value as presence.
The whole-molecule composite queries can return counts greater than one despite
`-x 1`, because their hit constraints take precedence over that limit.

To write matching molecules instead, replace `-a` with `-m hits`.
Those molecules will have explicit hydrogens. `-l` chooses the largest fragment;
this matters for the whole-molecule element restrictions in queries 27 and 28.

## Files and changes

- `source_queries.tsv`: original table names and SMARTS, with PDF line wrapping
  removed. Contains the original malformed/ambiguous definitions, not a runnable
  SMARTS file.
- `queries.smt`: working LillyMol queries. IDs retain the table's numbering.
- `adaptations.tsv`: every change from the source definitions.
- `coverage.tsv`: results on 100,000 molecules, including runs without hydrogen
  expansion and with the original alert 29 definition.
- `sample_matches.smi`: up to three compact examples per alert from that sample,
  plus up to three matching neither the active Lilly rules nor QED alerts.
  Labels distinguish `all` and `no_mcr_or_qed`; duplicate structures across
  categories are intentional. These are actual sample molecules, not synthetic
  positive controls.
- `provenance.json`: source and sample hashes and acquisition information.

Only four query definitions change: alert 16 loses an unmatched closing
parenthesis; 27 and 28 translate whole-molecule NOT/AND conditions into LillyMol
composites; 29 repairs a seven-membered second alternative to para-halopyridine.
The last correction is an interpretation of the name, not independently verified
against OCHEM's current database. All other questionable definitions remain as
published. See the [evaluation](../../../docs/Molecule_Tools/kalgutkar_alerts.md).

The original authors and source retain their rights. No explicit licence for
redistributing the SMARTS table was identified; these third-party definitions
are not asserted to be covered by LillyMol's Apache licence.
