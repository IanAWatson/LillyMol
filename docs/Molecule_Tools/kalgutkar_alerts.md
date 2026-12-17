# Evaluating Kalgutkar-derived bioactivation alerts

The [35-query collection](../../data/queries/kalgutkar/README.md) runs in LillyMol
and adds substantial coverage beyond the active Lilly Medchem Rules. Several
published definitions have narrow scopes or misleading names, so this should
remain an exploratory alert set rather than become a default rejection filter.

## Source and preparation

Definitions come from Table 5.1 of
[Piechota's 2015 thesis](https://researchonline.ljmu.ac.uk/id/eprint/4554/3/158243_2015_Przemyslaw_Piechota_PhD.pdf),
which attributes the SMARTS to OCHEM and
[Kalgutkar and Soglia (2005)](https://pubmed.ncbi.nlm.nih.gov/16922655/).
They are implementations derived from the review, not an author-supplied,
validated LillyMol query set. OCHEM's [article record](https://solub.ochem.eu/article/profile.do?id=10260&render-mode=popup)
identifies 35 associated alerts. This collection is distinct from the 25-alert
DNA-binding subset also described as Kalgutkar alerts.

The original table is retained as TSV. A working SMARTS file fixes an unmatched
parenthesis in 16, translates whole-molecule conditions in 27/28, and repairs the
second alternative in 29 to a six-membered para-halopyridine. The latter is
explicitly an inferred correction. No other chemistry is silently changed.

## Experiment

On 17 December 2026, `/home/ian/rand100k.smi` was processed with
`fileconv -g all -f large`. All 100,000 records were retained. Standardisation
changed 4,570 molecules. Queries were searched with `tsubstructure`, with at most
one embedding requested and counts reduced to presence/absence. Explicit
hydrogens were added **for the Kalgutkar queries only**, because many of their
substituent atoms are `[#1]` alternatives. The Lilly and QED searches use the
ordinary hydrogen representation expected by those sets.

The comparison uses all 299 active entries from `LillyMedchemRules/reject1`,
`reject2` and `demerits`, and all 114 current QED unwanted-group queries. Every
query is tested on every molecule: it does not stop after an earlier rejection.
Aromaticity is LillyMol Daylight-style perception, with the usual Kekule bond
matching behaviour. This is a comparison of query matches, **not the complete
Lilly Medchem Rules pipeline**: atom-count filters, first-pass checks, charge
assignment, accumulated demerits and rejection thresholds are not applied.

| Measure | Molecules |
| --- | ---: |
| Any Kalgutkar alert | 46,509 |
| Any active Lilly query | 54,310 |
| Any QED alert | 47,517 |
| Kalgutkar alert, no active Lilly query | 14,204 |
| Kalgutkar alert, neither Lilly nor QED query | 9,950 |

A separate run of the full Lilly Medchem Rules pipeline on the same random
100,000-molecule set, reported by Ian Watson, found that **71% passed**
(approximately 29% were rejected). This is substantially more permissive than
treating every individual alert match as a rejection. In particular, the 54,310
molecules matching at least one active Lilly query in our comparison must not
be interpreted as 54,310 Medchem Rules rejections: a demerit query can match
without the accumulated score reaching the rejection threshold.

These additional matches are not necessarily undesirable molecules. Carboxylic
acids, benzylamines and thiophenes illustrate how this set flags potential
metabolic pathways in otherwise useful chemical matter.

## Which alerts are already covered?

There are two different comparisons:

1. A molecule matches **some** existing alert, possibly on an unrelated group.
2. A chemically related existing alert recognises the group under discussion.

The table reports both. The related-rule families are manually identified from
query definitions; their counts are molecular co-occurrence, not an atom-level
proof of containment. A zero means no corresponding family was selected for
this review, not proof that no such rule exists anywhere in LillyMol. Queries on
disk but absent from the active lists are not included. Complete filenames and
counts are in [coverage.tsv](../../data/queries/kalgutkar/coverage.tsv).

| ID | Published alert | Matches | Related Lilly family | Related-family matches | Any Lilly alert | Neither Lilly nor QED |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| 1 | anilines anilides | 15,887 | `aniline_h_ewd`, `aniline_h_newd`, `aniline_no_h_ewd`, `aniline_no_h_newd`, `aniline_acyl_ewd`, `aniline_acyl_newd` | 10,842 | 13,173 | 2,026 |
| 2 | hydrazine hydrazides | 553 | `hydrazide_acyclic`, `hydrazide_cyclic`, `diacylhydrazide` | 438 | 532 | 4 |
| 3 | nitrobenzenes | 3,060 | `nitro` | 3,060 | 3,060 | 0 |
| 4 | dibenzazepines | 2 | No family selected | 0 | 0 | 1 |
| 5 | benzylamines | 1,465 | No family selected | 0 | 581 | 615 |
| 6 | propargyl amines | 2 | `acetylene_heteroatom` | 2 | 2 | 0 |
| 7 | cyclopropyl amines | 279 | No family selected | 0 | 88 | 168 |
| 8 | n substituted 4 aryl 1 2 3 6 tetrahydropyridines | 26 | No family selected | 0 | 7 | 17 |
| 9 | n substituted 4 arylpiperidin 4 ol | 32 | No family selected | 0 | 7 | 18 |
| 10 | formamides | 33 | `formylated` | 33 | 33 | 0 |
| 11 | hydantoins glycolylurea | 78 | No family selected | 0 | 40 | 0 |
| 12 | thioamides | 119 | No family selected | 0 | 60 | 0 |
| 13 | thioureas | 1,161 | `thiourea_unsubstituted`, `thiourea_diaryl` | 153 | 774 | 0 |
| 14 | sylfonylureas | 80 | `sulfonyl_urea` | 80 | 80 | 0 |
| 15 | thiols | 216 | `thiol` | 216 | 216 | 0 |
| 16 | disulfides | 139 | `ss` | 139 | 139 | 0 |
| 17 | ortho or parahydroquinones | 611 | `catechol`, `catechol_1-4`, `polyphenol` | 611 | 611 | 0 |
| 18 | ortho or paraquinones | 637 | `quinone_para`, `divinyl_carbonyl` | 583 | 637 | 0 |
| 19 | ortho or paraalkylphenols | 2,573 | No family selected | 0 | 1,571 | 644 |
| 20 | quinone methide | 36 | `quinone_methide` | 5 | 33 | 3 |
| 21 | benzo dioxolanes | 0 | No family selected | 0 | 0 | 0 |
| 22 | 3 methylene indoles | 1,543 | No family selected | 0 | 715 | 581 |
| 23 | furans | 3,716 | `furan` | 3,716 | 3,716 | 0 |
| 24 | thiophenes | 5,075 | `thiophene_furan_nh`, `thiophene_furan_n_acyl` | 256 | 2,593 | 2,056 |
| 25 | thiazoles and 2 amino derivatives | 440 | No family selected | 0 | 124 | 283 |
| 26 | thiazolidinediones | 31 | `thioester_cyclic` | 31 | 31 | 0 |
| 27 | arenes | 11 | No family selected | 0 | 2 | 4 |
| 28 | bromoarenes | 2 | `bromine` | 2 | 2 | 0 |
| 29 | 2 or 4 halopyridines | 854 | `2-halogen_heterocycle`, `halo_next_to_aryl_n_w_ewg` | 690 | 768 | 72 |
| 30 | heterocycles with c 2 lg | 1,258 | `2-halogen_heterocycle`, `halo_next_to_aryl_n_w_ewg`, `triflate` | 1,112 | 1,189 | 55 |
| 31 | alkynes | 1,497 | `acetylene`, `enyne`, `alkyne_michael`, `acetylene_heteroatom` | 1,492 | 1,495 | 0 |
| 32 | michael acceptors | 5,205 | `michael_rejected`, `michael_demerited` | 2,642 | 4,678 | 174 |
| 33 | alkylhalides | 3,241 | `alkyl_iodide`, `halomethyl_ketone`, `alkyl_fluoride_activated` | 127 | 1,570 | 1,030 |
| 34 | carboxylic acids | 8,388 | No family selected | 0 | 4,068 | 3,101 |
| 35 | fluoroethyl ethers and amines | 1,994 | `activated_fluoro_methyl`, `alkyl_fluoride_activated` | 10 | 743 | 741 |

The nitro (3), thiol (15) and furan (23) queries give **identical molecule sets**
to Lilly `nitro.qry`, `thiol.qry` and `furan.qry` in this sample. That is empirical
agreement, not proof of equivalence for all possible molecules. Formamides,
sulfonylureas, disulfides and hydroquinones are contained in corresponding Lilly
families here. The thiazolidinediones are all covered by the cyclic thioester
rule. Broad thiophene coverage is different: Lilly's two directly related
furan/thiophene nitrogen-substituent queries cover only 256 of the 5,075 matches;
other Lilly rules raise whole-molecule coverage to 2,593.

Many QED matches also have straightforward explanations: its thiocarbonyl
queries cover the tested thioamides/thioureas, and its hydantoin query covers all
78 Kalgutkar hydantoin matches. These do not imply the same severity or intent.

## Do the matches make chemical sense?

The regression controls contain 68 small molecules, with a positive and a
negative for every alert. An independent check using RDKit 2026.09.2 agrees
with LillyMol on all 2,380 presence/absence combinations (68 molecules × 35
queries). RDKit's normal SMILES cleanup and hydrogen addition were applied;
the two composite queries were evaluated as whole-molecule element restrictions
plus ring searches. This does not establish agreement across the 100,000-molecule
sample. Actual sample examples are in
[sample_matches.smi](../../data/queries/kalgutkar/sample_matches.smi), ready for
`contrib/bin/smiles_browser.sh`. Search and control results are reproducible
without RDKit. Important findings are:

- **Hydrogen expansion is essential.** Anilines/anilides rise from 3,041 matches
  without it to 15,887 with it. The two arylpiperidine/tetrahydropyridine alerts
  otherwise have no matches, because every phenyl substituent is represented
  by an explicit atom, including hydrogen.
- **6, “Propargyl amines”:** the query puts nitrogen directly on an sp carbon.
  `CC#CN(C)C` matches; actual propargylamine `C#CCN(C)C` does not. Its two sample
  matches are consistent with the query, but the name is misleading. We have
  not inserted the missing methylene by assumption.
- **22, “3-Methylene indoles”:** `CCc1cn(C)c2ccccc12` matches, whereas the tested
  exocyclic-methylene indoline does not. The query describes a saturated
  3-position methylene substituent on an aromatic indole, rather than an
  exocyclic double bond. Its 1,543 matches should be interpreted accordingly.
- **21, “Benzo-dioxolanes”:** requires a hydroxylated methylenedioxy carbon.
  `OC1Oc2ccccc2O1` is positive, ordinary methylenedioxybenzene is negative.
  No sample molecule matches, but the synthetic positive does.
- **29, halopyridines:** the published second branch has seven ring atoms.
  Replacing it with the para six-membered branch raises matches from 702 to
  854. Ortho and para controls match; meta does not. The source spelling is
  retained in the TSV and tested separately by the audit script.
- **30, heterocycles with a C-2 leaving group:** `[CF3]` is not a SMARTS
  representation of a trifluoromethyl group. The pyridyl sulfate control matches,
  but the pyridyl triflate control does not. A future revision could use
  `C(F)(F)F`, with an explicit change of definition.
- **15, thiols:** the carbon-side exclusion does not exclude the thioacid
  control when hydrogens are explicit: the S–H bond satisfies the `[#1]`
  alternative without testing the carbon neighbour. This matches RDKit's
  interpretation too; it is a definition issue rather than a LillyMol failure.
- **2, hydrazines:** requires an H on each nitrogen, so `CNNC` matches but
  `CNN(C)C` and unsubstituted `NN` do not. This is narrower than its title.
- **3, nitrobenzenes:** starts with `a`, so nitropyridine also matches.
- **27/28, arenes/bromoarenes:** the element restriction applies to the whole
  retained molecule. Benzene/toluene pass 27, bromobenzene passes 28, but
  aniline and bromophenol fail. These are not generic aromatic-ring alerts.
- **33, alkylhalides:** also flags fluoroalkyl groups. Among the new examples
  are ordinary fluorinated saturated rings; these should not automatically
  be treated as reactive alkylating agents.
- **35, fluoroethyl ethers/amines:** the pattern also admits ring-constrained
  and more heavily fluorinated environments. A fluorinated sugar and a
  CF3-bearing hydroxy heterocycle occur among the examples.

The original 2005 authors explicitly distinguish bioactivation potential from a
reason to discard compounds. These results support using the collection for
annotation and exploration, with precise names and documented definitions,
rather than wholesale addition to rejection rules.

## Reproduce

Build optimised `fileconv` and `tsubstructure`, then from the repository root:

```shell
python3 src/test/kalgutkar_alerts/audit.py \
  --input /home/ian/rand100k.smi \
  --bindir src/bazel-bin/Molecule_Tools \
  --output /tmp/kalgutkar-audit
```

The output directory must be new. The audit retains standardised input, query
matrices, source-compatible and implicit-hydrogen runs, logs, per-query coverage,
and hashes of the input, executables and query definitions. It uses only Python's
standard library. The committed sample hash is in
[provenance.json](../../data/queries/kalgutkar/provenance.json).

Run the small chemical controls with:

```shell
ruby src/test/run_all_test.rb -bindir "$PWD/src/bazel-bin/Molecule_Tools" kalgutkar_alerts
```

No existing Medchem Rule, rejection list or demerit weight is changed by this work.
