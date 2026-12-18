# SMARTReact: initial review

Source: https://github.com/MolecularAI/smartreact
Pinned commit: `a87275ab83f7d0726d1c0756369ea99dcb84b71b`.
The complete source snapshot was reviewed under `/tmp/smartreact_review/upstream/`.
Compressed reference definitions are included in `source/`; [README.md](README.md)
describes the four native representatives subsequently implemented.

## Inventory

- 37 named families, despite the README saying 36.
- 9,770 template rows, with 9,230 distinct reaction SMARTS strings.
- 420 distinct reactant SMARTS across those templates.
- 406 functional-group keys: 73 top-level groups and 227 intermediate groups.
- Apache 2.0 licence. Template design is attributed to Thierry Kogej; package
  and code to Fabian Krueger. See unchanged [AUTHORS.md](AUTHORS.md) and [LICENSE](LICENSE).

Many rows are combinations of substrate classes and leaving groups. Exact
SMARTS duplicates can still have different category requirements, so string
identity alone does not establish that rows are redundant.

[Per-family inventory](inventory.tsv) and [JSON inventory](inventory.json).
Family relationships to existing LillyMol resources are qualitative comparisons,
not measured equivalence of matches or products.

## Audit

Using RDKit 2026.09.2:

- All 9,770 reaction templates and all 406 key patterns parsed.
- All source examples had parseable reactants/products and matched their stated
  functional-group key requirements.
- The supplied product was reproduced in **9,764 of 9,770 examples**. This tests
  inclusion of the supplied example, not equality to a complete expected product
  set: source examples provide a single product.
- The six mismatches (3118-3121, 7833-7834) are charge changes on an **untouched
  azide** in the example product. Generated products retain `[N-]`; the example
  has `[N]` at that position instead. This does not indicate a missing ring-forming
  reaction in those cases.
- Four Ullmann examples (9635, 9638, 9767, 9770) also generated six product
  outcomes rejected by explicit RDKit sanitisation. Each still generated at
  least one valid outcome, including its supplied product.

All 420 distinct reactant queries and 406 key SMARTS also parsed in the installed
LillyMol Python bindings. Parsing success does not establish matching equivalence;
no large molecular search comparison was performed.

Full results: [source_audit.json](source_audit.json), including the LillyMol parser results.
The original full-audit scripts remain under `/tmp/smartreact_review/`.
The distributed [audit_rdkit.py](audit_rdkit.py) checks the selected native examples.

## Issues to resolve before conversion

1. **Product validation.** `_collect_products` serialises reaction products with
   `MolToSmiles` without first calling `SanitizeMol`. Successful serialisation
   is not proof of a valid structure. The audit above applies explicit
   sanitisation. Native LillyMol tests should check valence and product identity.
2. **Triflate anchoring.** Some Ullmann templates query a leaving O followed by
   a mapped wildcard. Triflate O has both an aryl-carbon and a sulfonyl-sulfur
   neighbour. The wildcard can therefore map to sulfur even though a recursive
   condition elsewhere requires a carbon neighbour. This yields unintended
   C-S products in a family intended to make C-C bonds. Some example products
   reflect this behaviour. The reaction-centre neighbour needs an explicit
   carbon constraint; preserving the source output blindly would preserve the
   error.
3. **Borylation atom identity.** Template 7832 has `[B:2]` on the reactant side
   and `[#6:2]` on the product side, turning mapped boron into carbon. The
   supplied example reproduces this, so passing an example test does not resolve
   whether it describes the intended borylation chemistry.
4. **Imidazole connectivity.** The alpha-haloketone/amidine family attaches the
   ketone substituent to ring nitrogen, while deleting/recreating the ketone
   carbons. That needs independent chemical review, rather than acceptance
   because the supplied example agrees.

These are review findings, not changes to the upstream project.

## Screening semantics

`keys.txt` is integral to the system. Molecules are classified by Level 3 key
names. Candidate reaction rows are selected by pairs of those keys, considering
both reactant orientations. The keys are molecule-level classifications, not
positions tied directly to a particular reaction embedding. The source reaction
SMARTS then determines the atoms that react.

A native translation should preserve or explicitly revise that screening
behaviour, rather than importing only product bond changes. Chirality also needs
care: Williamson and Mitsunobu invert the reacting centre; radical couplings
remove its specified configuration while retaining unrelated stereocentres.
The source changelog documents recent fixes in these areas.

## Best next candidates

This review recommended starting with **deoxygenative coupling** (120 rows) and **cross-electrophile
coupling** (196). They add useful precursor pairings to the imported collections.
Four native representatives of these families are now included; their scope and
stereochemical behaviour are documented in [README.md](README.md).

Then consider **C-C decarboxylative coupling** (220 rows), after reviewing the
ester/activation scope, and **SN2 N-heterocycle alkylation** (16). The 176 in-situ
Negishi rows substantially overlap cross-electrophile coupling; the upstream
changelog explicitly notes shared products under different reaction names.

Much of the remaining catalogue belongs to reaction families already represented
in Hartenfeller, AutoClickChem or the SAVI inventory, though substrate scope can
differ. The functional-group hierarchy is also a potentially useful independent
resource. No changes to MedchemWizard defaults are suggested.

## Original local full-audit commands

```shell
/home/ian/venv_3.15/bin/python3 /tmp/smartreact_review/audit_examples.py
PYTHONPATH="$LILLYMOL_HOME/src/bazel-bin/nanobind" \
  /home/ian/venv_3.15/bin/python3 /tmp/smartreact_review/check_lillymol_queries.py
```
