# Representative SMARTReact reactions

Four native LillyMol reactions cover representative **deoxygenative** and
**cross-electrophile C-C couplings**. They consolidate selected SMARTReact
substrate variants rather than reproducing thousands of near-duplicate files.
Each takes two input molecule files; no third reagent file is needed.

For example, couple bromobenzene and ethanol to form ethylbenzene:

```shell
printf 'Brc1ccccc1 bromobenzene\n' > phenyl_bromides.smi
printf 'CCO ethanol\n' > alcohols.smi
trxn -P "$LILLYMOL_HOME/data/smartreact/native/01_deoxygenative_phenyl_bromide_alcohol.textproto" \
  -m each -M all -z i -V NONE -o usmi -S products phenyl_bromides.smi alcohols.smi
```

These files describe **net graph transformations**, not experimental protocols.
Catalysts, activation and reaction conditions are implicit. They are optional
synthesis resources, separate from MedchemWizard's default catalogue.

## Native files and input order

| ID | Reaction | First input (scaffold) | Second input (sidechain) | Representative source IDs |
|---|---|---|---|---|
| 01 | [Deoxygenative coupling](native/01_deoxygenative_phenyl_bromide_alcohol.textproto) | Phenyl bromide | Aliphatic primary/secondary alcohol | 3358, 3360, 3361 |
| 02 | [Alkyl/alkyl cross-electrophile](native/02_cross_electrophile_alkyl_bromides.textproto) | Alkyl bromide | Alkyl bromide | 2750 |
| 03 | [Alkyl/phenyl cross-electrophile](native/03_cross_electrophile_alkyl_phenyl_bromides.textproto) | Alkyl bromide | Phenyl bromide | 2752 |
| 04 | [Phenyl/phenyl cross-electrophile](native/04_cross_electrophile_phenyl_bromides.textproto) | Phenyl bromide | Phenyl bromide | 2780 |

The [REACTIONS](REACTIONS) manifest lists these four files. Each file is used
individually with `trxn`; it is not a one-input MedchemWizard reaction list.
[native_index.json](native_index.json) records the source correspondence.
[examples.json](examples.json) provides reactants and expected product sets.

`-m each -M all` enumerates alternative reactive sites independently. No recursive
product generation is requested. Symmetry can produce duplicate output rows;
use your preferred deduplication step. The [trxn guide](../../docs/Molecule_Tools/trxn.md)
describes match and output controls. Input roles are fixed as shown above, unlike
the upstream enumerator, which tries both molecule orders automatically.

## Deliberate scope

- **Bromides only.** Chlorides, iodides, triflates and other leaving groups are
  outside these representatives. Iodine/chlorine elsewhere in the molecule is
  retained; these files do not impose SAVI's competing-halogen exclusions.
- **Phenyl means an isolated benzene ring.** Every atom in that ring must be
  aromatic carbon in exactly one SSSR ring. Heteroarenes and fused aromatic
  systems are excluded. Other substituents and rings connected by non-ring bonds
  are allowed. This is an explicit representative scope, not full upstream
  coverage of all aromatic categories.
- **Alkyl coupling carbon is sp3.** Vinyl, alkynyl and acyl bromides are rejected.
  The source exclusion of `Br-[CD2]-[CD3]=[O,S]` is retained. This excludes primary
  alpha-halo carbonyl/thiocarbonyl motifs; it is not a blanket rejection of every
  carbonyl-adjacent halide.
- **Alcohol coupling carbon is sp3 with one to three heavy-atom neighbours.**
  Cyclic secondary alcohols and methanol are included. A directly bonded aromatic
  neighbour is excluded, so benzylic alcohols are not included. Phenols, enols,
  carboxylic acids and tertiary alcohols do not match. Other non-aromatic
  neighbours retain the source classes' broad scope.

The phenyl query uses `[Br]-[/IWfss1/IWrh0cr6]`: `/IWfss1` requires a fused
system of one ring, `/IWrh0` requires zero ring heteroatoms, and `r6` retains the
six-membered-ring requirement. Alcohol and alkyl exclusions use
`matched_atom_must_be`. Each embedding contains only two atoms: position 0 is the
leaving Br/O, position 1 is the coupling carbon. Atom-map labels aid reading;
directives refer to those embedding positions.

The compact phenyl query was compared with the original explicit six-carbon
ring condition on `/home/ian/rand100k.smi`. Both matched 2,276 of 100,000 molecules
with 2,534 embeddings, with no per-molecule count differences. Omitting `r6`
added CHEMBL1743750, whose matching atom is in a seven-membered tropone ring.
Regression controls also exclude an aromatic five-membered carbon ring.

The upstream system also screens pairs using molecule-level functional-group
keys. The native files express their selected reacting-site classes directly;
they are not a generic replacement for all upstream key-pair screening. Several
source variants are consolidated into reaction 01. No claim of equivalent
coverage of all 316 source rows in these two families is made.

## Stereochemistry

The reacting sp3 carbon loses its specified configuration, representing the
source radical-coupling model. In reaction 02 this applies to both coupling
carbons. Other chiral centres are retained. Source left-hand `@` markers are
therefore replaced by explicit native `remove_chirality` directives, not query
requirements that the starting carbon be chiral.

Products have **unspecified** configuration at those centres. The files do not
enumerate both configurations or predict enantiomeric ratios. No new chiral
centres are assigned. Phenyl/phenyl coupling does not clear unrelated chirality.

## Source inventory and validation

The pinned snapshot contains **37 named families, 9,770 rows, 9,230 distinct
reaction SMARTS and 406 screening keys**. The [inventory](inventory.tsv) records
family counts, relationships to existing LillyMol collections and conversion
priorities. Relationships are qualitative, not measured product equivalence.
The remaining families are reference material, not runnable native adaptations.

See [SOURCE_REVIEW.md](SOURCE_REVIEW.md) for the initial audit and source issues.
Of the 9,770 supplied examples, 9,764 reproduced their expected product with
RDKit 2026.09.2; six differed in the charge on an untouched azide. Some Ullmann
triflate anchors and the borylation atom mapping require review. They are not
used by these four native reactions. [source_audit.json](source_audit.json)
records the full audit summary and problematic examples.

Native regression tests compare complete product sets against 20 examples,
including six upstream examples, both enantiomers of a reacting alcohol,
retention of adjacent/unrelated chiral centres, removal of configuration from
both alkyl partners, and alternative reactive sites. Negative controls cover
leaving groups, aromatic scope and alcohol/halide restrictions. The selected
source SMARTS and category rules independently reproduce all 20 examples with
RDKit; the recorded result is [rdkit_examples.json](rdkit_examples.json).

From `src`, with optimised `trxn`, `tsubstructure` and `fileconv` executables:

```shell
ruby test/run_all_test.rb -bindir "$PWD/bazel-bin/Molecule_Tools" smartreact_reactions
```

No RDKit dependency is needed for the native reactions or regression suite.
To repeat the optional source comparison with an interpreter containing RDKit:

```shell
python "$LILLYMOL_HOME/data/smartreact/audit_rdkit.py" --output /tmp/smartreact_audit.json
```

Compressed source definitions are for reference only and need not be expanded
at installation. See [NOTICE.md](NOTICE.md) for the pinned source and licence.
