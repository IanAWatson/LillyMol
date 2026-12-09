# RDKit SMARTS fragment descriptors

This catalog contains 85 LillyMol fragment queries derived from the `fr_*`
descriptors in RDKit 2026.09.3. Definitions were extracted from its distributed
`Data/FragmentDescriptors.csv`, then adapted for LillyMol standardization and
ring connectivity. Each descriptor is a count of unique SMARTS embeddings.

* [Tab-separated inventory: names, descriptions and SMARTS](../../data/queries/fragment_descriptors/descriptors.tsv)
* [LillyMol-adapted patterns in SMARTS-file form](../../data/queries/fragment_descriptors/queries.smt)
* [RDKit source definitions](https://github.com/rdkit/rdkit/blob/master/Data/FragmentDescriptors.csv)
* [RDKit fragment counting implementation](https://github.com/rdkit/rdkit/blob/master/rdkit/Chem/Fragments.py)
* [License for the reference patterns](../../data/queries/fragment_descriptors/LICENSE.txt)

Python descriptor names normalize `=` and `-` to `_`. For example, the source
entry `fr_C=O` is exposed as `fr_C_O`; the inventory uses the Python names.
Descriptions and patterns below follow RDKit's definitions with the nitroso,
azide, and ring-bond-count adaptations described below. They retain names
such as `fr_piperdine` and `fr_lactam` (the latter specifically targets a
four-membered beta-lactam ring).

## Default ring-connectivity definitions

Ring-membership `R1` predicates now use `x2` in lactone, benzodiazepine,
cyclic N-dealkylation, and `fr_HOCCN` queries. The benzodiazepine ring-junction
atoms use `x3`. These specify the number of incident ring bonds rather than
membership in a particular SSSR basis. `R0` is retained for acyclic atoms.

`fr_junctionbond` replaces the old `fr_bicyclic` column with `[x3]~[x3]`:
count any bond between atoms that each have three ring bonds. This includes
non-ring links between such atoms. It counts 12 for cubane and zero for
norbornane, and is not a count of bicyclic systems or shared fusion bonds.

[Definition changes and comparison results](rdkit_fragment_descriptors/ring_bond_predicates.md).
The [RDKit name map](../../data/queries/fragment_descriptors/rdkit_name_map.tsv) associates
`fr_junctionbond` with its source descriptor for comparison purposes; it does
not assert that their definitions are equivalent. The original RDKit snapshot
and the query set used for the earlier comparison are retained separately.

## Producing query-count descriptors

The queries are distributed in `data/queries/fragment_descriptors`.
Use the shell wrapper in `contrib/bin`:

```shell
fragment_descriptors.sh molecules.smi > fragments.w
```

Add `contrib/bin` to `PATH`, or invoke
`${LILLYMOL_HOME}/contrib/bin/fragment_descriptors.sh` directly. The wrapper
uses the installed `bin/$(uname)/tsubstructure`, infers `LILLYMOL_HOME` if needed,
and passes all additional arguments unchanged:

```shell
fragment_descriptors.sh -l molecules.smi > fragments.w
fragment_descriptors.sh -i sdf molecules.sdf > fragments.w
cat molecules.smi | fragment_descriptors.sh - > fragments.w
fragment_descriptors.sh --help
```

The catalog is also available through [make_descriptors](make_descriptors.md#fr):

```shell
make_descriptors.sh -fr molecules.smi > fragments.w
make_descriptors.sh -w -fr -j 2 molecules.smi > combined.w
```

Its defaults expand to:

```shell
tsubstructure -g all -u -M nokekule -a \
  -q S:${LILLYMOL_HOME}/data/queries/fragment_descriptors/queries.smt \
  molecules.smi > fragments.w
```

Additional `-s` or `-q` arguments add queries to the default set. For a custom
subset that replaces the distributed set, invoke `tsubstructure` directly with
an edited query file.

`-g all` applies LillyMol chemical standardization before matching.
`-a` writes one column per named query, including zeros. `-u` avoids counting
query automorphisms as separate occurrences. It still allows distinct,
overlapping occurrences. `-M nokekule` prevents explicitly single query bonds
from matching Kekule single bonds within aromatic rings, for a closer comparison
with RDKit. It is not a guarantee of identical aromaticity or ring perception.
Do not stop at the first matching query when computing this descriptor table.

For a LillyMol-native set, separate named textproto query files and a `queries`
manifest would make subsets easy to maintain. Environments and other query
features could replace the more complex recursive SMARTS. Curated queries should
retain the intended chemical definition rather than inheriting every incidental
property of these reference patterns.

## Interpretation and comparison

The initial comparison below used the original RDKit patterns before the
LillyMol adaptations and ring-bond-count defaults. All 85 patterns parsed in LillyMol. With unique embeddings and `nokekule`, a
comparison on the first 1,000 molecules in a local random ChEMBL sample gave
77 differing counts out of 85,000 molecule/descriptor comparisons. No chemical
standardization was applied during the comparison; the sample already contained
LillyMol-standardized representations, while RDKit sanitizes on SMILES input.

* `fr_nitroso` accounted for 39 differences. Its pattern
  `[N!$(N-O)]=O` also matches LillyMol's neutral nitro `N(=O)=O`, whereas RDKit
  converts nitro groups to a charge-separated representation. A curated
  LillyMol nitroso query must explicitly exclude nitro groups and consider
  N-oxide representations as well. The supplied query now uses
  `[Nv3;!$(N-O)]=[OD1]`: trivalent nitrogen double-bonded to terminal oxygen,
  excluding N-O single bonds. This excludes neutral nitro and N-oxide forms
  while retaining nitrosamines and aromatic nitroso groups. Under `-g all`,
  some aliphatic nitroso compounds become oximes and no longer match; this
  reflects the standardized structure.
* `fr_azide` originally specified only charge-separated azide forms. LillyMol
  standardization converts these to neutral `N=N#N`. The supplied query now
  uses `[ND2+0]=[ND2+0]#[ND1+0]`, requiring the connectivity of an organic
  azide and matching the standardized representation.
* `fr_bicyclic` accounted for 7 differences. Its actual definition is
  `[R2][R2]`, not a count of bicyclic systems. Ring membership depends on ring
  perception, particularly for bridged and cage structures.
* Other differences included aromaticity and sanitized representations such as
  azides. Parse success alone does not establish numerical compatibility.

Requiring a bond to belong to more than one ring, followed by checking the ring
membership of its endpoints, defines a useful shared-ring-bond descriptor.
It differs from the reference `[R2][R2]`: the latter can also match a non-ring
single bond joining two atoms that each belong to two rings. Ordinary biphenyl
has one ring per endpoint and does not match. A zero-ring shortcut is safe for
both definitions. Cubane and other cages expose the dependence on SSSR choices.

## Coverage after LillyMol standardization

The adapted query set was tested on four local ChEMBL samples with `-g all`,
unique embeddings, and `nokekule`. Every output record was counted. Per-query
molecule counts obtained from `-a` were independently checked against `-R`;
they agreed exactly in every file. The files may overlap, so their counts are
reported separately and should not be added as independent observations.

| Input | Molecules processed | Queries with at least one match |
| --- | ---: | ---: |
| `rand100k.smi` | 100,000 | 85/85 |
| `rand50k.smi` | 50,000 | 84/85 |
| `rand10k.smi` | 10,000 | 84/85 |
| `rand2k.smi` | 2,000 | 81/85 |

The coverage table reflects the adopted ring-bond-count defaults. In
`rand100k.smi`, `fr_junctionbond` has 55,669 hits, `fr_Ndealkylation2` has 14,002,
and `fr_HOCCN` has 1,200. The corresponding earlier counts were 56,632 for
`fr_bicyclic`, 13,538 for `fr_Ndealkylation2`, and 1,196 for `fr_HOCCN`.
Lactone and benzodiazepine coverage did not change in that sample.

All 85 queries match at least one molecule in `rand100k.smi`. The original
azide query matched none; adapting it to neutral azide recovered 146 molecules
in that file, 83 in `rand50k.smi`, 16 in `rand10k.smi`, and 1 in `rand2k.smi`.

The rarest features in the 100,000-molecule sample are:

| Descriptor | rand100k | rand50k | rand10k | rand2k |
| --- | ---: | ---: | ---: | ---: |
| `fr_diazo` | 2 | 0 | 0 | 0 |
| `fr_isocyan` | 2 | 3 | 1 | 0 |
| `fr_thiocyan` | 7 | 10 | 2 | 0 |
| `fr_isothiocyan` | 40 | 24 | 3 | 0 |
| `fr_nitroso` | 44 | 29 | 7 | 3 |
| `fr_dihydropyridine` | 89 | 64 | 9 | 4 |
| `fr_benzodiazepine` | 99 | 43 | 7 | 3 |
| `fr_azide` | 146 | 83 | 16 | 1 |
| `fr_barbitur` | 146 | 90 | 17 | 4 |
| `fr_azo` | 171 | 96 | 23 | 6 |
| `fr_SH` | 219 | 110 | 19 | 4 |
| `fr_lactam` | 321 | 200 | 43 | 10 |

[Complete coverage table, with embedding totals and example identifiers](rdkit_fragment_descriptors/coverage.tsv).
Counts above are molecules with a match, rather than numbers of embeddings.

`fr_diazo`, `fr_isocyan`, and `fr_thiocyan` are candidates for exclusion from
a general-purpose modeling subset because their support is extremely low.
They remain in the full reference catalog: rare reactive groups can still be
useful alerts. The other low-frequency groups need application-specific judgment;
none has been removed automatically. Positive-control molecules confirm that
the rare queries match their specified motifs. Note that RDKit's `fr_diazo`
pattern is specifically `[N+]#N`, and `fr_isocyan` is an isocyanate pattern;
the names should not be interpreted as broader chemical definitions.

Reproduce one coverage run with:

```shell
fragment_descriptors.sh -v -R idfirst -R query_hits.txt \
  rand100k.smi > fragment_counts.w
```

A focused regression in `test/tsubstructure/fragment_descriptor_queries`
checks 34 structures, including nitroso versus nitro/N-oxide forms, charged
and neutral azides, oxime conversion under `-g all`, positive controls for
the four rarest motifs, and the adopted ring-bond-count definitions. Cubane,
bridged rings, a double fusion bond, and a non-ring link between junctions are
covered. The complete query set is loaded during that test.

## Comparison before adopting ring-bond-count defaults

The [Python-bindings comparison and timing report](rdkit_fragment_descriptors/comparison.md)
records the earlier query definitions on these four samples, including original
input, standardized input, original
and adapted query definitions, per-descriptor disagreements, and example cases.
On the 100k sample the normal workflows agree on 99.95116% of comparable values;
using standardized input for RDKit raises agreement to 99.97089%. No clear matcher
bug was isolated by the annotation and round-trip checks; the report describes
their limits. The median search times for 100k molecules were 20.18 seconds for
LillyMol and 42.34 seconds for RDKit, with parsing/standardization timed separately.

## Query atom ordering

Twenty-eight queries were reordered to start at more selective atoms, such as
carbonyl oxygen, nitrogen, sulfur, or a halogen, rather than carbon. Recursive
query anchors were retained to preserve what each descriptor counts.

On `rand50k.smi` (50,000 molecules), three runs with alternating execution
order gave median elapsed times of **10.57 seconds before reordering** and
**9.22 seconds after reordering**, approximately **13% less runtime**. Both
used `tsubstructure -g all -u -M nokekule -a` and wrote the complete descriptor
table. All output tables were byte-for-byte identical across all three runs;
the focused fragment regression probes also produced identical counts.
These timings describe this sample and machine, rather than a guaranteed speedup.

### Explicit constraints on recursive query anchors

Sixteen recursive queries now explicitly constrain their anchor atom outside
the recursive expressions. For example, `fr_Al_OH_noTert` uses
`[C;$(C-[OX2H]);!$([CX3](-[OX2H])=[OX1]);!$([CD4]-[OX2H])]`.
The added element or aromaticity constraint rejects unsuitable atoms before
recursive matching while retaining the original anchor and recursive conditions.
The low-precedence AND operator `;` applies the constraint to all OR alternatives.

Benchmarking only these 16 queries on `rand100k.smi` (100,000 molecules), with
three alternating runs of `tsubstructure -g all -u -M nokekule -a`, reduced
median elapsed time from **10.46 seconds to 9.40 seconds**, approximately
**10% less runtime**. This includes standardization and output. The full
85-query catalog was not timed in this experiment. All three pairs of output
tables were byte-for-byte identical, and focused regression probes also agreed.
The timing is specific to this sample and machine.

## Complete fragment inventory

| Descriptor | RDKit description | SMARTS |
| --- | --- | --- |
| `fr_C_O` | Number of carbonyl O | `[OX1]=[CX3]` |
| `fr_C_O_noCOO` | Number of carbonyl O, excluding COOH | `O=[C!$(C-[OH])]` |
| `fr_Al_OH` | Number of aliphatic hydroxyl groups | `[OH]-[C!$(C=O)]` |
| `fr_Ar_OH` | Number of aromatic hydroxyl groups | `[OH1]c` |
| `fr_methoxy` | Number of methoxy groups -OCH3 | `[OX2](-[#6])-[CH3]` |
| `fr_oxime` | Number of oxime groups | `[OX2]-[NX2]=[CX3]` |
| `fr_ester` | Number of esters | `O=[CX3]([#6])[OX2H0][#6]` |
| `fr_Al_COO` | Number of aliphatic carboxylic acids | `[O;H1,-]C(=O)-C` |
| `fr_Ar_COO` | Number of aromatic carboxylic acids | `[O;H1,-]C(=O)-c` |
| `fr_COO` | Number of carboxylic acids | `[O;H,-1]C(=O)[#6]` |
| `fr_COO2` | Number of carboxylic acids | `[OX1H0-,OX2H1][CX3](=O)` |
| `fr_ketone` | Number of ketones | `O=[CX3]([#6])[#6]` |
| `fr_ether` | Number of ether oxygens (including phenoxy) | `[OD2]([#6])[#6]` |
| `fr_phenol` | Number of phenols | `[OX2H]-c1ccccc1` |
| `fr_aldehyde` | Number of aldehydes | `O=[CX3H1][#6]` |
| `fr_quatN` | Number of quaternary nitrogens | `[N;$([NX4+]),$([NX4]=*)]` |
| `fr_NH2` | Number of Primary amines | `[NH2,nH2]` |
| `fr_NH1` | Number of Secondary amines | `[NH1,nH1]` |
| `fr_NH0` | Number of Tertiary amines | `[NH0,nH0]` |
| `fr_Ar_N` | Number of aromatic nitrogens | `n` |
| `fr_Ar_NH` | Number of aromatic amines | `[nH]` |
| `fr_aniline` | Number of anilines | `[NX3;!$(N=*)]-c` |
| `fr_Imine` | Number of Imines | `[Nv3](=C)-[#6]` |
| `fr_nitrile` | Number of nitriles | `[NX1]#[CX2]` |
| `fr_hdrzine` | Number of hydrazine groups | `[NX3]-[NX3]` |
| `fr_hdrzone` | Number of hydrazone groups | `[NX3]-N=C` |
| `fr_nitroso` | Number of nitroso groups, excluding NO2 and N-oxides (LillyMol adapted) | `[Nv3;!$(N-O)]=[OD1]` |
| `fr_N_O` | Number of hydroxylamine groups | `[N!$(N=O)](-O)-C` |
| `fr_nitro` | Number of nitro groups | `[$([NX3](=O)=O),$([NX3+](=O)[O-])][!#8]` |
| `fr_azo` | Number of azo groups | `N(=[N]-[#6])-[#6]` |
| `fr_diazo` | Number of diazo groups | `[N+]#N` |
| `fr_azide` | Number of azide groups (LillyMol neutral form) | `[ND2+0]=[ND2+0]#[ND1+0]` |
| `fr_amide` | Number of amides | `N-C(=O)` |
| `fr_priamide` | Number of primary amides | `[NH2]-C(=O)` |
| `fr_amidine` | Number of amidine groups | `N=C(-N)-[!#7]` |
| `fr_guanido` | Number of guanidine groups | `N=C(N)N` |
| `fr_Nhpyrrole` | Number of H-pyrrole nitrogens | `[nH]` |
| `fr_imide` | Number of imide groups | `N(-C(=O))-C=O` |
| `fr_isocyan` | Number of isocyanates | `N=C=O` |
| `fr_isothiocyan` | Number of isothiocyanates | `N=C=S` |
| `fr_thiocyan` | Number of thiocyanates | `S-C#N` |
| `fr_halogen` | Number of halogens | `[#9,#17,#35,#53]` |
| `fr_alkyl_halide` | Number of alkyl halides | `[Cl,Br,I,F]-[CX4]` |
| `fr_sulfide` | Number of thioether | `[SX2](-[#6])-C` |
| `fr_SH` | Number of thiol groups | `[SH]` |
| `fr_C_S` | Number of thiocarbonyl | `[SX1]=C` |
| `fr_sulfone` | Number of sulfone groups | `S(=,-[OX1;+0,-1])(=,-[OX1;+0,-1])(-[#6])-[#6]` |
| `fr_sulfonamd` | Number of sulfonamides | `N-S(=,-[OX1;+0,-1])(=,-[OX1;+0,-1])-[#6]` |
| `fr_prisulfonamd` | Number of primary sulfonamides | `[NH2]-S(=,-[OX1;+0,-1])(=,-[OX1;+0,-1])-[#6]` |
| `fr_barbitur` | Number of barbiturate groups | `O=C1NC(=O)NC(=O)C1` |
| `fr_urea` | Number of urea groups | `O=C(-N)-N` |
| `fr_term_acetylene` | Number of terminal acetylenes | `C#[CH]` |
| `fr_imidazole` | Number of imidazole rings | `n1cncc1` |
| `fr_furan` | Number of furan rings | `o1cccc1` |
| `fr_thiophene` | Number of thiophene rings | `s1cccc1` |
| `fr_thiazole` | Number of thiazole rings | `s1cncc1` |
| `fr_oxazole` | Number of oxazole rings | `o1cncc1` |
| `fr_pyridine` | Number of pyridine rings | `n1ccccc1` |
| `fr_piperdine` | Number of piperdine rings | `N1CCCCC1` |
| `fr_piperzine` | Number of piperzine rings | `N1CCNCC1` |
| `fr_morpholine` | Number of morpholine rings | `O1CCNCC1` |
| `fr_lactam` | Number of beta lactams | `N1C(=O)CC1` |
| `fr_lactone` | Cyclic esters with two ring bonds at each matched ring atom | `O=[C&x2][O&x2][C&x2]` |
| `fr_tetrazole` | Number of tetrazole rings | `n1nnnc1` |
| `fr_epoxide` | Number of epoxide rings | `O1CC1` |
| `fr_unbrch_alkane` | Number of unbranched alkanes  of at least 4 members (excludes halogenated alkanes) | `[CR0;D2,D1][CR0;D2][CR0;D2][CR0;D2,D1]` |
| `fr_junctionbond` | Bonds of any type joining atoms that each have three ring bonds | `[x3]~[x3]` |
| `fr_benzene` | Number of benzene rings | `c1ccccc1` |
| `fr_phos_acid` | Number of phosphoric acid groups | `[P;$(P(=[OX1])([$([OX2H]),$([OX1-]),$([OX2]P)])([$([OX2H]),$([OX1-]),$([OX2]P)])[$([OX2H]),$([OX1-]),$([OX2]P)]),$([P+]([OX1-])([$([OX2H]),$([OX1-]),$([OX2]P)])([$([OX2H]),$([OX1-]),$([OX2]P)])[$([OX2H]),$([OX1-]),$([OX2]P)])]` |
| `fr_phos_ester` | Number of phosphoric ester groups | `[P;$(P(=[OX1])([OX2][#6])([$([OX2H]),$([OX1-]),$([OX2][#6])])[$([OX2H]),$([OX1-]),$([OX2][#6]),$([OX2]P)]),$([P+]([OX1-])([OX2][#6])([$([OX2H]),$([OX1-]),$([OX2][#6])])[$([OX2H]),$([OX1-]),$([OX2][#6]),$([OX2]P)])]` |
| `fr_nitro_arom` | Number of nitro benzene ring substituents | `[c;$(c1(-[$([NX3](=O)=O),$([NX3+](=O)[O-])])ccccc1)]` |
| `fr_nitro_arom_nonortho` | Number of non-ortho nitro benzene ring substituents | `[c;$(c1(-[$([NX3](=O)=O),$([NX3+](=O)[O-])])ccccc1);!$(cc-!:*)]` |
| `fr_dihydropyridine` | Number of dihydropyridines | `[N;$([NX3H1]1-C=C-C-C=C1),$([Nv3]1=C-C-C=C-C1),$([Nv3]1=C-C=C-C-C1),$([NX3H1]1-C-C=C-C=C1)]` |
| `fr_phenol_noOrthoHbond` | Number of phenolic OH excluding ortho intramolecular Hbond substituents | `[c;$(c1(-[OX2H])ccccc1);!$(cc-!:[CH2]-[OX2H]);!$(cc-!:C(=O)[O;H1,-]);!$(cc-!:C(=O)-[NH2])]` |
| `fr_Al_OH_noTert` | Number of aliphatic hydroxyl groups excluding tert-OH | `[C;$(C-[OX2H]);!$([CX3](-[OX2H])=[OX1]);!$([CD4]-[OX2H])]` |
| `fr_benzodiazepine` | Benzodiazepine motif with ring connectivity specified by ring-bond count | `[c&x3]12[c&x2][c&x2][c&x2][c&x2][c&x3]1[N&x2][C&x2][C&x2][N&x2]=[C&x2]2` |
| `fr_para_hydroxylation` | Number of para-hydroxylation sites | `[c;$([cH]1[cH]cc(c[cH]1)~[$([#8,$([#8]~[H,c,C])])]),$([cH]1[cH]cc(c[cH]1)~[$([#7X3,$([#7](~[H,c,C])~[H,c,C])])]),$([cH]1[cH]cc(c[cH]1)-!:[$([NX3H,$(NC(=O)[H,c,C])])])]` |
| `fr_allylic_oxid` | Number of allylic oxidation sites excluding steroid dienone | `[C;$(C=C-C);!$(C=C-C-[N,O,S]);!$(C=C-C-C-[N,O]);!$(C12=CC(=O)CCC1C3C(C4C(CCC4)CC3)CC2)]` |
| `fr_aryl_methyl` | Number of aryl methyl sites for hydroxylation | `[a;$(a-[CH3]),$(a-[CH2]-[CH3]),$(a-[CH2]-[CH2]~[!N;!O]);!$(a(:a!:*):a!:*)]` |
| `fr_Ndealkylation1` | Number of XCCNR groups | `[N;$(N(-[CH3])-C-[$(C~O),$(C-a),$(C-N),$(C=C)]),$(N(-[CH2][CH3])-C-[$(C~O),$(C-a),$(C-N),$(C=C)])]` |
| `fr_Ndealkylation2` | Number of tert-alicyclic amines (no heteroatoms, not quinine-like bridged N) (ring-bond-count form) | `[N;$([N&x2]1(-C)CCC1),$([N&x2]1(-C)CCCC1),$([N&x2]1(-C)CCCCC1),$([N&x2]1(-C)CCCCCC1),$([N&x2]1(-C)CCCCCCC1)]` |
| `fr_alkyl_carbamate` | Number of alkyl carbamates (subject to hydrolysis) | `O=C([NH1]C)OC` |
| `fr_ketone_Topliss` | Number of ketones excluding diaryl, a,b-unsat. dienones, heteroatom on Calpha | `[C;$([CX3](=[OX1])(C)([c,C]));!$([CX3](=[OX1])([CH1]=C)[c,C])]` |
| `fr_ArN` | Number of N functional groups attached to aromatics | `[a;$(a-[NX3H2]),$(a-[NH1][NH2]),$(a-C(=[OX1])[NH1][NH2]),$(a-C(=[NH])[NH2])]` |
| `fr_HOCCN` | Number of C(OH)CCN-Ctert-alkyl or  C(OH)CCNcyclic (ring-bond-count form) | `[O;$([OX2H1][CX4][CX4H2][NX3&x2]),$([OH1][CX4][CX4H2][NX3][CX4](C)(C)C)]` |

## Other SMARTS-backed RDKit counts

The `fr_*` family is the complete fragment inventory above. Other descriptor
implementations also use SMARTS, notably these counts in
[Lipinski.cpp](https://github.com/rdkit/rdkit/blob/master/Code/GraphMol/Descriptors/Lipinski.cpp):

| Public descriptor | SMARTS or implementation note |
| --- | --- |
| `NumHDonors` | `[N&!H0&v3,N&!H0&+1&v4,O&H1&+0,S&H1&+0,n&H1&+0]` |
| `NumHAcceptors` | `[$([O,S;H1;v2]-[!$(*=[O,N,P,S])]),$([O,S;H0;v2]),$([O,S;-]),$([N;v3;!$(N-*=!@[O,N,P,S])]),$([nH0X2,o,s;+0])]` |
| `NumHeteroatoms` | `[!#6;!#1]` |
| `NumAmideBonds` | `C(=[O;!R])N` |
| `NumRotatableBonds` | Uses different SMARTS and, for `StrictLinkages`, additional processing. A single simple query does not reproduce every mode. The non-strict pattern is `[!$(*#*)&!D1]-,:;!@[!$(*#*)&!D1]`. |

These need the same definition and representation review as the fragment counts.
`NOCount` is an N/O atom count and `NHOHCount` counts hydrogen atoms attached
to N/O; current implementations calculate them directly. Ring descriptors such
as `NumAromaticCarbocycles` also use ring information directly. Atom-contribution
models such as logP and molar refractivity, and compound scores incorporating
structural alerts, may use SMARTS internally but are not single fragment counts
that can be replaced by one descriptor query.
