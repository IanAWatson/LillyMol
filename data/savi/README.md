# SAVI-Space reactions for LillyMol

An initial collection of **nine native textproto reactions** for building-block
enumeration, adapted from SAVI-Space. Each requires two external input molecule
files. The aryl-bromide sulfonamide reaction additionally supplies a fixed SO2
fragment internally. These are separate synthesis resources, outside the default
MedchemWizard catalogue.

For example, form a seven-membered benzazepinone ring:

```shell
printf 'NC(=O)CCc1ccccc1 amide\n' > amides.smi
printf 'C=O formaldehyde\n' > aldehydes.smi
trxn -P "$LILLYMOL_HOME/data/savi/native/2630_benzazepinone.textproto" \
  -m each -M all -z i -V NONE -S benzazepinones amides.smi aldehydes.smi
```

The expected example product is `O=C1CCc2ccccc2CN1`. Scaffold and sidechain
inputs must be supplied in the order shown in [examples.json](examples.json).
Use [trxn](../../docs/Molecule_Tools/trxn.md) to control enumeration and duplicates.
`-m each -M all` preserves alternative scaffold and reagent embeddings. A sidechain
file with no qualifying reagents is normally an error in `trxn`; filter your
building blocks first using the corresponding reaction query if necessary.

## Native reactions

The group/variant numbers below are **zero-based positions in the source JSON**.
Native directive indices are zero-based query embedding positions; atom-map
labels in SMARTS are annotations for humans.

| SAVI ID | Native file | Scope |
|---|---|---|
| 2630 | [2630_benzazepinone](native/2630_benzazepinone.textproto) | Only amide group 0/variant 0 converted. Lactim group 1 has a ring-membership constraint on a chain atom; needs separate review. |
| 2684 | [2684_acyl_benzofuran](native/2684_acyl_benzofuran.textproto) | Only group 0/variant 0 converted. This requires an explicit O substituent (e.g. methoxy) and retains the r6/fusion restrictions. Broader variants 1-3 are deferred. |
| 6004 | [6004_suzuki_br](native/6004_suzuki_br.textproto) | Iodine forbidden anywhere in either input. |
| 6005 | [6005_suzuki_i](native/6005_suzuki_i.textproto) | No separate source KILL statements. |
| 6006 | [6006_suzuki_cl](native/6006_suzuki_cl.textproto) | Bromine and iodine forbidden anywhere in either input. |
| 6026 | [6026_aryl_sulfonyl_chloride_amine](native/6026_aryl_sulfonyl_chloride_amine.textproto) | No separate source KILL statements; aryl sulfonyl chloride and N-H substrate. |
| 6027 | [6027_sulfonic_acid_amine](native/6027_sulfonic_acid_amine.textproto) | No separate source KILL statements; net sulfonic acid/sulfonate coupling, activation implicit. |
| 6029 | [6029_aryl_bromide_sulfonamide](native/6029_aryl_bromide_sulfonamide.textproto) | No separate source KILL statements; implicit SO2 introduction and activation. |
| 7009 | [7009_acylsulfonamide](native/7009_acylsulfonamide.textproto) | Both source KILL restrictions implemented per embedding with query environments. |

The benzazepinone reaction is the source amide variant (group 0/variant 0).
The source lactim variant is deferred: it imposes ring membership on a chain
atom and needs separate examination. The benzofuran reaction is group 0/variant
0, preserving its six-membered-ring/fusion restrictions. Broader variants 1–3
are deferred. An explicit O substituent, such as methoxy, is required by the
source `[*,H]O` query; an ordinary implicit-H phenol does not match. The O-bound
leaving fragment is removed, including its complete substituent.

## Substrate restrictions are part of the reactions

The source separates product-forming SMARTS from 240 `KILL` statements across
its 53 reaction families. Importing only bond changes would broaden their scope.
The native files in this first group implement all separate `KILL` conditions
associated with their selected variants:

- **6004, bromide Suzuki:** iodine anywhere in either reactant rejects it.
- **6006, chloride Suzuki:** bromine or iodine anywhere in either reactant rejects
  it. These are molecule-wide element-count constraints, including other fragments
  if the supplied input is disconnected. **6005, iodide Suzuki**, has no such
  exclusion and may leave bromine/chlorine substituents in its products.
- **7009, acylsulfonamide:** the sulfonyl sulfur needs an off-path carbon
  substituent. An aliphatic substituent with an adjacent heteroatom rejects that
  embedding. Query environments examine atoms outside the matched sulfonamide.
  Sulfamide and hydroxymethylsulfonamide controls are rejected; methyl and aryl
  sulfonamides are accepted.

Restrictions on 7009 are applied **per embedding**. If one site is acceptable and
another is not, only the acceptable site reacts. This expresses the local rule
in the native query; it does not reproduce every detail of the upstream pool
filter's aggregation over multiple matches.

The other six selected variants have no separate source `KILL` statements;
their SMARTS restrictions are retained. This is validation of the selected
SAVI-Space representations, not a complete CHMTRN/PATRAN interpreter. Source
`unique_matching` metadata controls upstream building-block deduplication; the
native queries retain embeddings so users can choose product deduplication.

Sulfonic acid/sulfonate coupling and sulfonamide formation from aryl bromides
are **net transformations**: activation, SO2 supply and reaction conditions are
implicit in the source. Their graph changes are not experimental protocols.
Broad source N-H queries are retained; they do not establish synthetic selectivity.
New stereocentres are unassigned. Select reactions and substrates for your use.

## Inventory and overlap

The pinned snapshot contains **53 families and 85 two-reactant SMARTS templates**.
Seven families are represented completely at the template level; two have one
selected variant implemented. The remaining 44 families and 76 unconverted
templates are listed in [inventory.tsv](inventory.tsv) and
[inventory.json](inventory.json). Deferred entries are not runnable native files.
[REACTIONS](REACTIONS) lists only the nine validated adaptations.

The inventory notes obvious relationships to Hartenfeller by reaction family.
For example, Suzuki and sulfonamide endpoints overlap known families, while the
seven-membered benzazepinone and acyl-benzofuran cases add different precursor
or ring-forming patterns. These are qualitative correspondences, **not** measured
product equivalence or proof of redundancy. No ChEMBL-scale comparison has been
performed for this set.

Next candidates include Feist pyrroles, Kabbe chromanones, Hiyama coupling and
other ring-forming reactions, after their local, global and conditional rejection
rules have been reviewed. Some source rules use conditional jumps; flattening
those into unconditional exclusions would change their meaning.

## Validation

The examples are hand-built LillyMol regression cases, not examples supplied by
the upstream collection. Native reaction products are checked against explicit
expected structures with LillyMol, without standardising away differences.
Additional controls exercise forbidden halogens in either input, local rejection
rules, alternative reactive sites, boronic ester rejection, ketone rejection in
the aldehyde cyclisation, and the restricted benzofuran precursor scope.

An independent RDKit audit (2026.09.2) parsed all 85 original templates. Fifteen
positive examples reproduced their complete expected product sets. For the
sixteenth example, which has one allowed and one forbidden sulfonamide site,
the unfiltered source SMARTS generates two products; the native query retains
only the allowed one. This demonstrates why the separate rejection rules matter.
The recorded source audit is [rdkit_audit.json](rdkit_audit.json).

From `src`, using optimised `trxn`, `tsubstructure` and `fileconv` binaries:

```shell
ruby test/run_all_test.rb -bindir "$PWD/bazel-bin/Molecule_Tools" savi_reactions
```

Runtime use and regression tests have no RDKit dependency. To repeat the optional
source audit with an interpreter containing RDKit:

```shell
python "$LILLYMOL_HOME/data/savi/audit_rdkit.py" --output /tmp/savi_audit.json
```

See [NOTICE.md](NOTICE.md) for the pinned source, licence, attribution and citations.
