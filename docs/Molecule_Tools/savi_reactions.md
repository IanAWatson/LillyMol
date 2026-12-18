# SAVI-Space synthesis reactions

Use [nine native SAVI-Space reactions](../../data/savi/README.md) with `trxn`
for building-block enumeration. The initial set includes Suzuki coupling,
sulfonamide and acylsulfonamide formation, seven-membered benzazepinone formation,
and acyl-benzofuran formation.

```shell
trxn -P "$LILLYMOL_HOME/data/savi/native/6005_suzuki_i.textproto" \
  -m each -M all -z i -V NONE -S products aryl_iodides.smi aryl_boronic_acids.smi
```

Each native file takes two variable reactant inputs. See the
[collection guide](../../data/savi/README.md) and
[example reactants and expected products](../../data/savi/examples.json) for
input ordering. [trxn](trxn.md) documents embedding and output controls.

The [full inventory](../../data/savi/inventory.tsv) covers 53 source families
and 85 templates. Only nine templates are converted at present. Two ring-forming
families have selected variants converted; the remaining variants are explicitly
deferred. The native files retain the selected variants' source substrate
restrictions, including competing-halogen exclusions and local rejection
conditions. Source SMARTS alone omit the separate rejection rules.

These are optional synthesis resources, separate from MedchemWizard's defaults.
Some source transformations imply activating chemistry or additional reagents;
the reaction files describe net graph changes, not experimental procedures.
The original source is retained under CC BY 4.0; see
[attribution and provenance](../../data/savi/NOTICE.md).
