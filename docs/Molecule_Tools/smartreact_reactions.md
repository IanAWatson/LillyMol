# Representative SMARTReact couplings

[Four native reactions](../../data/smartreact/README.md) provide representative
deoxygenative and cross-electrophile C-C couplings. They consolidate substrate
variants from SMARTReact into a small set for use with `trxn`.

```shell
trxn -P "$LILLYMOL_HOME/data/smartreact/native/01_deoxygenative_phenyl_bromide_alcohol.textproto" \
  -m each -M all -z i -V NONE -S products phenyl_bromides.smi alcohols.smi
```

The initial scope is deliberately restricted to bromides, isolated all-carbon
phenyl rings, and the documented alcohol/alkyl classes. The coupling carbon's
specified configuration is removed for the radical-coupling model; unrelated
chiral centres are retained. No new configurations or enantiomeric ratios are
predicted. Read the [scope and input-order table](../../data/smartreact/README.md)
before selecting a reaction.

The collection includes [examples](../../data/smartreact/examples.json), a
[37-family inventory](../../data/smartreact/inventory.tsv), compressed source
definitions, and an [initial source review](../../data/smartreact/SOURCE_REVIEW.md).
Only the four native files are validated adaptations; reference material includes
deferred families and documented source issues. These are optional synthesis
resources, separate from MedchemWizard's defaults. Activating chemistry and
reaction conditions are implicit; the files are not experimental protocols.

See [trxn](trxn.md) for enumeration and output options, and
[NOTICE.md](../../data/smartreact/NOTICE.md) for attribution and the Apache 2.0 licence.
