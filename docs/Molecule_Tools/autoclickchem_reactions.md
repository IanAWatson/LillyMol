# AutoClickChem synthesis reactions

Use the [36 native AutoClickChem reaction files](../../data/autoclickchem/README.md)
with `trxn` to enumerate products. They cover epoxide chemistry, substitutions,
acylations, azide/nitrile transformations and isocyanate additions. These are
AutoGrow4's separate AutoClickChem set, not its combined 94-reaction collection.

For example, couple acids and amines:

```shell
trxn -P "$LILLYMOL_HOME/data/autoclickchem/native/13_carboxylate_and_amine.textproto" \
  -m each -M all -z i -V NONE -S products acids.smi amines.smi
```

For a single-reactant transformation, such as alcohol to nitrile:

```shell
trxn -P "$LILLYMOL_HOME/data/autoclickchem/native/07_alcohol_to_cyanide.textproto" \
  -m each -z i -V NONE -S nitriles alcohols.smi
```

The second input file, where required, supplies the external sidechain; fixed
reagents already embedded in the reactions supply newly introduced atoms.
Use [trxn's enumeration controls](trxn.md) to manage embeddings and duplicates.
All orientations are available; no general stereoselectivity is implied.

The [collection guide](../../data/autoclickchem/README.md) lists deliberate
changes, validation, and overlap with Hartenfeller. In particular, native reaction
5 corrects an extra-carbon error in the upstream cycloaddition; azides support
LillyMol's neutral representation, and ester substitutions exclude lactones.
These templates retain broad upstream functional-group queries and do not
predict synthetic feasibility. They are separate from Medchem Wizard's defaults.

Source files and example reactants are included under the upstream Apache 2.0
licence. See [provenance and licence](../../data/autoclickchem/NOTICE.md).

For transformations requiring no external reagent library, use the
[13-reaction single-input list](../../data/autoclickchem/SINGLE_INPUT_REACTIONS)
with MedchemWizard. See the [comparison against MedchemWizard's default catalogue](../../data/autoclickchem/medchemwizard_comparison.md)
for scaffold coverage, distinct products and overlap on 10,000 molecules.
