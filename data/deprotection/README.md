# Deprotection reactions

Initial reaction templates for Boc and Fmoc removal. Each applies to neutral
nitrogen or oxygen, covering carbamates and carbonates. Carboxylic tert-butyl or
fluorenylmethyl esters are excluded: cleaving those requires a separate ester
rule that preserves the carbonyl.

`REACTIONS` lists one reaction file per line, in application order. The filename
stem supplies a short identifier; the reaction's `name` describes its action.
Blank lines and comment lines are accepted by `multiple_reactions`. This initial
list will grow as further deprotection schemes are validated.

```bash
multiple_reactions -R F:"${LILLYMOL_HOME}/data/deprotection/REACTIONS" \
  -x . -z w -q -V drop -S deprotected input.smi
```

These templates share the matching/bond-removal definitions of
`data/MedchemWizard/rmtboc.rxn` and `rmfmoc.rxn`, but omit their isotope-marking
directives. Existing isotopes on retained atoms are preserved. Regression tests
exercise both versions, including negative ester cases and multiple groups.
