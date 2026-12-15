# Deprotection reactions

Apply all transformations with `deprotect.sh input.smi > deprotected.smi`.
Use `deprotect.sh --help` or `--list` to discover available transformations,
including descriptions read from these reaction files. Omit rules with repeated
`--disable NAME` options or a comma-separated list:

```bash
deprotect.sh --disable cbz,benzyl_ether -S products input.smi
deprotect.sh -J 'appchanged= DEPROTECTED' input.smi > products.smi
```

Identifiers are the reaction filename stems shown below. Unknown identifiers and
requests to disable every rule are errors. Other arguments are passed to
`multiple_reactions`. The wrapper retains unchanged molecules, applies the list
cumulatively, suppresses duplicate products, and drops invalid-valence products.
Output defaults to SMILES on stdout; `-S stem` selects a file. The normal path
passes the catalogue directly to C++; only help, listing, and exclusions read it
in Python. The wrapper needs only the Python standard library and the installed
`multiple_reactions` executable. Set `PYTHON` to select an interpreter if needed.


Reaction templates for common protecting groups. Existing isotopes on retained
atoms are preserved; the reactions do not add isotope labels.

| Identifier | Transformation |
| --- | --- |
| `boc` | N-Boc carbamates and O-Boc carbonates to amines/alcohols |
| `fmoc` | N-Fmoc carbamates and O-Fmoc carbonates to amines/alcohols |
| `cbz` | N-Cbz carbamates and O-Cbz carbonates to amines/alcohols |
| `tert_butyl_ester` | tert-Butyl carboxylic esters to carboxylic acids |
| `benzyl_ester` | Benzyl carboxylic esters to carboxylic acids |
| `benzyl_ether` | Benzyl ethers of alcohols/phenols to alcohols/phenols |
| `silyl_ether` | Triorganosilyl ethers of alcohols/phenols to alcohols/phenols |

The ester rules include formates and retain the carbonyl. They exclude
carbamates and carbonates, which are handled by the first three rules.
The benzyl-ether rule excludes esters, carbamates, and N-benzyl groups.
Benzyl rings can carry substituents; alpha-substituted benzyl groups are not
matched. The silyl rule requires three carbon neighbours on silicon, covering
TMS, TBS/TBDMS, TIPS, TBDPS, and other trialkyl/aryl silyl groups. It excludes
siloxanes, silylamines, and silyl esters.

These are structural edits for library preparation, not predictions of reaction
conditions or chemoselectivity. A benzyl ether or ester can be an intended part
of a molecule rather than a protecting group. Omit unwanted reactions from a
copy of `REACTIONS`. Generic ester hydrolysis, N-benzyl cleavage, and N-acetyl
cleavage are deliberately absent.

`REACTIONS` lists one reaction file per line, in application order. The filename
stem supplies a short identifier; the reaction's `name` describes its action.
Blank lines and comment lines are accepted by `multiple_reactions`. The list can be edited to select schemes or change their order.

```bash
multiple_reactions -R F:"${LILLYMOL_HOME}/data/deprotection/REACTIONS" \
  -x . -z w -q -V drop -S deprotected input.smi
```

The Boc/Fmoc templates share the matching/bond-removal definitions of
`data/MedchemWizard/rmtboc.rxn` and `rmfmoc.rxn`, but omit their isotope-marking
directives. Existing isotopes on retained atoms are preserved. Regression tests
exercise both versions, including negative ester cases and multiple groups.

Cumulative processing applies the list once in order, repeating each matching
rule as needed for multiple sites. It does not restart the list when a later
rule exposes an earlier rule's target. If needed, pipe the output through another
invocation. Regression tests cover individual rules, excluded functional groups,
multiple sites, mixed protecting groups, isotope retention, and stereochemistry.
