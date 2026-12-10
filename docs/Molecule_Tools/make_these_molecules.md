# make_these_molecules

Assemble specified products from named reagents, without enumerating every
combination. Reagents and their reaction embeddings are loaded once and reused
for each requested product.

```shell
make_these_molecules -R amide.rxn -M products.txt amines.smi acids.smi > products.smi
```

The first input file supplies scaffolds. Each subsequent file supplies reagents
for a sidechain that does not already contain an embedded reagent. Identifiers
are the first whitespace-delimited word of each molecule name and must be
nonempty and unique within each file. Duplicate identifiers are errors, even
when the rest of the names differ.

`products.txt` contains one identifier from each input file, in file order:

```text
amine_17 acid_42
amine_83 acid_12
```

Blank lines and lines whose first non-whitespace character is `#` are ignored.
Unknown identifiers and incorrect numbers of identifiers are errors.

## Reactions and reagent sources

Repeat `-R` to apply a sequence of reactions. Each reaction can have zero or
one sidechain; a reaction without a sidechain acts as a scaffold modifier.
For one reaction with multiple sidechains, use `-s`.
Use `-p` when supplying textproto reaction files.

A sidechain can contain one embedded reagent instead of using an external
reagent file. It consumes neither an input file nor an identifier in the product
record. External reagent files follow reaction order, then sidechain order.
Every reaction step runs, including steps supplied entirely by embedded reagents.
More than one embedded reagent in a sidechain is unsupported and is rejected.

The implementation records each sidechain's reaction index, sidechain index,
and external reagent-file index (or an embedded-reagent marker). It does not
maintain backup copies of reactions. External reagents remain owned by their
reagent sets and are temporarily attached only during product generation;
they are detached on both success and failure.

## Matching and preprocessing

* `-z f`: use the first embedding when a reagent or intermediate has multiple
  matches. Otherwise multiple matches are rejected.
* `-z s`: permit reagents that fail their initial match check. Product requests
  using those reagents are skipped, including when an entire reagent set fails.
* `-z i`: skip products when a reaction fails or a later intermediate does not
  have an acceptable match. Unknown reagent identifiers remain errors.
* `-l`: reduce reagents to their largest fragment before searching for embeddings.
* `-g ...`: standardize reagents before searching for embeddings.
* `-L`: reduce the final product to its largest fragment.
* `-I`: remove isotopic labels from the final product.

Reagent reduction precedes standardization. `-l` and `-L` are independent.
Earlier versions inadvertently applied product reduction with `-l`, ignored
`-L`, and did not apply reagent preprocessing. Those defects are corrected.

## Output and product records

Output is SMILES by default. Use `-o <type>` for another molecule format and
`-S <stem>` for an output file. Product names combine the scaffold name with
selected sidechain names, including embedded reagent names, in reaction order.
A modifier with no sidechains contributes its reaction name.
Use `-W <separator>` to change the default separator, ` + `.

`-Y proto` reads each product record as a single-line
`MakeTheseMoleculesData.Product` textproto:

```text
reagent: "amine_17" reagent: "acid_42" name_stem: "series_A"
```

The optional `name_stem` is prepended to the assembled product name, separated
using the same separator. `-Y help` displays these options without requiring
input files.
