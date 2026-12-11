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

## Python interface

Import `MakeTheseMolecules` from `lillymol`. The constructor loads reactions;
`read_reagents` loads and matches the external reagent sets once. Subsequent
`make` calls reuse those molecules and cached embeddings:

```python
from lillymol import MakeTheseMolecules

maker = MakeTheseMolecules(reactions=["amide.textproto"], standardize=True)
counts = maker.read_reagents(["acids.smi", "amines.smi"])
product = maker.make(["acetic_acid", "ethylamine"], name_stem="batch")
if product is not None:
    print(product.smiles(), product.name())
```

The reaction used by the [working example](../../src/nanobind/examples/reactions/make_these_molecules.py)
places the acid in the scaffold, so its acid file comes first. The example
includes the reaction and both reagent files and can be run with:

```shell
$LILLYMOL_HOME/run_python.sh \
  $LILLYMOL_HOME/src/nanobind/examples/reactions/make_these_molecules.py
```

`reactions` accepts one filename or an iterable of filenames. Filenames can be
strings or `pathlib.Path` objects. Reactions are textproto by default; pass
`legacy=True` to read older MSI reaction files. A reaction sequence or one
reaction with several sidechains uses the same interface. Embedded reagents
consume neither a reagent filename nor an identifier.

Constructor keywords are fixed for the lifetime of the object:

| Keyword | Default | Effect |
| --- | --- | --- |
| `standardize` | `False` | Apply `-g all` standardization to external reagents before matching. |
| `largest_fragment` | `False` | Reduce external reagents to their largest fragment before standardization and matching. |
| `largest_product_fragment` | `False` | Reduce each final product to its largest fragment. |
| `remove_product_isotopes` | `False` | Remove isotopic labels from each final product. |
| `take_first_match` | `False` | Select the first embedding when an external reagent or later intermediate matches more than once. |
| `allow_nonmatching_reagents` | `False` | Retain unmatched external reagents; requesting them returns `None`. |
| `separator` | `" + "` | Separate name components, including an optional `name_stem`. |
| `legacy` | `False` | Read older MSI reaction files instead of textprotos. |

`read_reagents(filenames, *, file_type=None)` accepts filenames in external
reagent-set order, scaffold first, and returns a list of counts in that order.
For example, `[100, 250]` means 100 scaffolds and 250 external sidechain reagents.
File types are inferred individually from suffixes. Use
`file_type=lillymol.FileType.SMI` or `lillymol.FileType.SDF` to override this.
Successful loading fixes the reagent sets; failed loading can be retried.

`make(reagent_ids, *, name_stem="")` returns an independently owned `Molecule`,
or `None` if a selected reagent has no usable match or a reaction cannot make
the product. These chemical failures do not prevent subsequent requests.
Unknown identifiers raise `KeyError`, an incorrect identifier count raises
`ValueError`, and generation before loading reagents raises `RuntimeError`.
Setup errors such as duplicate identifiers or invalid reaction content raise
`ValueError`; missing or unreadable files raise `OSError` (including
`FileNotFoundError`). Identifiers must be strings.

The read-only properties `ready`, `number_reactions`, and `number_reagent_sets`
report setup state. `number_reagents(i)` gives the count in external set `i`,
with the scaffold at index zero. Counts include retained nonmatching reagents.
A product remains valid after its generator is deleted. Repeated requests
produce independent molecules and are not deduplicated. Calls retain the Python
GIL; the underlying generator is used sequentially.

## C++ library

The CLI calls `make_these_molecules::Generator`, declared in
[`make_these_molecules_lib.h`](../../src/Molecule_Tools/make_these_molecules_lib.h).
Link the Bazel target `//Molecule_Tools:make_these_molecules_lib` to use the
same implementation without command-line parsing or molecule output streams:

```cpp
make_these_molecules::Options options;
options.set_take_first_match(true);
make_these_molecules::Generator generator(options);

if (!generator.ReadReactions({IWString("amide.textproto")},
        make_these_molecules::ReactionFormat::kTextProto) ||
    !generator.ReadReagents({IWString("amines.smi"), IWString("acids.smi")})) {
  std::cerr << generator.last_error() << '\n';
  return;
}
auto result = generator.Make({IWString("amine_17"), IWString("acid_42")});
if (result._status != make_these_molecules::Status::kSuccess) {
  std::cerr << result._message << '\n';
  return;
}
// result._product is a std::unique_ptr<Molecule> owned by the caller.
```

Options are copied at construction. Changing the caller's `Options` object
does not invalidate cached embeddings. To enable chemical standardization,
configure a `Chemical_Standardisation` object and transfer its `std::unique_ptr`
via `SetStandardisation` before loading reagents. Replacing it after successful
reagent loading is rejected.

`ReadReactions` and `ReadReagents` return false on setup errors and set
`last_error()`. Failed loading attempts discard partially loaded data and may
be retried; successfully loaded reactions and reagent sets cannot be replaced.
File types are inferred separately for each reagent file unless an explicit
`FileType` is passed to `ReadReagents`.

`Make` distinguishes an unconfigured generator, incorrect identifier count,
unknown identifiers, nonmatching cached reagents, and reaction failures. Failed
results contain a diagnostic and no product. Whether to skip those failures is
the caller's decision; the CLI applies its `-z` options at this boundary.
Repeated requests produce independent molecules, with no deduplication. A
returned product remains valid after the generator is destroyed.

The library supports multi-sidechain reactions at any step. The CLI retains
its existing `-s` restriction. Calls on one generator must be sequential because
its reaction sites temporarily borrow the selected reagents. The generator
does not set global aromaticity or element configuration; those remain the
caller's responsibility. The Python interface above uses this same generator.
