# Applying multiple reactions

`multiple_reactions` applies reaction textprotos to molecules. By default each
reaction is applied independently to the starting molecule and each distinct
product is written. Cumulative mode instead applies the reactions in order to
one working molecule and writes its final product.

```bash
multiple_reactions -R F:reactions -z w -S products input.smi
```

`-z w` preserves inputs that match none of the reactions. Without `-z i` or
`-z w`, an unmatched input is an error. `-z i` skips it instead. Products rejected
as duplicates or for invalid valence are not treated as unmatched inputs.

## Reaction files and lists

Repeat `-R reaction.rxn` to load multiple reaction textprotos, or use
`-R F:list` to read a list. Each nonblank, non-comment line is one complete
filename, so spaces within filenames are allowed without shell quotes:

```text
# Filenames relative to this list's directory.
remove_group.rxn
more reactions/remove_other_group.rxn
${LILLYMOL_HOME}/data/project_reactions/another.rxn
/absolute/path/to/reaction.rxn
```

Leading/trailing whitespace is ignored. Comment lines start with `#` after
whitespace; inline comments are not supported. Environment variables are expanded
before relative paths are resolved against the list's directory. Absolute paths
are used directly. Command-line reaction/list/config filenames also support
variable expansion. Undefined variables fail explicitly.

The reaction reader receives the owning reaction filename, enabling its normal
handling of relative `query_file` references. At least one reaction must be
loaded overall. `-G file` supports legacy reaction files.

`-R TFDATA:file` reads TFDataRecord-framed serialized `ReactionProto::Reaction`
messages. Truncated or corrupt records are errors, including errors encountered
after successfully reading earlier reactions. Relative query references use the
TFDataRecord filename as their owning file.

## Processing modes

| Options | Behaviour |
| --- | --- |
| Default | Apply each reaction independently at each initial embedding, writing unique products. |
| `-b` | For each reaction, start with its own copy of the input, apply the first match, re-search, and repeat until no matches remain. Write that reaction's final product. |
| `-x .` | Apply reactions cumulatively to one molecule in the supplied order, writing one final product. Atom removals and replacements automatically trigger re-searching after each transformation. |
| `-x rmat` | Cumulative mode, forcing re-searching for every reaction, including those without atom removals. |
| `-r N` | Ordinary enumeration: apply further reaction rounds to newly generated products, to depth N. Intermediate and deeper products are written. Cannot be combined with `-x`. |

Cumulative mode makes **one pass through the reaction list**. Each reaction's
re-search loop completes before the next reaction is considered; an earlier
reaction is not revisited if a later one enables it. In the unlikely event that
a further pass is needed, pipe the output into another invocation using the same
reaction list:

```bash
set -o pipefail
multiple_reactions -R F:reactions -x . -z w -q -V drop -S - input.smi |
  multiple_reactions -R F:reactions -x . -z w -q -V drop -S products -
```

`-z w` in both invocations preserves molecules that do not react on that pass.
The first invocation writes SMILES to stdout; the second reads them from stdin.
This performs two ordered passes, rather than repeating automatically until no
changes remain.

Repeated processing (`-b` or a cumulative re-search loop) fails if a transformation
fails, makes no structural progress, revisits an earlier structure, or still has
matches after 100 transformations for that reaction. The tool reports the reaction
and molecule rather than silently returning a partial product or looping.

```bash
# Remove every applicable instance, then apply subsequent reactions.
multiple_reactions -R F:reactions -x . -z w -q -V drop -a -S transformed input.smi
```

`-a` appends applied reaction names. `-p` additionally writes the preprocessed
starting molecule. With `-p -z w`, an unchanged molecule is written once.
`-q` suppresses no-match warnings.

Ordinary enumeration suppresses duplicates across the run using LillyMol unique
SMILES, including products equal to an input already encountered. Cumulative mode
preserves one record per reacting input, even when distinct inputs converge to
the same product. Apply [unique_molecules](unique_molecules.md) separately if
those records should be collapsed.

## Reagent libraries and configuration

Fixed sidechain reagents embedded in a reaction are supported. To provide external
sidechain libraries, use a `multiple_reactions.Options` textproto with `-C`:

```textproto
rxn {
  proto_reaction_file: "reactions/substitute.rxn"
  sidechain_file: "reagents/amines.smi"
}
```

The reaction and reagent paths are relative to the configuration file, with
environment-variable expansion. Supply one sidechain file for each sidechain
requiring a library, in sidechain order; fixed single-reagent sidechains do not
consume a filename. Missing/excess files and sidechains without reagents are
reported before molecule processing.

Reactions with multiple reagent choices enumerate those choices independently
for each reaction. Further reaction combinations are controlled by `-r`; they
are not generated implicitly. Multiple reagent choices cannot be combined with
`-b` or `-x`, because choosing a single cumulative product would be ambiguous.
Configuration-loaded reactions receive the same matching and reagent validation
as directly loaded reactions.

The existing protobuf reader also accepts a `.json` configuration, using
protobuf JSON field names, without an additional JSON library. For example:

```json
{
  "rxn": [
    {"protoReactionFile": "boc.rxn"},
    {"protoReactionFile": "fmoc.rxn"}
  ],
  "applyAllReactionsToReagent": true
}
```

Pass this with `-C configuration.json`; reaction filenames are relative to the
configuration file. A plain `-R F:list` is sufficient when only an ordered list
of reactions is needed.

The configuration also accepts `apply_all_reactions_to_reagent: true` for
cumulative mode and `reaction_contains_atom_removals: true` to force re-searching.
See [multiple_reactions.proto](../../src/Molecule_Tools/multiple_reactions.proto).

## Molecule handling and output

- `-g all` applies chemical standardisation before reaction processing.
- `-l` selects the largest fragment before processing.
- `-c` removes input chirality; otherwise it is retained subject to the reactions.
- `-i smi` explicitly selects the input format, including for nonstandard suffixes.
- `-o` selects output formats; the default is SMILES. `-S` supplies the output stem;
  `-S -` writes to stdout.
- `-V drop` discards invalid-valence products in all processing modes.
- `-V stem` instead writes discarded products to `stem.smi`.

Rejection output cannot overwrite a molecule input or collide with a normal
output file, including through filesystem aliases. Input parse failures and
output write/flush failures produce a nonzero exit status. A processing failure
may leave earlier successfully written products in the output; check the return
code before accepting a run as complete.

Regression coverage is under
[src/test/multiple_reactions](../../src/test/multiple_reactions/).

### Marking changed molecules

`-J 'appchanged= DEPROTECTED'` appends ` DEPROTECTED` to the name of each
product whose unique SMILES differs from the preprocessed starting molecule.
The string is appended verbatim, so include any desired separator. It is added
once at output, including with recursion or cumulative processing. Unchanged
molecules and starting molecules written with `-p` are not marked. This can be
combined with `-a` to retain reaction names as well.

### Common deprotections

The distributed [deprotection catalogue](../../data/deprotection/README.md)
contains Boc, Fmoc, Cbz, tert-butyl ester, benzyl ester, benzyl ether, and
triorganosilyl ether removal reactions. For example:

```bash
multiple_reactions -R F:"${LILLYMOL_HOME}/data/deprotection/REACTIONS" \
  -x . -z w -q -V drop -J 'appchanged= DEPROTECTED' -S deprotected input.smi
```

The `deprotect.sh` wrapper supplies these defaults and writes SMILES to stdout:

```bash
deprotect.sh --help
deprotect.sh input.smi > deprotected.smi
deprotect.sh --disable cbz --disable benzyl_ether -S products input.smi
```

Help and `--list` discover the reaction identifiers and descriptions from the
catalogue. `--disable` accepts repeated options or comma-separated identifiers.
Other arguments pass through to `multiple_reactions`. See the catalogue for
matching scope and limitations.
