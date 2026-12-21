# SAFE

`mol2SAFE` prepares molecules and a fragment library; `safe_generate` uses them to
make molecules by replacing fragments or exchanging fragments between parents.
You can restrict the fragments that change, control how much they differ, and
filter the resulting products.

## Quickstart

This small example exchanges fragments between an ether and an amine:

```shell
printf 'CCOC ether\nCNC amine\n' > molecules.smi

mol2SAFE -c -l -g all -I 7 -M 16 -M maxnr=9 \
  -S library.textproto molecules.smi > molecules.safe.smi

safe_generate -j 7 -I -e 20 -L library.textproto \
  molecules.safe.smi > products.smi
```

The producer writes two different formats:

- `molecules.safe.smi`: one SAFE SMILES and identifier per line, used as the
  parent input to `safe_generate`.
- `library.textproto`: one `dicer_data::DicerFragment` textproto per line, used
  with `safe_generate -L`. It is not a SAFE SMILES file or one multiline proto.
  Blank lines and standalone comment records are not accepted in this library.

The products include ethylmethylamine from the ether. `-j 7` must match the
producer's `-I 7`; the generator's separate `-I` removes attachment labels from
ordinary product SMILES. `-e 20` allows up to 20 accepted products **per parent
per library**, not necessarily 20 products in total.

Use a larger, relevant collection to build a more varied library. Parents can
come from a different collection, provided both are prepared with compatible
attachment labels. Preprocess with `mol2SAFE`, including `-c`, `-l`, `-g` and
`-T` as needed; those transformations are not supported by `safe_generate`.

## De-Novo Generation

At least one generation mode is required:

| Mode | Selection | Accepted-product limit | Requirements |
| --- | --- | --- | --- |
| `-n N` | Random library replacements | Up to N per retained parent, across libraries | At least one nonempty library; N must be positive |
| `-e N` | Each library entry at every eligible parent fragment with the same connection count | Up to N per parent per library; `-e 0` is unlimited | At least one library |
| `-b N` | Exchange fragments between randomly chosen parent records | Up to N across the entire input set | At least two retained parents; N must be positive; no library required |

These limits count accepted, previously unseen products. Rejected candidates,
unchanged-parent products and duplicates do not consume them. Requested counts
are upper bounds, not guarantees:

- `-n N` makes at most `10 * N` attempts per parent.
- `-b N` makes at most `50 * N` attempts across the input set.
- `-k K` stops after K consecutive unsuccessful attempts, resetting after each
  accepted product. It applies separately to each parent's random generation,
  or to the whole breeding loop. `-k 0` disables this early stop, but **does not
  remove the hard attempt limits**. It does not affect exhaustive enumeration.

For example:

```shell
safe_generate -j 7 -I -n 1000 -k 2000 -L library.textproto \
  molecules.safe.smi > random.smi

safe_generate -j 7 -I -b 1000 molecules.safe.smi > bred.smi
```

Modes can be combined. They run in the order **random, breeding, exhaustive**,
regardless of command-line order, and share one duplicate cache across all
parents and libraries. A later mode may therefore produce fewer additional
products. Libraries specified by repeated `-L` options or the configuration are
combined as a list. Random generation chooses a library uniformly, then samples
uniformly among its entries with the required connection count and allowed atom
count. The library's prevalence field, `n`, does not weight selection.

Exhaustive generation covers fragment choices and eligible source fragments;
it does not enumerate all permutations of attachment points or recursively
modify its own products.

## Preparing SAFE input

SAFE uses SMILES ring labels to connect dot-separated pieces. For example,
`C1.C1` represents ethane: the matching labels form a bond between the carbons.
LillyMol uses labels **10–99** for SAFE connections, reserving single-digit labels
for ordinary internal ring closures. For dimethyl ether, `mol2SAFE -I 7` writes:

```text
[7C]%10.[7O]%11%10.[7C]%11 ether
```

Here the oxygen has two external connections. `safe_generate` reconstructs the
molecule, replaces fragments by matching connection labels, and recomputes
implicit hydrogens for the product.

For a larger collection, a typical preparation is:

```shell
mol2SAFE -v -c -l -g all -I 7 -M 16 -M maxnr=9 \
  -M maxringsys=7 -S collection.lib.textproto \
  collection.smi > collection.safe.smi
```

The optional `-M maxringsys=7` check is described below. Other useful producer
options are:

| Option | Meaning |
| --- | --- |
| `-I ISO` | Apply a fixed isotope to cut-bond endpoints; recommended for `safe_generate` |
| `-S FILE` | Write the line-oriented fragment library |
| `-M N` | Accumulate library fragments with at most N atoms; N must exceed one |
| `-M maxnr=N` | Accumulate library fragments with at most N non-ring atoms |
| `-c`, `-l`, `-g ...`, `-T ...` | Remove chirality, select the largest fragment, standardise, or transform elements before fragmentation |
| `-y` | Reuse SAFE connection numbers where possible |
| `-z` | Skip invalid input structures rather than stopping |

The `-M N` and `-M maxnr=N` limits affect **library accumulation**, not which
fragments appear in parent SAFE output. The generator has its own fragment-size
limits. Molecules with no remaining breakable bonds are skipped.

The producer also offers atom typing with `-P`, but `safe_generate` does not
enforce atom-type compatibility at joins. Use fixed `-I` labels for the workflow
above. For the producer's round-trip diagnostic, `-t` currently needs `-p` to retain
the reference parent. Use `-c` and omit `-I`/`-P` for that check. The `-p` option
also adds parent records to output. Do not mix those diagnostic records into a
normal SAFE parent file.

### Preserve a labelled region or matched bonds

Use `-k ISO` to protect a bond when **both endpoints already carry isotope ISO**:

```shell
mol2SAFE -k 13 -I 7 -S library.textproto labelled.smi > labelled.safe.smi
```

A boundary bond with only one labelled endpoint can still be cut. ISO must be a
single positive isotope number. This shortcut uses direct isotope comparisons,
without a substructure search.

For more general protection, repeat `-Q`, using the standard query-file syntax:

```shell
mol2SAFE -Q PROTO:protect.textproto -Q 'SMARTS:COC' -I 7 \
  -S library.textproto input.smi > input.safe.smi
```

For every embedding, **all bonds between matched atoms** are protected. Thus
`COC` protects both C–O bonds; additional matched atoms are not merely context.
An embedding with fewer than two atoms protects no bonds. Queries matching
nothing leave the normal fragmentation rules in place.

Query and isotope protection are combined, including for cuts nominated by the
fragmenter's CF3 rule. They are evaluated after preprocessing and before any
bonds are removed or attachment isotopes assigned. New labels from `-I` or `-P`
cannot therefore protect later cuts accidentally. Original labels survive on
unmodified atoms; labels on cut endpoints can be overwritten.

These options protect bonds during conversion. They do not make the resulting
fragment immutable in `safe_generate`; use its `-Y`/`-N` selectors for that.

### Optional complexity and ring-number checks

`mol2SAFE -M maxringsys=N` skips molecules having more than N SSSR rings in any
one ring system. The limit is inclusive and **spiro-connected rings belong to
the same system**. N must be positive.

This qualifier also checks actual rendered fragments and SAFE output: internal
ring labels must be single-digit and SAFE labels must remain in 10–99. A rejected
parent contributes neither SAFE output nor fragment-library statistics, and
processing continues. `-v` reports excessive ring systems and unsafe numbering
separately. All these extra checks are disabled when this qualifier is omitted.

`safe_generate` rejects internal two-digit ring closures in fragments. The
extended `%(nnn)` syntax is unsupported. Its temporary library labels occupy
11–99, limiting a replacement fragment to 89 connections; the default `-a 10`
limit is much lower.

## safe_generate

Parent input is line-oriented SAFE SMILES followed by a space and a nonempty
identifier, not an SDF or a fragment proto. Multiple parent files are supported,
and `-` accepts stdin. Use `.smi` filenames, or specify `-i smi` for a differently
named text file. Products go to stdout. Use the commands without arguments for current usage
messages.

### Attachment isotopes and other molecular labels

Use `safe_generate -j ISO` with the **same positive value** used
for `mol2SAFE -I ISO`, both for the library and the parents. Choose a value absent from ordinary
molecular labels.

With `-j 7`, isotope 7 denotes attachments; isotopes such as 13 or 15 remain
significant molecular labels. `mol2SAFE` overwrites any original isotope at a
cut endpoint, so that original label cannot be recovered. Without `-j`, every
nonzero isotope is treated as an attachment label.

| Output option | Behavior |
| --- | --- |
| Default | Ordinary aromatic SMILES retaining isotope labels |
| `-I` | Remove attachment labels from ordinary product SMILES; with no `-j`, remove all isotopes |
| `-s` | Write SAFE product SMILES with connection labels and isotopes retained, even with `-I`; hydrogen counts reflect the validated product |
| `-p` | Write retained parents once, in their original SAFE form, before products in every mode |

Consequently, `-p` without `-s` mixes SAFE parents and ordinary product SMILES.
Product names contain provenance in the form
`parent_id %% donor_id.connections.atoms`. For library replacements, `donor_id`
is the library fragment's `par` value, not its file name.

### Configuration

`-C FILE` reads a multiline `safe_generate::Config` textproto. Save this example
as `generate.textproto`:

```text
max_atoms_in_fragment: 10
extra_atoms: 2
fewer_atoms: 2
extra_rings: 1
max_formula_difference: 3
max_distance_difference: 2
molecule_filter {
  max_natoms: 40
  max_nrings: 5
  max_rotatable_bonds: 10
}
```

```shell
safe_generate -j 7 -I -e 20 -L library.textproto -C generate.textproto \
  molecules.safe.smi > filtered.smi
```

The supported fields and their defaults are:

| Field | Default and meaning |
| --- | --- |
| `library` | Repeated library filenames, added to those from `-L`; relative paths use the working directory |
| `can_change` | Repeated query specifications; empty means all source fragments are eligible |
| `cannot_change` | Repeated query specifications excluding fragments; none by default |
| `ignore_molecules_not_matching_queries` | `false`; skip parents with no `can_change` match when true |
| `min_atoms_in_fragment` | `1`; positive minimum for both source and replacement fragments |
| `max_atoms_in_fragment` | No configured maximum; must be at least the minimum |
| `extra_atoms`, `fewer_atoms` | Each defaults to `0`; permitted growth and shrinkage of a replacement |
| `extra_rings`, `fewer_rings` | Each unrestricted when absent; maximum increase/decrease in SSSR ring count |
| `max_increase_ring_size`, `max_decrease_ring_size` | Each unrestricted when absent; change in largest SSSR ring size, using zero for a fragment without rings |
| `max_formula_difference` | Unrestricted when absent; maximum difference in the fragment count vectors described below |
| `max_distance_difference` | Unrestricted when absent; maximum change in minimum attachment distance for fragments with multiple connections |
| `discard_if_match` | Repeated product-rejection queries; none by default |
| `molecule_filter` | Optional nested [molecule filter](molecule_filter.md) requirements |
| `verbose` | `false`; `-v` takes precedence |
| `debug_breeding` | `false`; adds diagnostic parent/child records to stdout, including candidates later rejected by filters |
| `atom_type`, `etrans` | Unsupported; specifying either causes an error |

See the [configuration proto](../../src/Molecule_Tools/safe_generate.proto) for
field types and the [filter proto](../../src/Molecule_Tools/molecule_filter.proto)
for nested requirements. Libraries and query specifications from the command
line are added to those in the config. `-x extra=N`, `-x fewer=N` and `-f N`
override their corresponding config values; `-F FILE` replaces the configured
molecule filter.

A formula cutoff is not simply a limit on changed heavy atoms. The
[MFormula count vector](../../src/Molecule_Lib/mformula.h) distinguishes aromatic
and aliphatic C/N/O/S, counts other element categories, ring atoms, and atoms
bearing hydrogens in three categories. The absolute differences across
all counts are summed. Hydrogen-bearing atom counts are not total hydrogen
counts. `-f 0` requires the same vector, not structural identity. Formula,
atom-count, ring and distance limits are separate constraints.

Each omitted atom-count allowance is zero: setting only `extra_atoms` permits
growth but not shrinkage. In contrast, omitted ring-count allowances impose no
restriction. A zero ring, ring-size or distance allowance permits no change in
that quantity. Attachment distance is measured in bonds; two connections on the
same atom have distance zero.

### Multiple connections on one atom

New `mol2SAFE -S` libraries contain `ac` records for **every attachment atom**,
including those with one cut bond:

```text
smi: "[7OH2]" par: "ether" n: 1 ac { atom: 0 count: 2 }
```

`atom` is the zero-based atom ordinal when reading the stored `smi`, not a parent
atom number or an index in a separately canonicalized SMILES. Protobuf output
may omit `atom: 0`, its default value. This oxygen has two connections despite
being only one labelled atom; it can be replaced by a two-connection nitrogen.

When `ac` is present, it determines the attachment sites and multiplicities.
Other isotope labels do not create extra connections. Referenced atoms must
carry the isotope selected by `-j`, or a nonzero isotope without `-j`. Invalid
indices, duplicate records, zero counts and counts exceeding the available SAFE
labels are rejected while loading the library. Parent SAFE strings instead
identify sites from their actual connection labels.

Library accumulation distinguishes different multiplicities even when labelled
fragment SMILES are identical. Equivalent atom orderings and symmetric
arrangements are accumulated together. This uses a temporary dummy-decorated
canonical key; dummy atoms are not stored or added to products.

Older libraries without `ac` remain readable: each matching labelled atom means
one connection. They cannot recover missing multiplicities; regenerate them
with `mol2SAFE` when those replacements are needed. New fields require updated
binaries. A library record's `n` is the observed occurrence count, and `par`
identifies its first example parent.

### Candidate selection and input requirements

`-Y QUERY` selects whole fragments containing matched atoms; `-N QUERY` excludes
whole fragments containing matches, taking precedence over selection. Repeat
these options to supply multiple queries. They use the standard
[query specification syntax](tsubstructure.md), including `SMARTS:...` and
`PROTO:file.textproto`. The same eligibility rules apply to breeding donors.

A parent with no match to any `-Y`/`can_change` query is fatal unless `-z i` or the
corresponding config flag is used, in which case that parent is skipped. A parent
whose selected fragments are subsequently excluded or outside the size limits
can simply produce no products.

For example, change only fragments containing oxygen, skipping other parents:

```shell
safe_generate -j 7 -I -e 20 -Y 'SMARTS:[O]' -z i \
  -L library.textproto molecules.safe.smi > oxygen_changes.smi
```

Breeding prefers eligible donors with the smallest absolute atom-count
difference. Reservoir sampling gives all equally close candidates equal
probability, including equally close smaller and larger donors when both are
allowed. It uses one pass and constant extra memory.

Chemistry checks examine only **new single-bond joins** crossing from the inserted
fragment to the rest of its parent. They do not recheck internal library bonds,
unchanged parent bonds, or unrelated SAFE connections. Allowed joins are C–C,
C–N, C–O, C–F, C–S, C–P, P–O, aryl-carbon–Cl/Br/I, and S–N when S has at least
one S=O bond. Other new single-bond joins, including N–N, N–O, O–O and alkyl
C–Cl/Br/I, are rejected.

Valence checks, discard queries (`-X`/`discard_if_match`) and molecule-filter
requirements still examine the whole product. Queries and filters run before
`-I` removes labels, so their isotope constraints include attachment labels.
Use these filters when an undesired feature anywhere should reject a product.

Unchanged-parent products are discarded independently of `-I` and `-s`.
Different atom counts bypass this comparison; equal-sized products use a cached
parent identity with attachment labels removed and hydrogen counts normalized.
With `-j`, unrelated isotopes remain significant. The comparison is against the
parent being modified, not every starting molecule.

Duplicate detection stores accepted products only, across the whole invocation.
With `-I`, products differing only in the removed labels are written once.
Without `-I`, attachment labels can distinguish otherwise identical products.
The verbose `generated` count includes constructed candidates later rejected;
count product output records for the accepted total, excluding parent/debug
records when those options are enabled.

### Command-line reference

| Option | Meaning |
| --- | --- |
| `-C FILE` | Configuration textproto |
| `-L FILE` | Fragment library; repeatable |
| `-j ISO` | Attachment isotope, matching `mol2SAFE -I ISO` |
| `-I` | Remove attachment labels from ordinary product output |
| `-n N`, `-e N`, `-b N` | Generation modes and limits described above |
| `-a N` | Ignore library entries with more than N connections; default 10; does not constrain breeding |
| `-Y QUERY`, `-N QUERY` | Select or exclude whole fragments; repeatable |
| `-z i` | Skip parents with no selection-query match |
| `-x extra=N`, `-x fewer=N` | Override permitted fragment growth/shrinkage |
| `-f N` | Nonnegative formula cutoff, overriding config |
| `-X QUERY` | Reject matching whole products; repeatable |
| `-F FILE` | Product molecule-filter textproto, replacing the configured filter |
| `-s` | SAFE product output |
| `-p` | Write original SAFE parents once before products |
| `-k K` | Consecutive-failure cutoff for random generation/breeding; default 0 |
| `-v` | Verbose reporting |

### Additional libraries

Compatible `DicerFragment` textproto files can be supplied directly to `-L`;
there is no need to convert them to SAFE SMILES. For example, after installing or
unpacking the [distributed fragments](../../data/dicer_fragments/README.md):

```shell
mol2SAFE -c -l -g all -I 1 input.smi > input.safe.smi
safe_generate -j 1 -I -n 100 -x extra=2 \
  -L "$LILLYMOL_HOME/data/dicer_fragments/FRAG_1_3.textproto" \
  input.safe.smi > products.smi
```

These legacy fragments use isotope 1; choose matching parent labels. The selected
file contains three-atom, single-attachment fragments, so growth is allowed in
this example. They retain the old one-connection-per-labelled-atom convention.

Use repeated `-L` options for multiple libraries. Do not merge new SAFE libraries
solely by labelled SMILES: records with different `ac` counts are different
replacement fragments. The existing `dicer_fragments_collate` groups by `smi`
and does not preserve this distinction.

## Examples

Given CHEMBL444233:

![CHEMBL444233](Images/CHEMBL444233_parent.png)

and a fragment from CHEMBL493334, a possible product is:

![product](Images/CHEMBL444233____CHEMBL493334.1.6.png)

This replaces an aromatic ring with an aliphatic ring of the same size. The
available products depend on the library and configured constraints.

## Interesting Features

The source and replacement connection labels are paired in their order of
appearance in the fragment SMILES. For an asymmetric multi-attachment fragment,
this affects placement. Different stored orientations can produce different
results, but `-e` does not explicitly enumerate every attachment permutation.

`mol2SAFE` does not cut ring bonds, so these workflows reuse rings present in
parents or library fragments rather than constructing arbitrary new rings.

## Summary

Use small changes and relevant fragment libraries for conservative exploration;
allowing larger differences broadens the products. Fragment compatibility and
valid valence do not establish synthetic feasibility or medicinal-chemistry
suitability. Apply product queries, molecule filters or subsequent
[Lilly Medchem Rules](../../contrib/bin/Lilly_Medchem_Rules.sh) as appropriate.
For example, `discard_if_match: "SMARTS:[CH]=O"` rejects aldehyde products.

There is no built-in recursion. SAFE output can be fed into another invocation,
but each process has its own duplicate cache; products can recur across stages.

## Thoughts

This implementation uses SAFE string substitutions alongside molecule parsing,
validation and unique-SMILES comparisons. It demonstrates fragment recombination;
it is not a reaction-based synthesis planner.

The SAFE representation was described in *Gotta be SAFE: A New Framework for
Molecular Design*, Emmanuel Noutahi, Cristian Gabellini, Michael Craig, Jonathan
S.C Lim and Prudencio Tossou ([paper](https://arxiv.org/abs/2310.10773)).
