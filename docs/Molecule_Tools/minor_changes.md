# minor_changes

## Objective

This tool uses rule based transformations to make small changes to starting
molecules. The most common usage is to help fill out an SAR around
a set of active molecules. The transformations applied might
include adding small fragments, removing CH2 groups, changing
a substitution pattern, etc... Since it applies all available
transformations exhaustively, potentially large numbers of molecules
can be formed.

Taking the default (no configuration file and no transformation options),
which turns on the built-in transformations described below, and which operates
on all possible sites in the starting molecule
```
minor_changes file.smi > file.variants.smi
```
generates 31k molecules from a starting set of 1000 in 1.2 seconds.

The built-in default enables `single_to_double_bond`, `double_to_single_bond`,
`unspiro`, `make_three_membered_rings`, `change_carbon_to_nitrogen`,
`change_carbon_to_oxygen`, `change_nitrogen_to_carbon`, `insert_ch2`,
`remove_ch2`, `destroy_aromatic_rings`, `destroy_aromatic_ring_systems`,
`swap_adjacent_atoms`, and the fragment transformations `add_fragments`,
`replace_terminal_fragments`, `replace_inner_fragments` and `insert_fragments`.
The fragment transformations produce nothing unless fragments are supplied with
`-F` or `-C`. The default does not enable `destroy_amide`, `fuse_biphenyls`,
`swap_adjacent_aromatic_atoms` or `remove_fused_aromatics`; these are turned on
only through a `-C` configuration, as in the example below. The shipped
configuration `data/minor_changes/minor_changes.textproto`, used by
`minor_changes.sh`, sets `destroy_aromatic_rings: false`, which differs from the
built-in default of true.

The rules applied can be controlled via a configuration file, which will
also enable specification of fragments to be added, and reactions to be
performed. A shell script [minor_changes.sh](../../contrib/bin/minor_changes.sh)
invokes the executable with all options turned on, as well as making
available some reaction based transformations, as well as a small
fragment library (60 functional groups, max 3 atoms). Given
1000 random starting molecules the tool generates 337k new molecules in about
15 seconds using that configuration file.

Obviously if a larger fragment library is used, those number can increase
dramatically - see below for how to generate fragment libraries.

The reactions specified with the script include a number of common
isostere type transformations. More could be added - definitely open
to ideas... Reactions in the [medchem wizard](/data/MedchemWizard) tool
could also be used here.

The tool struggles with chirality and needs fixes to make that robust.
For now, the safest thing to do is remove chirality from your input
molecules via the -c option.

## Command line options

```
minor_changes [options] file.smi ... > file.variants.smi
```

The input type comes from the file suffix unless `-i` is given. Each product is
written as its SMILES, the parent name, and a product number counting from 0
for each parent:
```
C=CC propane.0
C1CC1 propane.1
```

Options accepted by the tool:

* `-C <fname>` textproto `MinorChangesData` configuration, see Specifics. It is
  read before the other options, so command line options override it.
* `-F <fname>` monovalent fragment file from `get_substituents -S`. May be repeated.
  Used by the fragment transformations.
* `-B <fname>` bivalent fragment file from `dicer -B fragstat=`. May be repeated.
* `-P <atype>` atom typing, for example `UST:AY`. Must match how the fragment
  files were built.
* `-u <n>` minimum support. Fragments with fewer exemplar molecules (the `n:`
  value in the fragment file) are skipped, with a message.
* `-M <n>` soft limit on products per starting molecule. Overrides `max_variants`
  in `-C`. Zero is unlimited.
* `-s <smarts>` atoms that may change. May be repeated. See Atom selection.
* `-q <fname>` atoms that may change, given as a query file (textproto), for
  example `data/queries/CD4CD3H.qry`. See Atom selection.
* `-n <smarts>` atoms that must not change. Applied after `-s` and `-q`.
* `-x` remove isotopes from the products, including isotopic labels from fragments.
* `-p` also write the parent. Before each parent's products a line
  `parent_smiles parent_name count` is written, so the output format changes.
* `-c` remove chirality from the input molecules, and from fragments read with `-F` or `-B`.
* `-l` strip to largest fragment. This is already the default, see below.
* `-g <spec>` chemical standardisation of the input molecules before generation,
  for example `-g all`.
* `-T E1=E2` element transformation of the input molecules before generation.
  `-T help` describes the syntax.
* `-A <type>` aromaticity model, for example `-A D` (Daylight), `-A P` (Pearlman),
  or `-A PUBCHEM`.
* `-E <spec>` element table options, processed by the shared `process_elements`
  code, for example `-E autocreate`.
* `-i <type>` input file type, for example `-i smi`.
* `-v` verbose. A summary of transformations is written to stderr at the end.

### Largest fragment

Without `-l` each input molecule is reduced to its largest fragment, and
`Default is to reduce to largest fragment` is written to stderr once at startup.
`-l` gives identical output, so it has no effect. There is no option to keep
all fragments of the input.

## Details

The tool is designed for making minor modifications to an existing molecule,
using simple transformations, as well as externally derived fragments.  Many
attempts are made to have it generate plausible molecules, so the results should
mostly be reasonable, but this is definitely not guaranteed.  Passing the
results through a synthetic feasibility assessment would generally be desirable. 
Experience says that this may eliminate a significant fraction of what is
generated, but this is obviously very dependent on the parameters selected and
the starting molecules.

## Complementary Tools
`ring_replacement` can be used for exploring different substitution patterns
in rings. By default, `minor_changes` does not swap atoms in an aromatic ring. Pipe
the output from `ring_replacement` to this tool in order to explore
further variants involving different ring atom arrangements.

[substituent_identification](substituent_identification.md) can perform 
sidechain replacements of varying precision.

[random_molecular_permutations](random_molecular_permutations.md) also contains
various transformations, possibly not as well developed as in minor_changes,
but which can often generate interesting modifications of a starting structure.

[smiles_mutation](/src/Molecule_Tools/smiles_mutation.cc) performs random string based transformations
on smiles strings, attempting molecule interpretation on the resulting strings.
Most strings generated are invalid.

[SAFE](SAFE.md) provides a very flexible and powerful means of generating
molecular variants. Although a newer tool, developed after the publication
of SAFE, it is probably the most 'interesting' de-novo generator in LillyMol.


## Specifics.
The tool is complex, with a lot of choices made about how it behaves. For
that reason, the primary means of communicating with the tool is via a
`minor_changes_data::MinorChangesData` text proto, which is specified via the
`-C` option.

Here is one that I have found useful for testing.
```
# Allow removal of fragments containing as many a 3 atoms
remove_fragment: [1, 2, 3]
# Avoid excessive numbers of products for any starting molecule.
max_variants: 10000
# Running with atom typing is generally recommended
# This type contains the element and whether it is aromatic or not.
# This must be the same as what was used to build the library fragment files.
atype: "UST:AY"
# Do not use rare fragments. Helps cut numbers too.
# in this example, prefer setting library size
# fragment_support: 10

# Turn on all transformations

add_fragments: true
replace_terminal_fragments: true
single_to_double_bond: true
double_to_single_bond: true
unspiro: true
make_three_membered_rings: true
change_carbon_to_nitrogen: true
change_carbon_to_oxygen: true
change_nitrogen_to_carbon: true
insert_ch2: true
remove_ch2: true
destroy_amide: true
destroy_aromatic_rings: true
destroy_aromatic_ring_systems: true
swap_adjacent_atoms: true
swap_adjacent_aromatic_atoms: true
insert_fragments: true
replace_inner_fragments: true
fuse_biphenyls: true
remove_fused_aromatics: true

# These substantially cut the run time.
max_fragment_lib_size: 100
max_bivalent_fragment_lib_size: 200
```
The proto definition is [GitHub](../../src/Molecule_Tools/minor_changes.proto)

## Atom selection

`-s <smarts>` identifies atoms eligible for changes. `-q <fname>` does the same
from a query file: it takes the name of a textproto query file such as
`data/queries/CD4CD3H.qry`, not a SMARTS string. Do not prefix the file name with
`F:`, which instead names a file that lists query files. The shared query parser
also accepts a `SMARTS:` prefix, but `-s` is the simpler way to give SMARTS.
Configuration files can use `only_process_query`, for example `"SMARTS:[C]"`.
With no positive selection queries, all atoms allowed by the normal chemical
eligibility rules are considered. Positive matches are intersected with those
eligibility rules.

`-n <smarts>` and the configuration's `do_not_process_query` protect matched
atoms. They may be used alone; unmatched atoms remain eligible. Exclusions take
precedence over positive selections. An unmatched positive selection produces
no variants for that input molecule.

External reactions require every atom in the query embedding to be eligible;
this conservatively protects matched context atoms as well as changed atoms.
Fused-ring removal requires eligibility of the ring being removed, and inner
fragment replacement also checks the atoms along the removed path.

## External reaction files

`reaction` entries name scaffold-only textproto reactions. Relative reaction
paths are resolved first against the configuration directory, with the working
directory as a fallback. `file_of_reactions` paths follow the same rule; entries
inside such a file are resolved against the list's directory. Environment
variables are expanded, and blank lines and comment lines in lists are ignored.
Queries referenced by a reaction are resolved against the reaction's directory.

Invalid configuration queries or unreadable/invalid reaction files are errors,
not successful runs producing zero products.

## Atom Typing.
If library fragments are being added, it is recommended that the tool be used
with atom typing enabled.  As seen in the proto above, I have been using
`UST:AY` which classifies atoms by their atomic number and aromaticity only. 
Other atom types would clearly be possible.

The reason to use atom types in the library is that ensures that the
fragment is joined to an atom similar to the atomic context from
which it was extracted. For example a phenolic Oxygen atom would
record an atom type of `aromatic carbon`, and so that particular
oxygen would only be attached to aromatic carbons. There will be
other single atom oxygen fragments that record that they were 
attached to an aliphatic carbon... This should contribute to better
fragment generation.

### Inputs
There are two kinds of external structure files that can be provided, which
provide fragments of various kinds.

* Monovalent Substituents/Replacements
* Bivalent  Substituents/Replacements

Monovalent fragments are joined to atoms with complementary atom types
that have an available Hydrogen atom; `add_fragments` directive.

Monovalent fragments can also replace an existing substituent of size
specified with the `remove_fragment` directive. The
existing terminal group is removed, and the fragment joined, if the
atom types match, to the join point.  `replace_terminal_fragments` directive.

Bivalent fragments can have either 1 or 2 attachment points. If there is
a single attachment point, it is inserted between two atoms, and each of
those two atoms bond to the same atom in the fragment. If there are two
attachment points, a bond in the parent molecule is selected and removed.
The bivalent fragment is inserted by bonding (in both directions) to the
remaining atoms in the parent.

You can limit the number of library items used via the `max_fragment_lib_size`
and `max_bivalent_fragment_lib_size` values in the proto. This can
substantially cut run times, but at the expense of not producing what might
be quite plausible variants.

## Generating Library files.

Skip if you just want to use the tool. But if you find you are getting
too many molecules generated, this is likely the cause.

The tool reads modified `dicer_data::DicerFragment` protos. The modification
is that the smiles is written as the first token on the line, folowed by the
proto. This has the desirable effect of making the file readily processed by
all standard tools, at the cost of requiring special processing in order
to read the proto.

It is possible that `dicer` could generate both the monovalent and the
bivalent substitunts, here I show using `get_substituents` and `dicer`,
although it should be noted that if you need to run `dicer` in order to 
get bivalent fragments, you get the substituents essentially for free
during that run.

If you just care about between ring linkers, you might be able to use 
get_linkers in order to generate bivalent linkers.

### Monovalent Fragments
Use `get_substituents` to extract fragments from known collections. In this
invocation, we are looking for fragments with a max of 3 atoms.
```
get_substituents -s '*' -M 3 -n -P UST:AY -S S3.txt -v chembl.smi proprietary.smi ...
```
The smarts `*` means any atom, so we look for all contexts for substituents.
The fragments are written to the file named by `-S`; nothing is written to
stdout. Pass that file to `minor_changes` with `-F`, and use the same atom
typing with `-P`:
```
minor_changes -F S3.txt -P UST:AY file.smi > file.variants.smi
```

The resulting file S3.txt might look like
```
O=[3038NH] iso: ATYPE smi: "O=[3038NH]" par: "CHEMBL9804" nat: 2 n: 567 
ON=[6007CH2] iso: ATYPE smi: "ON=[6007CH2]" par: "CHEMBL101180" nat: 3 n: 105 
Br[21001CH]=C iso: ATYPE smi: "Br[21001CH]=C" par: "CHEMBL17255" nat: 3 n: 2 
[3001NH3] iso: ATYPE smi: "[3001NH3]" par: "CHEMBL153534" nat: 1 n: 316390 
[24001CH]#CC iso: ATYPE smi: "[24001CH]#CC" par: "CHEMBL3350642" nat: 3 n: 2 
F[9001CH2]N iso: ATYPE smi: "F[9001CH2]N" par: "CHEMBL3897128" nat: 3 n: 1 
```
Each line is a SMILES, followed by the fragment's record. The isotopes in the SMILES are the atom types
of the atoms to which these fragments used to be attached. These numbers of
course make no sense on their own. If curious, use `fileconv` to get molecules
labelled by atom type
```
fileconv.sh -I atype -Y atype=UST:AY -S - file.smi
```
which specifies an atom typing of `UST:AY` and that the isotopic label is
the atom type. This will show that isotope 3001 corresponds to an
aliphatic Carbon atom. Normally you will not need to pay any attention
to these numbers, just use the atom type specification.

If I were to make the atom typing more precise, the next step would be
to differentiate saturated from unsaturated atoms, `UST:ABY`.

`get_substituents` is way faster than `dicer`, processing both ChEMBL and
the corporate collection in about 4 minutes, whereas `dicer` takes close to
an hour to do the same molecules.

Do any further filtering on this file to eliminate fragments you do not want.
Ordinary text tools such as `grep -v` are sufficient for this.

### Bivalent Fragments
`dicer` can be used to generate bivalent (and monovalent) fragments. A typical
usage might be
```
dicer -c -P UST:AY -B nooutput -B nbamide -B brcb -X 500 -M 4 -I atype -z i -B smiles_proto -B fragstat=fragstat_atype.txt chembl.smi ...
```
The fragments are written to the file named by `-B fragstat=` (here
`fragstat_atype.txt`). `-B smiles_proto` writes them in this SMILES-first form,
and `-B nooutput` suppresses the diced fragment output. Pass the file to
`minor_changes` with `-B`, and the same atom typing with `-P`:
```
minor_changes -B fragstat_atype.txt -P UST:AY file.smi > file.variants.smi
```
The output from this might look like
```
[9001NH2]CC[3038NH2] smi: "[9001NH2]CC[3038NH2]" par: "CHEMBL22077" nat: 4 n: 222 
[3038SH][9001NH][3038CH3] smi: "[3038SH][9001NH][3038CH3]" par: "CHEMBL53051" nat: 3 n: 10 
[3038CH3][6007CH]1[9001CH2]C1 smi: "[3038CH3][6007CH]1[9001CH2]C1" par: "CHEMBL1370756" nat: 4 n: 5 
F[3001CH2][9001CH3] smi: "F[3001CH2][9001CH3]" par: "CHEMBL1822932" nat: 3 n: 6 
[6007CH2]=[6007CH]C smi: "[6007CH2]=[6007CH]C" par: "CHEMBL75824" nat: 3 n: 120 
[3038CH3][6007CH2][3038CH3] smi: "[3038CH3][6007CH2][3038CH3]" par: "CHEMBL11390" nat: 3 n: 92 

```
Again, this almost certainly needs to be filtered to remove fragments
not wanted in enumerated variants. Ordinary text tools such as `grep -v` are
sufficient for this.

There will also be fragments that do not have a free hydrogen atom on the
labelled atom. This is usually because of Sulphur atoms, which have a variety
of valence states, for example `O=[9001S]=O`. Filtering of the kind described
above will get rid of these.

Note too that the protos also include the number of exemplar molecules. At run
time the `-u` option can be used to impose a support requirement on the
libraries being read, which can significantly reduce the numbers. You will
see messages about failure to build a fragment for those fragments falling
below the support requirement.

## Details
Internally the tool defines several kinds of molecular transformations
which are applied exhaustively to all plausible atoms. For example the
transform Carbon to Nitrogen transformation can only be applied
to Carbon atoms. But in order to avoid creating implausible molecules, it
will not change a Carbon to
a Nitrogen if the Carbon atom already has a heteroatom attached.

The transformations are ordered so that those which can generate the
largest numbers of variants are done last, so that if you impose
a limit on the number of variants per starting molecule, the most
prolific variants are done last.

The product limit is intentionally **soft**. `-M N` overrides `max_variants` in
the configuration file, and zero means unlimited. The tool checks the count
periodically, between transformations or groups of fragment operations, rather
than after every product. A completed transformation can therefore take the
count beyond the requested limit. The overshoot depends on the transformation
and fragment-library sizes; this is an output-size control, not a request for
an exact number of products. For example, promoting single bonds in octane can
produce four distinct products even with `-M 1`.

More information about the transformations are in the [proto](../../src/Molecule_Tools/minor_changes.proto)

## Python interface

The nanobind module exposes `lillymol.MinorChanges`. Its default configuration
requires no fragment files or reaction libraries:

```python
from lillymol import MinorChanges, MolFromSmiles

mol = MolFromSmiles("CCC propane")
generator = MinorChanges()
products = generator.generate(mol)

for product in products:
    print(product.smiles(), product.name())
```

The explicit Python defaults enable carbon-to-nitrogen and carbon-to-oxygen
changes, methylene insertion, and methylene removal, with a soft product limit of
1,000. Existing chemical eligibility checks apply. These defaults are deliberately
smaller than the CLI defaults: they do not enable bond-order changes, aromatic
ring destruction, ring removal, or fragment-library operations.

The constructor accepts keyword arguments:

```python
generator = MinorChanges(
    config_file="changes.textproto",  # Omit or use None for Python defaults.
    max_variants=5000,                 # Optional override; 0 means unlimited.
    remember_products=True,            # Default False.
)
```

A supplied file replaces the Python default configuration. If `max_variants` is
omitted, the value in that file is retained; an absent or zero value means
unlimited under the C++ rules. The override remains a soft limit: a completed
transformation can exceed it. The valid override range is 0 through 4,294,967,295.

Supplied configurations must explicitly enable at least one supported
transformation. Empty files, comments-only files, configurations containing only
limits or other settings, and configurations that enable only fragment operations
without supplying fragments are rejected. This prevents an empty configuration
from silently activating the broader C++ defaults. A valid configuration that
finds no eligible transformations in a particular molecule returns an empty list.

Configuration files can include the proto's inline `fragment` and
`bivalent_fragment` SMILES, atom typing, atom-selection queries, and external
reactions. Relative reaction and reaction-list paths follow the rules above.
The CLI's separate `-F` and `-B` fragment-file arguments are not exposed by this
initial Python interface. Configuration is fixed at construction; create a new
generator to use a different configuration.

### Duplicate cache

Each generator has one structural-identity cache. Duplicate products within a
call are always suppressed. The mode is selected at construction:

- `remember_products=False`: clear the cache at the start of each generation
  call. Repeated calls with the same molecule independently return the same
  products. A structure processed as a previous parent can subsequently be
  generated from another parent.
- `remember_products=True`: retain identities across calls. Products already
  encountered by that generator are suppressed. Parents entering generation
  are also cached, so previously processed parents cannot subsequently appear
  as products. The cache can grow substantially during long enumerations.

```python
mol = MolFromSmiles("CCC propane")
generator = MinorChanges(remember_products=True)
first = generator.generate(mol)
assert generator.generate(mol) == []

print(generator.molecule_cache_size())  # Includes cached parents and products.
generator.clear_molecule_cache()
assert generator.molecule_cache_size() == 0
again = generator.generate(mol)
assert len(again) == len(first)
```

`generator.remember_products` is a read-only Boolean property. The mode cannot
be changed by an argument to `generate()`. `clear_molecule_cache()` clears only
structural identities: configuration, loaded libraries, queries and statistics
remain intact. With nonpersistent caching, `molecule_cache_size()` describes the
latest call's cache; clearing explicitly is optional because the next call clears
it anyway. Inputs with no eligible atoms can leave the cache empty.

### Inputs, results and errors

`generate(molecule)` leaves the input atoms, bonds, stereochemistry, isotopes and
name unchanged. Derived information such as aromaticity and canonical SMILES may
be calculated. No unconditional parent copy is needed, and no preprocessing is
performed: apply standardisation, largest-fragment reduction, or chirality
removal explicitly before generation if required. In particular, Python does
not apply the CLI's default largest-fragment reduction.

The result is a Python list of independently owned `Molecule` objects. Product
pointers are transferred through `std::vector<std::unique_ptr<Molecule>>`;
molecule contents are not copied to construct the return list. Products remain
valid after the parent or generator is deleted or the cache is cleared. They
initially retain the parent name; assign new identifiers in the caller when
needed. Changing one product does not change another product or its parent.

An unreadable primary configuration file raises an `OSError` subclass such as
`FileNotFoundError`. Invalid configurations (including invalid referenced
reactions or queries), invalid overrides and empty input molecules raise
`ValueError`. An internal generation failure raises `RuntimeError`. Error
handling is in the binding; the C++ backend continues to return status codes.

Use generator instances sequentially. This initial binding keeps the Python GIL
during generation and does not expose mutable configuration or concurrent
processing on a generator.

## Limiting molecular formula changes

Use `-f <n>` to reject products whose formula difference from the preprocessed
starting molecule exceeds the nonnegative integer `n`:

```shell
minor_changes -C config.textproto -f 4 input.smi > products.smi
```

The equivalent config field is `max_formula_difference: 4`; command-line `-f`
overrides that field. Omitting both leaves the filter disabled. The config field
also applies when using the Python binding.

This uses the same `MFormula::Diff` measure as `ring_replacement` and
`medchemwizard`: the sum of absolute differences in count categories, including
aromatic versus aliphatic elements, ring atoms and counts of atoms bearing
hydrogen. It is not simply a difference in molecular weight or total atom count.
A value of zero permits unchanged count categories, including isomeric changes;
values of one are also accepted. The reference is reset for each starting molecule.
Products are checked after valence validation and before duplicate registration,
so rejected products do not enter the molecule cache. Verbose output reports how
many products were discarded for formula difference.
