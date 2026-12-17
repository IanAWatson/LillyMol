# trxn

`trxn` transforms molecules using a reaction specification. It can modify one
molecule or enumerate products from a scaffold and one or more reagent sets.
Sidechain reagents are loaded and matched once; scaffolds are streamed through
the reaction. This makes large enumerations efficient when the reagents and
reaction queries have been prepared carefully.

**Use native textproto reaction files for new work.** Direct SMIRKS support is
limited, but modern LLMs can translate SMIRKS into explicit LillyMol reaction
files, reducing what can otherwise be difficult manual bookkeeping. The
[SMIRKS translation workflow](#translating-smirks-with-an-llm) below describes
how to do this and validate the result.

- [Quick start](#quick-start)
- [Choosing a reaction format](#reactions), including [SMIRKS](#direct-smirks)
- [Matched atoms and component numbering](#matched-atoms)
- [Enumeration and memory](#combinatorial-generation)
- [Multiple matches](#multiple-matches): [scaffolds](#scaffold) and [sidechains](#sidechains)
- [Unreactive molecules](#unreactive-molecules)
- [Output](#output) and [product filtering](#output-filters-and-processing)
- [Command-line reference](#howto) and [miscellaneous options](#miscellaneous-options)
- [Reaction examples](#examples)
- [Troubleshooting](#troubleshooting)
- [Advanced directives](#advanced-reaction-directives), including [stereochemistry](#stereochemistry) and [3D](#3d)

For Python, see [Reactions in Python](../python/reactions.md). For the native
reaction language, see [Reactions as Protos](../Molecule_Lib/reaction_proto.md)
and the [proto definition](../../src/Molecule_Lib/reaction.proto).

## Quick start

These examples run from a directory containing the files shown. They use
`-S -` to write products to stdout; without `-S`, `trxn` normally creates
`trxn.smi`. Input is SMILES followed by an identifier.

### Transform one molecule

Save as `chlorine_to_fluorine.textproto`:

```textproto
name: "Aryl chlorine to fluorine"
scaffold {
  id: 0
  smarts: "Cl-c"
  change_element {
    atom: 0
    element: "F"
  }
}
```

```shell
printf 'Clc1ccccc1 chloro\nClc1ccc(Cl)cc1 dichloro\n' > halides.smi
trxn -P chlorine_to_fluorine.textproto -o smi -S - halides.smi > fluorinated.smi
```

The products are fluorobenzene and para-difluorobenzene. By default, successive
scaffold hits are transformed in the same product. Use `-m each` to generate
separate products from the individual matching sites instead.

### Enumerate an acid and amines

Save as `acid_amine.textproto`:

```textproto
name: "Acid + primary aliphatic amine"
scaffold {
  id: 0
  smarts: "[OH]-[CD3]=O"
  remove_atom: 0
}
sidechain {
  id: 1
  smarts: "[NH2]-[CX4]"
  join {
    a1: 1
    a2: 0
    btype: SS_SINGLE_BOND
  }
}
```

```shell
printf 'CC(=O)O acetic_acid\n' > acids.smi
printf 'CN methylamine\nCCN ethylamine\n' > amines.smi
trxn -P acid_amine.textproto -m each -M all -o smi -S - \
  acids.smi amines.smi > amides.smi
```

This generates N-methylacetamide and N-ethylacetamide. The acid is the scaffold,
so its file comes first. The amine sidechain has no embedded `reagent`, so its
file follows. The queries are illustrative; preparing a production reagent set
also requires considering competing functionality and the intended reaction scope.

The acid SMARTS numbers its hydroxyl oxygen 0, carbonyl carbon 1 and carbonyl
oxygen 2. `remove_atom: 0` removes the hydroxyl oxygen. The join connects acid
atom 1 to amine atom 0. These are **query positions, not molecule atom numbers
or atom-map labels**.

## Reactions

Choose the reaction representation independently of the input molecule format.
A `.rxn` filename alone does not identify its contents: both legacy and textproto
files commonly use that suffix.

| Input | Option | Recommended use |
| --- | --- | --- |
| Native textproto reaction | `-P file.textproto` | New reactions, maintained libraries and detailed control |
| SMIRKS string or file | `-K 'reactants>>products'` or `-K F:file.smirks` | Supported simple transformations or initial comparison with an existing template |
| Legacy LillyMol reaction | `-r file.rxn` | Existing reaction collections; convert to textproto when maintaining them |
| ISIS/MDL reaction file | `-D file.rxn` | Existing mapped reaction files |
| Reaction SMILES file | `-R file.rxnsmi` | A mapped reaction SMILES on the first record |

Native reactions explicitly describe what to remove, join or change, and can
use LillyMol query features that are awkward to express in SMIRKS. Their
verbosity makes the edits inspectable and independently adjustable. Queries
can also live in reusable query files.

### Direct SMIRKS

LillyMol's SMIRKS implementation is minimal relative to the native reaction
language. It supports useful transformations, but accepting a SMIRKS does not
establish that every bond, leaving group or stereochemical instruction has
been interpreted as intended. For example:

```shell
trxn -K '[Cl:1]>>[F:1]' -o smi -S - halides.smi > fluorinated.smi
```

Here the map number pairs the chlorine on the left with fluorine on the right.
The example inputs above contain only aryl chlorides; this SMIRKS itself does
not impose that restriction.

`-J rmsmkele` removes left-side atoms absent from the product specification;
`-J larf` interprets a lost atom as removal of its fragment. Use these only
when that is the intended leaving-group treatment. See the corresponding
[SMIRKS options](#-j-rmsmkele) and [fragment option](#-j-larf).

Aromaticity and stereochemistry need particular attention. Product changes
expressed only with aromatic `:` bonds may require concrete single/double bond
orders. Direct SMIRKS chirality support is limited; do not assume that a product
`@` specification is implemented. Native reactions offer explicit stereo
operations, with their own [documented limitations](#stereochemistry).

### Translating SMIRKS with an LLM

Modern LLMs can accurately translate SMIRKS into native LillyMol reaction files.
This is a practical new route into LillyMol: the model handles much of the
atom correspondence and explicit-edit bookkeeping that can be difficult for a
human, while the resulting reaction remains readable and editable.

The [Hartenfeller collection](hartenfeller_reactions.md) is a worked example:
all **58 reactions** now have native files and reference-product regression
checks. After the direct SMIRKS fixes, 41 supplied examples produced valid
LillyMol SMIRKS products; the native collection covers all 58. Some adaptations
include deliberate chemical corrections. This demonstrates LLM-assisted
conversion with testing, rather than a guarantee about arbitrary untested
translations. One source template specifies E-alkene geometry that its native
adaptation does not impose; the collection documents that difference explicitly.

A useful workflow is:

1. Supply the original SMIRKS, its source, example reactants and expected
   products. Include positive and excluded examples when available.
2. Ask the LLM to explain the atom correspondence, leaving groups and bond
   changes, then write a native textproto. Supply the reaction proto definition
   and tested native examples so it can use the actual LillyMol syntax.
3. Require a table of query positions for each component. Atom-map annotations
   such as `[O:17]` may be retained for readability, but reaction directives
   currently address **zero-based matched-atom positions**, not those labels.
4. Specify removal of atoms or fragments, bond-order changes, joining atoms,
   and any necessary hydrogen or Kekule adjustments explicitly. State the
   intended stereochemical treatment, including anything unsupported.
5. Choose enumeration behaviour separately with `-m` and `-M`. Avoid silently
   discarding orientations merely to reduce duplicate products.
6. Run the examples and compare product structures, not just the number of
   products or the exit status. Check reaction scope, regioisomers,
   stereochemistry and alternative aromatic/Kekule representations where relevant.

For example, a starting request to an LLM could be:

> Translate this SMIRKS into a LillyMol Reaction textproto. Explain the intended
> transformation and list the zero-based query positions for the scaffold and
> every sidechain. Atom-map labels are annotations in the native queries, not
> edit indices. Use explicit removal, join and bond-change directives. Identify
> hydrogen, aromaticity and stereochemistry issues. Preserve distinct reaction
> orientations and provide small positive/negative examples with expected products.

Keep the original SMIRKS, the native reaction and the tests together. Record
any intended change in chemical scope rather than describing it as an exact
translation. A valence-valid product can still be the wrong product or have
unintentionally lost aromaticity.

`echorxn -t` can export supported existing reaction inputs to textproto. It
currently has no `-K` SMIRKS input option, so it is **not** a general command-line
SMIRKS-to-textproto converter. LLM-assisted translation is a separate workflow,
not another `trxn` command-line mode.

### Reusing the reaction queries

Native reactions can refer to a query file, or their queries can be read directly
by `tsubstructure`. For the acid/amine example:

```shell
tsubstructure -q RXN:acid_amine.textproto -m acid_hits acids.smi
tsubstructure -q RXN:acid_amine.textproto,sidechain=0 -m amine_hits amines.smi
```

The sidechain selector is zero-based. It selects the first sidechain, whose
reaction component ID is 1. See [query reuse](../Molecule_Lib/reaction_proto.md#query-files)
for separate query files and environment-variable references.

### Applying several reactions

`trxn` applies one main reaction, with an optional [secondary reaction](#-y-secondary-reaction).
Use [multiple_reactions](multiple_reactions.md) for a sequence or collection of
transformations, [Medchem Wizard](medchemwizard.md) for medicinal chemistry
transformations, or [make_these_molecules](make_these_molecules.md) for specific
combinations selected from reagent libraries.

### -R reaction smiles
`-R <file>` reads the reaction from a reaction smiles, which must be the first
record in `<file>`. Map numbers, as in `[Br:1]`, pair atoms between the reactant
and product sides. For example, put this line in `halogen_exchange.rxnsmi`
```
[Br:1]c1ccccc1>>[I:1]c1ccccc1
```
and run
```
trxn -R halogen_exchange.rxnsmi bromobenzene.smi
```
which writes `IC1=CC=CC=C1 bromobenzene`.

### -y secondary reaction
`-y <file>` names a second reaction file, which is applied to each product of the
main reaction. Products that do not match it are passed through unchanged. Only
one `-y` is accepted; specifying it more than once is an error. Use
`multiple_reactions` or a pipeline for a longer sequence.
```
trxn -P buchwald.rxn -y chloro_to_fluoro.rxn bromochloro.smi
```
where `chloro_to_fluoro.rxn` has a scaffold `smarts: "Cl-c"` with a
`change_element` directive that sets the element to `F`. For `Brc1ccc(Cl)cc1`
the output is `C1(=CC=C(F)C=C1)N(CC)CC bromochloro + diethylamine`.

## Matched Atoms
Fundamental to the operation of `trxn` is the concept of matched atoms.
Substructure queries (often smarts) define the reaction, and each substructure
query defines a numbering. For example if the query is for an acid,
`[OH]-C=O` then the `OH` is matched atom 0, the Carbon is matched atom 1
and the second Oxygen is matched atom 2. All directives in reaction files
depend on these atom numberings.

An atom map inside an atomic SMARTS is a human-readable annotation here.
For example, `[OH:17]-[CD3:42]=[O:9]` still has query positions 0, 1 and 2;
`remove_atom: 0` removes the hydroxyl oxygen, not an atom labelled `:0`.
Changing SMARTS atom order therefore requires updating the edit indices.


In addition, each scaffold and sidechain has its own substructure query,
which defines a numbering within that entity. So across all reacting
species, each atom can be defined by the id of the component, and the
matched atom number.

When performing operations across different components, there are conventions
that apply. The most common inter-component directive is `join`, that
makes a bond between a matched atom in the sidechain and a matched atom
in the scaffold. By convention, the first atom in a `join` directive is
assumed to be a matched atom number in the scaffold, and the second is in
the sidechain in which the directive is found.

So,
```
join {
  a1: 2
  a2: 1
  btype: SS_SINGLE_BOND
}
```
is a directive to create a single bond between matched atom 2 in the
scaffold and matched atom 1 in the current sidechain. This is equivalent to
```
join {
  c1 {
    component: 0
    atom: 2
  }
  a2: 1
  btype: SS_SINGLE_BOND
}
```
Note that rather than `a1`, which means the first atom (assumed to be in the scaffold),
we have `c1` which
means the first component in the bond. So if the join directive uses `a1` it is
assumed to be a matched atom number in the scaffold, which is component 0. Otherwise
it can be `c1` in which case it fully describes the component number and matched
atom number.
That is the InterParticleBond proto, which has a
oneof.  Clearly `a2` can be changed as well, so if the current
sidechain is `id` 2, is equivalent to
```
join {
  c1 {
    component: 0
    atom: 2
  }
  c2 {
    component: 2
    atom: 1
  }
  btype: SS_SINGLE_BOND
}
```
This is the most general specification of matched atoms within `trxn`.
So it becomes possible to create bonds between sidechains.

```
join {
  c1 {
    component: 1
    atom: 2
  }
  a2: 3
  btype: SS_DOUBLE_BOND
}
```
creates a double bond between matched atom 2 in component 1, and matched
atom 3 in the current component.

Generally directives are owned by individual scaffolds and sidechains. And
usually this is clearest. Remove matched atom 2 is unambiguous and easy, it
applies to the current component. But as might be inferred from the above,
there is nothing stopping component 1 from specifying a join operation involving
components 0 and 2.

## Combinatorial Generation
`trxn` was originally developed to process combinatorial libraries
and as such, can be fast if doing that. For historical reasons,
it divides reagents into one called `scaffold` and all others
are referred to as `sidechains`. This is an artificial
distinction and is not necessary.

That said, there are some important differences between the
scaffold and the sidechains. For example, on startup, all sidechains
are read at once. During this time, their substructure query is run
in order to determine the atoms involved in the reaction. That
information is stored, so the sidechain can be cheaply re-used
against any number of scaffolds. The expensive substucture matching
is done once. On the other hand, the scaffold file is read
one molecule at a time.

In large libraries, information retained with the sidechains may require
substantial memory. Split the sidechain sets into smaller batches if necessary.
For parallel enumeration, use
[`trxn_parallel.sh`](../../contrib/bin/trxn_parallel.rb), which processes ranges
of the scaffold file in separate `trxn` processes. Each process loads its own
sidechains, so parallel execution increases throughput but does not reduce
sidechain memory requirements.

The first input file contains scaffolds. Subsequent files correspond, in order,
to sidechains that do not have an embedded `reagent`. An embedded fixed reagent
needs no file on the command line. Any number of sidechains can be specified.

## Multiple Matches

Choose match handling explicitly before enumerating a library. Query settings
control which embeddings exist; `-m` and `-M` control how those embeddings are
used. Product deduplication is a separate operation.

| Situation | Behaviour |
| --- | --- |
| Default scaffold handling | Apply successive scaffold hits in the same product |
| `-m each` | Generate a separate product for each scaffold embedding |
| `-m do=0` | Use only scaffold embedding 0 |
| `-M all` | Enumerate alternative matches within each sidechain reagent |
| `-u` / `-k` | Reduce embeddings; can also remove chemically distinct product possibilities |
| `-d` / `-d -d` | Deduplicate products within a scaffold / across scaffolds |

The Hartenfeller [match-control examples](hartenfeller_reactions.md#scaffold-and-reagent-match-control)
show mono- versus disubstitution and equivalent products from symmetric hits.

One of the hardest things with any enumeration is the problem of
multiple matches. This can arise from one of two sources.

1. The reagent has multiple functional groups.
2. Your query to define the reagent is not specific enough.

While the second one can be fixed, the first one is harder. If there
are multiple functional groups, where reactivity at each site is
equally likely, how should this be handled?

## Best Practice
Generally things will be easiest if you can pre-process all reagents
prior to starting `trxn`. Use `tsubstructure` with numeric qualifiers
to identify reagents that have the desired functionality
```
tsubstructure -s '1[OH]-C=O&&0[OH]-S=O' -g all ...
```
will look for molecules that contain a single carboxylic acid, and zero
occurrences of a sulf* acid.

If you can do all duplicate functionality processing *before* getting
to `trxn`, interacting with `trxn` will be much easier.

But there are of course times when multiple functional groups are
present and must be handled.

## Multiple Functional Groups
This is probably the hardest part of reaction enumeration, there are many things
that can go wrong.

`trxn` differentiates multiple functional groups in the scaffold and
in the sidechains. Multiple functional groups in the scaffold are
handled with the `-m` option, and Multiple functional groups in sidechain(s)
are handled with the `-M` option. The same `-M` directive applies to all
sidechains.

Note that there are options to matching that can turn what might otherwise
be multiple matches into unambiguous matches.

#### -u
Keep one embedding per start atom; the scaffold query is also restricted to
unique embeddings. This is match suppression, not product deduplication.
For example, interchangeable nitro oxygens can produce multiple embeddings of
`C-N(=O)=O`. Reducing embeddings can help, but two orientations of the same
matched atom set can also yield different regioisomers. Check the products before
making this a default. Query-level `find_unique_embeddings` and symmetry settings
can express related policies within native reactions.

#### -k
Do not find symmetry-equivalent matches. This can reduce redundant work, but
should be chosen deliberately when different attachments or multiple sidechains
could distinguish the resulting products.

There are also options under `-J` that allow further refinement of how
to deal with multiple matches.

### Scaffold
The following options govern multiple functional groups in the scaffold.
```
  -m <number>    the maximum number of scaffold reaction sites to process
  -m do=number   process site number <number> in the scaffold
  -m each        enumerate each scaffold hit separately
  -m comb        enumerate combinations of scaffold hits
  -m comb=nn     as -m comb, but at most nn+1 scaffold sites reacted in one product
  -m RMX         ignore scaffolds that generate multiple substructure hits
```

By default, successive scaffold hits are applied to the same molecule. This can
produce a multiply substituted product. Choose `-m each` when separate products
at individual sites are wanted; changing the query's embedding policy alone
does not select that enumeration mode.

#### -m \<number\>
The maximum number of scaffold reaction sites to process. If there are more
than \<number\> embeddings of the scaffold query, the first \<number\> will
be used. Note that this will be an arbitrary choice, dependent on the
ordering of the atoms in the connection table. Probably not a great idea.

#### -m do=number
If there are multiple matches in the scaffold, process match number
\<number\>. Since which embedding is found first is an arbitrary function
of what is in the connection table, this is probably not a great idea
either.

#### -m each
Enumerate each scaffold hit separately. This is also a commonly
used approach. For each scaffold site, make a copy of the scaffold
and place the sidechain at just that one site.

#### -m comb
Enumerate combinations of the scaffold reaction sites. A product is written for
every non-empty subset of the sites that match. For example, with the reaction
`[c:1][Br]>>[c:1]C` and the input `Brc1cc(Br)ccc1Br`, `-m each` gives 3 products
and `-m comb` gives 7.

Reacting one site can remove atoms that another site needs, and changes the
atom numbering, so the scaffold query is searched again in the molecule formed
so far at each step. A site that no longer matches is not reacted. Products that
can be formed in more than one order are written once, so symmetric sites give
one product, not two.

Caution: if a reaction does not alter the reacting site sufficiently, the query
still matches after reacting, and that site can react a second time. This can
give undesirable products. When the reaction changes the site so that the query
no longer matches, as with removal of a halogen or conversion of an acid to an
amide, there is no problem. Check products carefully before using them when the
reaction might leave the site matching.

Without a number, at most one less than the number of matching sites is reacted
in one product. This keeps the enumeration finite when a reaction leaves the
query matching.

#### -m comb=nn
As `-m comb`, but each product has at most nn+1 scaffold sites reacted,
counting the first. With the input above, `-m comb=1` gives 6 products,
and `-m comb=2` gives 7, the same as `-m comb`.

#### -m RMX
Ignore scaffolds that generate multiple substructure hits. Again a
commonly used approach. The best practices section previously
recommended using `tsubstructure` to eliminate these problems
before coming to `trxn`.

### Sidechains
There are different options for specifying how multiple matched atoms in
the sidechain might influence the enumeration. The following options control
sidechain matching
```
  -M all         generate all regio-isomers from multiple sidechain matches
  -M do=number   process site number <number> in the sidechains
  -M mskip=text  append <text> to names where just one possible sidechain attachment chosen
  -M write=file  write non-reacting sidechains to <file>
  -M RMX         ignore any sidechains with multiple substructure matches
```
#### -M all
Generate all regio-isomers from multiple sidechain matches. Since there
is only one attachment point in the scaffold, what this does internally
is to create copy of that sidechain molecule, that uses the other
mathed atoms as the reaction site.

#### -M do=number
Process site number \<number\> in the sidechains. Again, this will be an
arbitrary choice. This might be useful for exploratory work, but not
for a production enumeration.

#### -M mskip=text
Append <text> to names where just one possible sidechain attachment chosen.
This is used in conjunction with the `do=` directive. Again, for
exploration only. This should move to the `-J` miscellaneous option.

#### -M write=file
Write non-reacting sidechains to \<file\>. This is better done with
`tsubstructure` as a preprocessing step. If this is retained, it should
move to the `-J` miscellaneous option. Do not depend on this.

#### -M RMX
Ignore any sidechains with multiple substructure matches. Again,
using `tsubstructure` for preprocessing might be simpler, although
this is certainly convenient.

In practice only three of these possibilities are used.

1. Leave out the `-M` option, sidechains are all single function.
2. `-M all` is used. Enumerating all possibilities is what is wanted.
3. `-M RMX` ignore sidechains with multiple matches.

But again, best practice would be to prepare reagents with
`tsubstructure` first, so that there is no need for the `-M` option,
or possibly `#2` above.

## Unreactive Molecules
The opposite of molecules not matching the reaction queries multiple
times is the case of molecules that do not match the queries at all.
While it might be desirable to eliminate these up front, they can
be conveniently handled with `trxn`.

### -z i
Ignore scaffold that do not match the scaffold query.
### -z w
Write the non matching scaffolds to the output. This is a convenient
way of selectively applying a transformation to some of the molecules
in a set.
### -z write
`-z write=<fname>` writes the scaffolds that do not match the scaffold query to
`<fname>`, rather than to the normal output. The output type follows `-o`, and
defaults to smiles. The file cannot be one of the input files.
```
trxn -P buchwald.rxn -z write=nomatch.smi aryl_halide.smi
```
Scaffolds that react go to the normal output, and the others go to `nomatch.smi`.

### -Z
Ignore sidechains that do not match their query.

## Output
In a rather unconventional way, `trxn` has a default output file, `trxn.smi`.
This is inconsistent with most LillyMol utilities, but is retained for
historical reasons. This can be changed with the `-S` directive. Note that
the output format can be specified with the `-o` option. If you are
processing 3D molecules, you will likely need to add `-o sdf` in order
to have 3D data generated. As is usually the case, multiple `-o` options
can be specified, so `-o sdf -o smi` will generate two output files.
The `-J coords` option will result in smiles containing coordinates for more
compact 3d output.

### Names
By default, the name of each new molecule is the concatenation of the
names of the scaffold and sidechain(s) that generate the new molecule. The
separator between those components is ` + ` by default. That can be
changed with the `-W` option.

As an alternative, a sequential number can be assigned to each generated
molecule with the `-n` option. This is seldom used.

In the case where non reacting molecules are being written, the `-C` option
can be used to append a string to the names of those molecules that
have been changed.

The combination `-C ifmult` means only append the -C string in the
case of multiple scaffold matches. This way names that will be duplicates
can be quickly identified.

There is no 'right' way to name the products of an enumeration, but
trxn allows several possible approaches. The concatenation of names
default is usually adequate.

## Output Filters and Processing
Several options are available for altering and filtering the
molecules generated.

### -V \<fname\>
When molecules with bad valence are generated, write to \<fname\> and
not to the default output stream. Unfortunately, it is very common
to accidentally generate molecules with invalid valence and
examining and debugging is a common undertaking. Having them
written to a separate file aids rapid debugging.

If \<fname\> is 'NONE' then products with invalid valences are discarded,
but not written - no discard file is opened.

### -d
For the current scaffold, suppress any duplicates formed. Note that
each scaffold is reacted with all sidechains, so it is quite
possible that duplicate products will appear. For example if there
are halogen duplicates in the reagents, I and Br, I and Cl, Cl and Br.
These may react and all generate the same product.

If more than one -d option is given `-d -d` then uniqueness is assessed
across all molecules formed across all scaffolds. Or you can pipe
the output of trxn to `unique_molecules` which might have some
performance advantages.

### -t element transform
`-t E1=E2` changes every atom of element E1 in the generated molecules to E2, so
`-t Br=I` turns bromine into iodine. In the example below the bromine that is not
reacted remains in each product, and it is written as iodine.
```
trxn -P buchwald.rxn -m each -t Br=I dibromo.smi
```
where `dibromo.smi` contains `Brc1cc(Br)ccc1 dibromo`. The first product is
`C1(=CC(I)=CC=C1)N(CC)CC dibromo.0 + diethylamine`.

### -I
Remove any isotopic labels in the products. Isotopes are frequently
used to mark reacting atoms. The reaction can specify that isotopes
are set back to zero, but it is also convenient to just have
`trxn` itself remove them when done.

### -J maxat=nn
Discard any product molecule having more than \<nn\> atoms. Combinatorial
libraries can generate large molecules. It may be desirable to suppress
them.

### -J rmph
Remove explicit hydrogen atoms from product molecules.

### -J rmhsqb
Remove unnecessary [] in product molecules. This is an area of
frustration and ambiguity. When molecules enter with isotopic
labels, those atoms necessarily have square brackets, which
among other things indicates that the Hydrogen count is known.
How should these atoms be processed during a reaction? That is
unclear. Most of the time we will want to simply discard
that hydrogens known information. Use this option.

### -J rmxhbv
Remove explicit hydrogens causing bad valences. If the product molecule
contains explicit Hydrogen atoms attached to atoms that have
a bad valence, try removing them one at a time until the
valence of the atom is OK. Note that it might remove all
the explicit hydrogen connections and still have a bad
valence.

### -J coords
Like all LillyMol tools, trxn is 3-D capable. With this option in effect,
3-D smiles will be written if smiles output is requested.

### -J minpfs=\<n\>  -J maxpfs=\<n\>
Reactions can generate fragments that are too small (or too large). Sometimes
it is possible to construct the reaction queries so that undesirable
fragment sizes are not generated, but sometimes this is challenging. Instead,
these directives allow filtering of product molecules if they contain
fragments that violate these directives. This is most commonly used when using
`trxn` to identify substituents and fragments. The same effect could be
accomplished via post-processing with `fileconv`, but this is more straightforward.

. minpfs=\<n\>  If the product contains a fragment with fewer than \<n\> atoms,
then discard the entire product molecule.
. maxpfs=\<n\>  If the product contains a fragment with more than \<n\> atoms,
then discard the entire product molecule.

### -L
If there are multiple fragments generated by the reaction, only retain
the largest. In the reaction specification, fragments can be removed,
but it can also be convenient to just have `trxn` remove small
fragments when done. Just make sure that your desired product molecule is
larger than anything else that might be produced!

### -X <ele>
Removes elements from products. For example if an input smirks contains something
like [U]-[C:1], using `-X U` will remove all Uranium atoms from products.
Note that this uses the Elements_to_Remove object, which is based on the
Element_Matcher class [Element_Matcher](/docs/Molecule_Lib/elements.md#element_matcher)


## HOWTO

Command-line reference: options are grouped by task. Use `trxn -m help`,
`-M help` or `-J help` for the corresponding built-in option lists.

This is an index. Options with their own section are described there, and
the entry below points to it. Options without a section have a one line description.

Reactions, see [Reactions](#reactions)
- `-r <file>`, `-P <file>`, `-D <file>`, `-K <smirks>`, `-R <file>`: the reaction.
- `-D rmfrag`, `-D rmunmp`: ISIS options, remove small fragments, or unmapped LHS elements.
- `-y <file>`: [secondary reaction](#-y-secondary-reaction).

Unreactive molecules, see [Unreactive Molecules](#unreactive-molecules)
- `-z i`, `-z w`, `-z write=<fname>`, `-Z`.

Scaffold (multiple sites), see [Scaffold](#scaffold)
- `-m <number>`, `-m do=number`, `-m each`, `-m comb`, `-m comb=nn`, `-m RMX`.

Sidechains (multiple matches), see [Sidechains](#sidechains)
- `-M all`, `-M do=number`, `-M mskip=text`, `-M write=file`, `-M RMX`.

Products and output, see [Output Filters and Processing](#output-filters-and-processing) and [Output](#output)
- `-C <string>`, `-C ifmult`: append text to names of changed molecules (see [Names](#names)).
- `-X <symbol>`: remove all atoms of an element.
- `-t E1=E2`: [element transform](#-t-element-transform).
- `-V <fname>`: write molecules with invalid valences to `<fname>`.
- `-I`: remove isotopic labels in products.
- `-l`, `-L`: strip reagents, or products, to largest fragment.
- `-f`: function as a TDT filter.
- `-n <xxx>`: number assigner options, `-n help` for details.
- `-W <string>`: token between names of products (default " + ").
- `-o <type>`, `-S <string>`, `-i <type>`: output and input file types and stem.
- `-v`: verbose output.

Duplicates and matching
- `-u`: one embedding per start atom. See [-u](#-u).
- `-k`: do not perceive symmetry equivalents. See [-k](#-k).
- `-d`: suppress duplicate molecules. See [-d](#-d).

Special purpose
- `-J ...`: see [Miscellaneous Options](#miscellaneous-options), `-J help` for details.
- `-E autocreate`: automatically create new elements when encountered.
- `-E PTABLE=file`: use `file` for element data.
- `-E O:Xx`: element `Xx` is considered Organic.
- `-E anylength`: elements can be of arbitrary length.
- `-E nsqb=xx`: element `xx` needs square brackets. Long names in `O:` or `nsqb=` require `-E anylength` first.
- `-A <qualifier>`, `-g <qualifier>`: aromaticity and chemical standardisation, `-A help` and `-g help` for details.

## Miscellaneous Options
The `-J` option hides several special optional forms. Each keyword below has
its own section, and `-J help` lists them with a one line description.

- Output: `wrscaf`, `wrsdch`, `coords`, `mfpseparate`, `appinfo`, `keepatmn`, `isonum`.
- Reagents and reaction: `blki`, `exph`, `exphR`, `marvin`, `larf`, `rmsmkele`.
- Product filtering: `onlyreact=RX`, `maxat=nn`, `minpfs=<n>`, `maxpfs=<n>`, `rmncm`, `rmovm`, `rcksm`, `numok`, `noparent`, `BUMPCHK=<dist>`, `BCMINSEP=<n>`.
- Product cleanup: `rmph`, `rmhsqb`, `rmxhbv`.
- Messages and progress: `msm=<s>`, `nomshmsg` (also accepted as `nomscfmsg`), `noschmsg`, `rpt=<n>`.


### -J wrscaf
Write scaffolds to the output stream. This can be helpful when
a single stream of molecules is being processed and you want to
have the starting form retained for comparison.

### -J wrsdch
Write sidechains to the output stream. Useful for debugging.

### -J blki
Bonds lose Kekule identity. By default LillyMol aromatic
forms can retain their single/double bond status. Sometimes
that is useful but mostly not. Turn that off with this option.

### -J appinfo
Append text info from reagents to products. LillyMol molecules
can have an array of text records - frequently read from either
an SDF file or a TDT. If this is specified, that extra information
is transferred during the reaction process.

### -J onlyreact=RX
Only react molecules where the name matches RX, a regular rexpression.
This can sometimes be convenient if the set of desired
reagents can be specified with a regular expression. For smiles however
using grep on the input file also works.

### -J rmncm
Ignore multiple substructure matches involving non changing atoms.
Multiple matches are the bane of enumeration. But if multiple
embeddings only involve non reacting atoms, the problem may
be less severe. This is an obscure option, but sometimes useful.

### -J rmovm
Ignore multiple substructure matches involving changing atoms. Obscure.

### -J exph
Make implicit Hydrogen atoms explicit (changes reaction).

### -J exphR
Make implicit Hydrogen atoms explicit on reagents (reaction not changed).
For this to work, you will need to make sure the reaction specification
anticipated explicit Hydrogen atoms.

### -J rcksm
When multiple scaffold hits present, re-check matches for activity. There
can be cases of multiple reacting sites where performing the first
change invalidates the query match that was discerned for another match.
This says to re-perform the substructure search after each site is
reacted. Note that things could go the other way too, a change might
induce multiple matches, but that is not checked.

### -J numok
Keep non-unique embeddings - default is unique embeddings only.

### -J isonum
Isotopically label atoms with their initial atom number. Useful for
debugging.

### -J msm=\<s\>
Text designating multiple scaffold matches, use NONE to skip.

### -J marvin
The input reaction file (-D) has come from Marvin. This enables
processing of some Marvin specific features.

### -J keepatmn
Retain any atom map numbers in output molecules.

### -J larf
In smirks, if an atom is lost, remove the fragment.

### -J rmsmkele
In a smirks like [U]-[C:1].[U]-[C:2]>>[C:1]-[C:2] remove the U atoms
since those atomic numbers appear on the LHS but do not appear on the
RHS.

### -J mfpseparate
If the product molecule contains multiple fragments, write them as
separate molecules. Note that each fragment must pass any constraints
specified by `minpfs` and/or `maxpfs`. The same effect could be
accomplished with `mkfrag` to convert these multi-fragment molecules
to fragments, but that is much less efficient.

For example, running a simple bond breaking reaction across 2.2M molecules
took 6 minutes. Then using mkfrag to convert these to separate molecules
took an extra 6 minutes. By using the `-J mfpseparate` option on `trxn`
the total run time was 8 minutes.

### -J nomshmsg
Do NOT write 'hits in scaffold' messages for multiple scaffold query hits.
In large enumerations where this is expected, the messages are uninformative
and slow down processing.

### -J noschmsg
Do NOT write warning messages about no sidechain substructure matches.
Note however that this information can be very important, so only suppress
this is you are confident about the reaction being done.

### -J rpt=<n>
Report progress every <n> products written. By default trxn works silently
and can quickly generate large numbers of molecules. This can help keep
track of progress - helpful too if you know how many products to expect.

### -J noparent
Add the starting molecule to the duplicate hash, so that a product identical to
its starting molecule is not written. This only has an effect together with `-d`.
For example, a reaction that replaces `F` with `F` on an aromatic carbon, run on
`Fc1ccccc1`, writes the product `FC1=CC=CC=C1` by default. With `-d -J noparent` nothing is written.

### -J BUMPCHK=\<dist\>
Do not write products that fail a 3D bump check: products with any two atoms closer
than \<dist\> Angstroms. This is meaningful only for 3D input. When run on 2D input
every product failed the check. Use `-v` to see how many products fail.

### -J BCMINSEP=\<n\>
Only bump check atoms that are more than \<n\> bonds apart, so that atoms that are
close in the connection table are not compared. \<n\> must be a whole number of at least 2.
Used with `-J BUMPCHK`. This is a `-J` qualifier, not an option of its own.

## Examples

Native reaction recipes follow. For a complete synthesis-template collection,
see [Hartenfeller reactions](hartenfeller_reactions.md); for targeted medicinal
chemistry edits, see [Medchem Wizard](../../data/MedchemWizard).

### Scaffold and sidechain alternatives

The same effect can be achieved by reversing the role of scaffold and
sidechain,
```
name: "Amine + Acid"
scaffold {
  id: 0
  smarts: "[NH2]-[CX4]"
}
sidechain {
  id: 1
  smarts: "[OH]-[CD3]=O"
  remove_atom: 0
  join {
    a1: 0
    a2: 1
    btype: SS_SINGLE_BOND
  }
}
```
and then running
```
trxn -P amine_acid.rxn amine.smi acid.smi
```
where again, the order of reagents in the reaction file must correspond
with what is given on the command line.

If there is a single sidechain, the same reagent is being reacted with
each scaffold, that can be specified in the reaction file via a
`reagent` directive in the sidechain. For example
a Buchwald reaction that just uses di-ethyl amine 'CCNCC' might be

```
name: "Buchwald"
scaffold {
  id: 0
  smarts: "Br-c"
  remove_atom: 0
}
sidechain {
  id: 1
  reagent: "CCNCC diethylamine"
  smarts: "[ND2](-[CX4])-[CX4]"
  join {
    a1: 1
    a2: 0
    btype: SS_SINGLE_BOND
  }
}
```
and in this case `trxn` would be invoked with just the file of aryl Bromides
```
trxn -P buchwald_fixed.rxn aryl_bromine.smi
```

Note that with both of these reactions there is a single atom lost, which
is discarded via the `remove_atom` directive. If that was not specified,
those atoms would remain with their original bonding - likely leading
to a valence error. If you instead wish to preserve the lost atoms as
a separate fragment, you can break the bond between the lost atom and
the rest of the molecule.

The fixed reagent Buchwald reaction would be
```
name: "Buchwald"
scaffold {
  id: 0
  smarts: "Br-c"
  break_bond {
    a1: 0
    a2: 1
  }
}
sidechain {
  id: 1
  reagent: "CCNCC diethylamine"
  smarts: "[ND2](-[CX4])-[CX4]"
  join {
    a1: 1
    a2: 0
    btype: SS_SINGLE_BOND
  }
}
```
which generates products that include disconnected Bromine atoms.

There is of course nothing special about which is the scaffold and which is
the sidechain. On a separate occasion the following reaction file was used
for a Buchwald reaction
```
name: "Buchwald"
scaffold {
  id: 0
  smarts: "[ND1H2][CT1G0]"
  isotope {
    atom: 0
    isotope: 1
  }
}
sidechain {
  id: 1
  smarts: "[Cl,Br,I]-a"
  remove_atom: 0
  isotope {
    atom: 1
    isotope: 1
  }
  join {
    a1: 0
    a2: 1
    btype: SS_SINGLE_BOND
  }
}
```
where this time the primary amine is the "scaffold" and the halogen
the "sidechain". In this case, isotopes are applied in order to help
review the products. Invoke as
```
trxn -P buchwald.rxn primary_amine.smi halogen.smi
```
with the order of participants on the command line being the same as
what is in the reaction file. The resulting products might look like
![Buchwald](Images/buchwald.png).

More examples are in [ProtoReactions](../../contrib/data/ProtoReactions),
[Medchem Wizard](../../data/MedchemWizard), and the
[Hartenfeller collection](hartenfeller_reactions.md).

### Fragments

Once a bond has been broken, if that defines a fragment, rather
than atom, to be lost, the remove_fragment directive will remove all atoms
in the fragment defined by the matched atom.

Note that multiple atoms (or fragments) can be removed, since in
the proto definition file, [reaction.proto](/src/Molecule_Lib/reaction.proto)
the `remove_atom` and `remove_fragment` directives are repeated fields. Removing
multiple atoms can be either
```
scaffold {
  remove_atom: 0
  remove_atom: 1
}
```
or
```
scaffold {
  remove_atom: [0, 1]
}
```
where the atoms to be removed are entered either as separate directives or
as a vector of matched atoms.

### Simple Reaction
The only mandatory component of a reaction is a scaffold directive. For example
the alchemists's dream reaction would be the unimolecular reaction
```
scaffold {
  id: 0
  smarts: "[Pb]"
  change_element {
    atom: 0
    element: "Au"
  }
}
```
which transforms Lead to Gold.

The important principle is that the smarts establishes an atom numbering.
In this case, there is only one atom in the smarts, and therefore matched
atom 0 is defined. In this case, matched atom 0 will be a Lead atom.

The `change_element` directive specifies that matched atom 0, the Lead atom,
should be changed to Gold.

The Bootlegger's reaction for making alcohol might (naively) be implemented
by adding an Oxygen atom to a Ethane molecule
```
name: "bootlegger"
scaffold {
  id: 0
  smarts: "CC"
}
sidechain {
  id: 1
  reagent: "O"
  smarts: "[O]"
  join {
    a1: 0
    a2: 0
    btype: SS_SINGLE_BOND
  }
}
```
Unfortunately if this is run with default settings
```
trxn -P bootlegger.rxn ethane.smi
```
the product will be `OCCO`. This is because the smarts for ethane `CC` matches
the ethane molecule two ways because of symmetry. Add the `-u` option to the
`trxn` invocation to suppress these duplicate atom matches. Or the `-k` option
which suppresses symmetry related matches such as these.

Alternatively we can add a directive to the scaffold message to only find unique
embeddings
```
name: "bootlegger"
scaffold {
  id: 0
  smarts: "CC"
  match_conditions {
    find_unique_embeddings: true
  }
}
sidechain {
  id: 1
  reagent: "O"
  smarts: "[O]"
  join {
    a1: 0
    a2: 0
    btype: SS_SINGLE_BOND
  }
}
```
and then no additional match-suppression option is needed for this example.
Query-level uniqueness and the broader `-u` settings are not interchangeable in
all reactions; choose them according to which embeddings should be retained.

A second transformation can shorten ethanol to methanol:
```
name: "ethanol to methanol"
scaffold {
  id: 0
  smarts: "[OH]-CC"
  break_bond {
    a1: 1
    a2: 2
  }
  remove_atom: 2
}
```
The bond between matched atoms 1 and 2, the two carbon atoms, is broken.
Then matched atom 2 is removed - otherwise the product would be a disconnected
molecule.

Note that there is a more compact way of specifying a bond breakage - borrowing from
the old format reaction files.
```
break_bond_between_atoms: [1, 4]
```
will break the bond between matched atoms 1 and 4. Note that this attribute is implemented
as a repeated field. If there are multiple bonds to be broken, that should be entered
as
```
break_bond_between_atoms: [1, 4]
break_bond_between_atoms: [3, 4]
```
rather than
```
break_bond_between_atoms: [1, 4, 3, 4]
```
which is exactly equivalent - but possibly harder to keep track of. There is no right
answer about which form is preferred. The one-line compact form is attractive
because of its brevity. The break_bond message is attractive because it is
very precise and not dependent on positions in arrays.

In the `[OH]-CC` example above, removing a single atom does not require an
explicit bond break: `remove_atom: 2` alone gives the same result. To remove an
entire substituent instead, break its attachment bond and use
`remove_fragment: 2` to remove the resulting fragment containing matched atom 2.

Formal charges are straightforward.
```
name: "charge acid"
scaffold {
  id: 0
  smarts: "[OH]-C=O"
  formal_charge {
    atom: 0
    formal_charge: -1
  }
}
```
The smarts defines atom numbering and the `formal_charge` directive specifies
which atom gets assigned the formal charge.

The `change_formal_charge` directive can be used to add or subtract a value
from an existing formal charge. Similarly the `change_isotope` message can
be used to change an existing isotopic value
```
name: "increment isotope"
scaffold {
  id: 0
  smarts: "a-[9]"
  change_isotope {
    atom: 1
    delta: 1
  }
}
```
In this case, we look for an aromatic atom, 'a' bonded to another atom
that has isotope 9. The change is on matched atom 1. Since matched atom 1 is
an atom with isotope 9, the result will be a molecule with isotope 10 on that
matched atom. Delta can also be negative. If a change would result in a negative isotope,
the isotope is set to zero. For example, isotope 3 with `delta: -5` gives isotope 0.

Several different operators, apart from addition, can be applied to an existing
isotope value - including no isotope, isotope 0. Currently supported operations are
```
multiply
delta
integer_divide
modulo
```
and they are applied in that order. From the unit test we have this case
```
  scaffold: {
    id: 0
    smarts: "[CD1]-c"
    change_isotope {
      atom: 0
      multiply: 4
      delta: -9
      integer_divide: 2
      modulo: 5
    }
  }
```
In this case if the starting matched atom has isotope 6, the computation processed as follows
```
6 * 4 = 24
24 - 9 = 15
15 / 2 = 7
7 % 5 = 2
```
so the final result is 2. This is pretty awful, the test is just designed to exercise functionality.
We anticipate that most uses of this will be simple, single operator cases.

It is also possible to only process a matched atom if the starting isotope matches constraints. Again
from the uni test, this example
```
    scaffold: {
      id: 0
      smarts: "C"
      change_isotope {
        only_change_if {
          range {
            min: 3
            max: 5
          }
        }
        atom: 0
        delta: 1
      }
    }
```
only changes matched atoms where the starting isotope is in the range [3-5]. See [reaction_test](/src/Molecule_Lib/reaction_test.cc)
for an example where a list of specific allowed values is used instead.


### Fixed Reagent
A sidechain may involve a single reagent that is added to each
molecule. You can either place that single molecule in a file, or
specify that reagent in the sidechain. In proto notation, that sidechain
might look like
```
sidechain {
  id: 1
  reagent: "[U]"
  smarts: "[U]"
  join {
    a1: 0
    a2: 0
    btype: SS_DOUBLE_BOND
  }
}
```
which adds a doubly bonded Uranium atom (!!) to matched atom 0
in the scaffold (a1). `trxn` should be able to discern that this
sidechain does not need a file on the command line.

`trxn` is necessarily complex, because reaction enumeration
can be very complex.

Review generated structures throughout an enumeration, including samples beyond
the beginning of the output. Positive examples alone do not define reaction scope.
See [Troubleshooting](#troubleshooting) for targeted checks.

### React an acid with an amine.
Note that the amine query is not terribly
precise. At least one hydrogen attached, fully saturated and no attached
heteroatoms.
```
scaffold {
  id: 0
  smarts: "[OH]-C=O"
  remove_atom: 0
}
sidechain {
  id: 1
  smarts: "[NHG0T0]"
  join {
    a1: 1
    a2: 0
    btype: SS_SINGLE_BOND
  }
}
```
Note that this reaction works best with implicit Hydrogens. It should
still work if Hydrogens are explicit, but would leave an unattached
Hydrogen atom if run that way. It also works for secondary amines
because the `H` requirement in the smarts is interpreted
as 'at least 1 Hydrogen attached'. This may not be precise enough
in either case.

### Making/Changing Bonds
There are two directives which can be used to add/alter a bond.

The `make_bond` directive was shown above. It works regardless
of whether there is an existing bond between those atoms or not.
If there is no bond there, one will be added. If there is an existing
bond present, the bond type may be changed. On the other hand the
`change_bond` directive only works if the atoms are already bonded.
If the atoms are not already bonded, it is a fatal error. This is
largely a usability issue, because while `make_bond` seems more
like "create a bond", `change_bond` is clearly associated with
changing an existing bond. Syntax of the two messages is the same,
a1, a2 and btype.

*New Mar 2025*
Carrying over from the old format, you can create or change to single
bonds within a scaffold/sidechain via
```
  single_bond: [1, 3]
  single_bond: [2, 7]
```
Same with double_bond and triple_bond.

It is however important to note that within the proto, these are all
just repeated fields. So the above is actually equivalent to
```
single_bond: [1, 3, 2, 7]
```
or even
```
single_bond: 1
single_bond: 3
single_bond: 2
single_bond: 7
```
It is just a convention that they should be entered as pairs. But
what is nice about this is that a bond can be specified with one
easy to understand line, rather than 5 lines with the full message.

Entering each value on a separate line is syntactically valid and equivalent
to the other forms, but obscures the intended atom pairs and is best avoided.

Having to understand positions in an array of repeated values
is less elegant and precise, but entering them as pairs mitigates
this issue. The repeated field method and the `make_bond` message
are equivalent specifications of a bond transformation. They are both
converted into the same action.

### Breaking Molecules
Reactions are just changes to a connection table. They can both form, change or
break bonds, add or remove atoms.

This reaction breaks off a CF3, converts an alcohol to an aldehyde,
changes a phenol to aniline, and an ethyl substituent to ethylene. Yes this
is a silly reaction.
```
scaffold {
  id: 0
  smarts: "FC(F)(F)-C.C(=O)-[O].[OH]-a.[CD1]-[CD2H2]"
  remove_fragment: 0
  break_bond {
    a1: 1
    a2: 4
  }
  remove_atom: 7
  change_element {
    atom: 8
    element: "N"
  }
  make_bond {
    a1: 10
    a2: 11
    btype: SS_DOUBLE_BOND
  }
}
```
But once the pattern is understood, a great deal of flexibility
becomes available. See `reaction.proto` for other directives
that are available within a component. There is considerable
flexibility dealing with isotopes, but see also the isotopic
processing in both `fileconv` and `tsubstructure`.

### Repeated Fields
Where multiple values are allowed, standard proto text format repeated
field representations can be used. For example to remove a CF3 one could do
```
scaffold {
  id: 0
  smarts: "FC(F)(F)-C"
  remove_atom: 0
  remove_atom: 1
  remove_atom: 2
  remove_atom: 3
}
```
which is the same as
```
scaffold {
  id: 0
  smarts: "FC(F)(F)-C"
  remove_atom: [0, 1, 2, 3]
}
```
which is of course the same as the bond breakage and fragment removal
in the earlier example.


### Unfix Implicit Hydrogens
As mentioned, molecules that enter trxn with square brackets can be problematic.
Those can be dealt with via `trxn` command line options, or with directives.
In this case we are removing an isotope from a Carbon atom that has isotope 3.
```
scaffold {
  id: 0
  smarts: "[3C]"
  isotope {
    atom: 0
    isotope: 0
  }
}
```
If that runs on `[3C]C`, which is deficient in Hydrogens, it produces '[C]C` which
I think is correct. The input molecule did not have a proper hydrogen count,
changing the isotope has nothing to do with that.

If we add an `unfix_implicit_hydrogens` directive,
```
scaffold {
  id: 0
  smarts: "[3C]"
  isotope {
    atom: 0
    isotope: 0
  }
  unfix_implicit_hydrogens: 0
}
```
Now the output contains no square brackets. The unfix_implicit_hydrogens directive
was applied to matched atom 0.

As a convenience, an isotope directive can be done on one line
```
atom_and_isotope: [4, 1]
```
places isotope 1 on atom 4. Just as with the single_bond attribute above, this is
implemented as a repeated field, if there were multiple isotopes applied, it
would be equivalent to
```
atom_and_isotope: [4, 1, 3, 7]
```
with atom 3 getting isotope 7 in addition. These conveniences are convenient, but
less descriptive, and less "safe".


### Inactive
Dealing with differential reactivity can be very complex.
Generally, best practice would be to concentrate such efforts
on the reagent preparation step, where a great deal of detailed
effort can be devoted to identifying the reacting atoms, possibly
ending up with a set of carefully isotopically labelled reagents.

While I believe that is a fundamentally better way to operate,
reaction files do have the ability to specify motifs that cause
the query match to not happen. Note that the same could be
achieved with the use of a query file in the reaction, as we will see.

We react an aniline with an acid, but not if there is an ortho
Fluorine - I have no idea if that is a thing, but it is a nice
simple example. First with no constraints on the aniline
```
scaffold {
  id: 0
  smarts: "[NH2]-c(:c):c"
}
sidechain {
  id: 1
  reagent: "OC=O"
  smarts: "OC=O"
  remove_atom: 0
  join {
    a1: 0
    a2: 1
    btype: SS_SINGLE_BOND
  }
}
```
But if an inactivating directive is added
```
scaffold {
  id: 0
  smarts: "[NH2]-c(:c):c"
  inactive  {
    query {
      smarts: "F-c:c-[NH2]"
    }
  }
}
```
the ortho-fluoro variant now reports no matches.

We could achieve the same thing by using a query file or with
an inline query. The query for the requirement looks like
```
query {
  smarts: "[NH2]-c(:c)(:c)"
  environment_no_match {
    attachment {
      attachment_point: [2, 3]
      btype: SS_SINGLE_BOND
    }
    smarts: "F"
  }
}
```
This could be placed in a file, "aniline.qry" and incorporated as
```
  query_file: "aniline.qry"
```
Or it could also be incorporated directly into the reaction file as
```
scaffold {
  id: 0
  query {
    query {
      smarts: "[NH2]-c(:c)(:c)"
      environment_no_match {
        attachment {
          attachment_point: [2, 3]
          btype: SS_SINGLE_BOND
        }
        smarts: "F"
      }
    }
  }
}
```
The nested `query` directives are needed. While this nicely
demonstrates the flexibility of protos, I think in this case the
`query_file` directive would be better. That way the query is also
available to things like `tsubstructure`.

In summary, the `inactive` directive might be useful, but putting
such complexity into a query file, where it can be reused, should
generally be preferred.

### Keep Fragment
`fileconv` has extensive fragment handling means, but so does trxn.
You can specify matched atoms that specify fragments that are to
be retained. For example if you wanted to keep all fragments with
more than 1 isotope 3 atom, that might be
```
scaffold {
  id: 0
  smarts: "([3C].[3C])"
  keep_fragment: 0
}
```

## Troubleshooting

| Symptom | Check |
| --- | --- |
| No scaffold or sidechain match | Search its native query with `tsubstructure -q RXN:...`; check standardisation, aromaticity, hydrogen and charge constraints. |
| Products have several substitutions | Default scaffold processing applies successive hits; try `-m each` for separate single-site products. |
| Expected regioisomers are missing | Check query uniqueness/symmetry settings and `-u`/`-k`, then use the intended `-m`/`-M` enumeration mode. |
| Repeated product structures | Distinct embeddings or donors can give the same structure. Use `-d`, `-d -d`, or `unique_molecules` after deciding which matches to enumerate. |
| Leaving atoms remain disconnected | Use the intended `remove_atom` or `remove_fragment` operation; merely breaking a bond does not remove its atoms. |
| A bracketed atom has the wrong hydrogen count | Check explicit versus implicit hydrogens and [unfixing hydrogen information](#unfix-implicit-hydrogens). |
| Valence-invalid products | Add `-V invalid` to capture them in `invalid.smi`; inspect the edits and attachment positions. `-V NONE` discards them without saving examples. |
| Products are valid but unexpectedly non-aromatic | Specify concrete changed bond orders and inspect [Kekule adjustment](#toggle-kekule-form). Valence checks alone do not test intended aromaticity. |
| Stereo is missing or changed | Check [native stereo operations](#stereochemistry), including retention/replacement, inversion and creation; do not infer implementation from accepted SMIRKS syntax. |

During development, use small reactant sets with expected products. Include
negative examples and multiple reactive sites. Review generated structures,
not just return codes or product counts. Use `-z` options deliberately for
[unreactive molecules](#unreactive-molecules); silently skipping every input
can otherwise obscure a query mismatch.

### Toggle Kekule Form
One of the significant limitations of LillyMol is the dependence
on Kekule forms. This can create problems when doing reactions.

It may be necessary to ensure that a reagent is in
a particular Kekule form. This can be accomplished by something like
```
toggle_kekule_form {
  bond {
    a1: 0
    a2: 1
    btype: SS_SINGLE_BOND
  }
}
```
If the current Kekule form is for there to be a single (and aromatic) bond between
matched atoms 0 and 1, this will be a no-op. Otherwise it will attempt to
rearrange the bonds in order to achieve the desired bonding. This usually
works fine, but can fail...

Place this directive inside the relevant scaffold or sidechain. It constrains
the starting Kekule form; explicit bond edits describe the intended product.
See the native [benzothiazole example](../../data/hartenfeller/native/04_benzothiazole_aldehyde.textproto)
for their combined use. Check the resulting aromaticity as well as valence.


## Advanced Reaction Directives

These examples extend the basic removal, joining and bond-change operations.
Consult the [reaction proto reference](../Molecule_Lib/reaction_proto.md) for
message definitions.

### No-Op Reaction
There have been circumstances where a reaction was needed, which did
nothing to its inputs, just reported a successful outcome. The
`noop_reaction` attribute specifies such a condition. It does not
work with `trxn`.

### Stereochemistry
Stereochemistry can be challenging in LillyMol reactions.

Currently chirality is not properly supported in smirks, so
```
trxn -K '[Cl:1][C:2][C:3].[I:4]>>[Cl:1][C@H:2]([C:3])[I:4]' ...
```
is accepted, but the chirality is silently dropped: the product has no `@`
(from `ClCC` and `I` the output is `ClC(C)I`).

For native reactions, `invert_chirality` and `remove_chirality` act on existing
centres. `replace_atom` can preserve a centre while replacing one attachment,
and `reaction_stereo_center` can describe an explicitly ordered new centre.

CIP-style `cip_stereo` directives are also available, but LillyMol's CIP
assignment remains limited to the first shell of attached atoms. They are useful
when that shell distinguishes the substituents, not a general R/S assignment
solution. For example:
```
scaffold {
  id: 0
  smarts: "ClC(F)"
}
sidechain {
  id: 1
  reagent: "I"
  smarts: "I"
  join {
    a1: 1
    a2: 0
    btype: SS_SINGLE_BOND
  }
}
cip_stereo {
  atom {
    component: 0
    atom: 1
  }
  rs: CIP_S
}
```
which generates `Cl[C@H](F)I` as a product (the same stereoisomer as `I[C@H](Cl)F`).
The sidechain is a fixed reagent, so do not give a file for it on the command line:
the command is `trxn -P cip.rxn cs.smi`, with only the scaffold file.
Do not supply an extra file for the fixed reagent.
Note that the `cip_stereo`
specification is an attribute of the reaction itself. This will usually
be the case, where a newly created centre must be given a specific
chirality.

If on the other hand, if the atoms involved can be localised to one of
the reagents, the CIP stereo specification can be a property of that location.

For example, we might have a set existing molecules, and need to enforce
a specific chirality, that might look like
```
scaffold {
  smarts: "C[CD3H](N)a"
  cip_stereo {
    atom: 1
    rs: CIP_R
  }
}
```
where the CIP stereo designator is fully contained within the scaffold.
Same for any 'sidechain' specificication. Again, until shell expansion is
implemented, this will remain challenging.

Stereochemistry likely spans multiple components, and therefore
is a property of the reaction, and not of any component. A simple, but
quite verbose, example is
```
scaffold {
  id: 0
  smarts: "C[CD3]([Cl])N"
}

reaction_stereo_center {
  center {
    atom {
      component: 0
      atom: 1
    }
  }
  top_front {
    atom {
      component: 0
      atom: 0
    }
  }
  top_back {
    atom {
      component: 0
      atom: 2
    }
  }
  left_down {
    atom {
      component: 0
      atom: 3
    }
  }
  right_down {
    implicit_hydrogen: true
  }
}
```
To specify a chiral center five atoms must be specified,
the center and either 3 or 4 attached atoms. These have names
indicative of their spatial positions. Each one can be either a
matched atom, in which case it must specify that component and
atom, or it can be an implicit_hydrogen. This is a proto oneof.

When give the smiles `CC([Cl])N` as input, it generates `C[C@H]([Cl])N`.

The `reaction_stereo_center` proto also has an `optional` directive
which means that the stereo center is created if possible, but ignored
otherwise.

Components have both `invert_chirality` and `remove_chirality` directives
which operate on their own matched atoms.

A site-level `cip_stereo` directive uses the local matched-atom position:
```
cip_stereo {
  atom: 2
  rs: CIP_R
}
```
But note that support for Cahn Ingold Prelog type chirality is
currently only rudimentary in LillyMol. But this offers the
advantage of brevity. The current limitation is that shell
expansion is not implemented, so only the adjacent atoms
are considered when deciding on the chirality.

### Stereo Preserving Atom Replacement
Unfortunately `trxn` performs its operations sequentially on a Molecule
object. The Molecule is smart, and when it detects that an atom that is
part of a chiral center has been removed, or unattached, it will
destroy that chiral center. Generally this is a good thing, but in
the case of a reaction, might not be what is desired. Frequently
the objective is to preserve the chirality of an atom, but to
make a change to one of its attachments.

To deal with that particular case the `replace_atom` directive is used.
Whereas join specifies two atoms between which a bond is to be
made, `replace_atom` is different. If the first atom in the replacement
is part of a chiral center, that chiral center is altered to include
the new atom. Consider the chiral molecule generated above, `C[C@H]([Cl])N`.
When reacted with
```
scaffold {
  id: 0
  smarts: "C[CD3]([Cl])N"
  remove_fragment: 2
}
sidechain {
  id: 1
  reagent: "Br"
  smarts: "*"
  replace_atom {
    c1 {
      component: 0
      atom: 2
    }
    a2: 0
  }
}
```
generates `C[C@H](Br)N`. Note there is an unfortunate quirk, `remove_atom: 2` does
not work in this case. Atom removals are done earlier in processing, whereas
fragment removals are done later. This would be difficult to alter.

### Inverting isotopes (uncommon).

A matched atom can have its isotopic information inverted.
```
name: "invert isotope"
scaffold {
  id: 0
  smarts: "a"
  invert_isotope {
    atom: 0
    isotope: 2
  }
}
```
Any matched atom with an existing isotope of 0, will be set to 2. Any
atom with an existing isotope will be set to 0.

### Copying Isotopes (uncommon).
We recently encountered a need to transfer isotopic information from an atom
that was being removed to an atom that was to be retained. And of course this would
also work even if the source atom was not being removed.

Note that if you are merely changing an element, that operation will preserve any
existing isotopic information. This functionality is only needed when involving
different matched atoms.

Within the scaffold, only matched atom numbers can be specified. In a case where
sidechain atoms had certain isotopic values, the task was to remove the sidechain,
while transferring the isotopic informaion from the first sidechain atom to the
ring atom that remains. The sidechain was to be deleted. This can be accomplished with
```
name: "remove sidechain"
scaffold {
  id: 0
  smarts: "[R]!@-*"
  copy_isotope {
    from: 1
    to: 0
  }
  break_bond {
    a1: 0
    a2: 1
  }
  remove_fragment: 1
}
```
There is however the possibility of ambiguity in cases where there are multiple
substituents to the same ring atom. The result will be arbitrary.
### 3D
While the primary purpose of `trxn` is manipulating connection
tables, it is fully 3d aware if the input data contains
3d structural information.

The queries that define the reaction define atom numbers that
are used as directives for breaking and forming bonds, etc..
Those same atom numbers are available for setting bond lengths,
bond angles and torsions. By convention, when a value is set
the first atoms in the specification are held still and the
subsequent atoms move. For example, a bond length is defined
by two atoms and a distance. The first atom will be held
stationary, and the second atom, and all atoms attached to it, will move along
the line defined by the bond. A bond angle
requires three atoms, and in that case, the first two atoms
are held stationary, and the third atom, and all atoms attached to it, move.
Similar for torsions.

For example

```
bond_length {
  a1: 3
  a2: 2
  distance: 1.45
}
```
would see matched atom 3 held in place, and matched atom 2, and all atoms
attached to it,
moved along the existing vector so that the separation becomes 1.45.
Note however that there has been no specification on bond angles or torsions, so this
is very unlikely to be a realistic geometry. Note that the
bond_length directive is a proto oneof, and so rather than
atom numbers components can be specified.
```
bond_length {
  c1 {
    component: 1
    atom: 3
  }
  a2: 2
  distance: 1.45
}
```
shifts the fragment defined by matched atom 2 in our component
so that it is 1.45 Angstroms away from matched atom 3 in component 1.

Bond angles and dihedral angles behave similarly.

#### Coordinate Transfer
A common operation is to replace a given sidechain with a different one,
while preserving aspects of the existing positioning. In order to be solvable
a minimum of 3 matched atoms must be specified. If fewer than 3 matched
atoms are used, you will manually need to set the angles. Here is an example
of replacing a fragment, and manually specifying the geometry.

The example describes an aromatic ring that has a substituent that is
to be replaced with a different one. Within the scaffold, three matched
atoms are defined, and the exocyclic bond is broken, and the old fragment
removed.

The sidechain is defined by an isotopic label, and joined to the scaffold
in a typical 2d way. What makes this a 3D operation is the `coordinate_transfer`
directive, which says that matched atom 0 in the sidechain should go in the
same location as matched 2 in component 0 (the scaffold). That is the atom
that was removed.
Note that the `bond_length` directive is processed after the `coordinate_transfer`
directive.

Note that this example has only one `coordinate_transfer` directive, so the
orientation of the fragment is undefined - it preserves whatever
orientation it had. This may be desirable or not.
```
scaffold {
  id: 0
  smarts: "a:a!@A"
  break_bond {
    a1: 1
    a2: 2
  }
  remove_fragment: 2
}

sidechain {
  id: 1
  smarts: "[1]~[!#1]"
  join {
    a1: 1
    a2: 0
    btype: SS_SINGLE_BOND
  }

  coordinate_transfer {
    atoms {
      c1 {
        component: 0
        atom: 2
      }
      a2: 0
    }
  }

  bond_length {
    c1 {
      component: 0
      atom: 1
    }
    c2 {
      component: 1
      atom: 0
    }
    distance: 1.42
  }

  bond_angle {
    c1 {
      component: 0
      atom: 1
    }
    c2 {
      component: 1
      atom: 0
    }
    c3 {
      component: 1
      atom: 1
    }
    angle: 108
  }

  dihedral_angle {
    c1 {
      component: 0
      atom: 0
    }
    c2 {
      component: 0
      atom: 1
    }
    a3: 0
    a4: 1

    angle: 90
  }
}
```
This is very complex, but mostly seems to work. Note however that in some
test cases, some dihedral angles came out as -90 instead of 90. The cause
is unclear.

#### 3D positioning
If you are starting with two fragments with arbitrary spatial orientations and positions, and
wish to join them in a spatially reasonable way, one of the fragments will need to
be translated and rotated so the atoms in each fragment are "pointed towards" each
other in a plausible way. This is accomplished with the `align_3d` directive in
the InterParticleBond message, the `join` directive. For example to perform
an acid + amine reaction in 3d one could use
```
name: "acid_amine"
scaffold {
  id: 0
  smarts: "[OH]-C(=O)*"
  remove_atom: 0
}
sidechain {
  id: 1
  smarts: "NC"
  join {
    a1: 1
    a2: 0
    align_3d: 1.32
  }
  bond_angle {
    c1 {
      component: 0
      atom: 1
    }
    a2: 0
    a3: 1
    angle: 108.0
  }
  dihedral_angle {
    c1 {
      component: 0
      atom: 3
    }
    c2 {
      component: 0
      atom: 1
    }
    a3: 0
    a4: 1
    angle: 145
  }
}
```
This not only positions the amine "pointing towards" the acid, 1,32 Angstroms away,
but then once that has been done, sets various bond angles and dihedrals - in this case just one of
each, but those are repeated messages.

This functionality is accomplished by the `Position3D` function, which operates on
fragments within the same molecule.

Within 2D `trxn` a common reaction is acid + amine. That can be accomplished
via reactions, as demonstrated above, or the underlying function can be called directly.
The scenario is to have an acid that is fixed in space, and we have a
list of 3D amines that are randomly positioned and oriented, and which each
need to be positioned near the acid for bond formation.

If doing this in python, a typical sequence of code might look like
```
# Read 3d acid molecule from somewhere. Save the number of atoms.
acid = read_from_somewhere()
atoms_in_acid = acid.natoms()

# Identify the atom in ‘acid’ that will form the bond -
# for simplicity we  assume the [OH] has been stripped off.
# This function presumably does some kind of substructure search,
# or maybe just look for an isotopically labelled atom, or...
acid_atom = identify_acid_join(acid)

# Read a list of amines from somewhere and iterate through them.
for amine in amines:
  # Which atom in this amine is the join atom - the N atom.
  amine_atom = identify_amine_atom(amine)

  # make a copy of the acid so we can add to it and change it
  # and leave `acid` ready for the next fragment.
  mcopy = copy.copy(acid)

  # Add the amine – no bonds created, two fragments in mcopy,
  # no change in `amine` atom positions.
  mcopy += amine

  # Orient the atoms in the fragment
  Position3D(mcopy, acid_atom, distance, atoms_in_acid + amine_atom)

  # Now that it is positioned, add a bond.
  mcopy.add_bond(acid_atom, atoms_in_acid + amine_atom, SINGLE_BOND)

  # Further processing on the newly formed amide `mcopy`.
```
Note that we did not really need to make a copy of `acid`. We could
have added each `amine` to `acid` and then when work began on the
next amine, `acid.resize(atoms_in_acid)` would remove all the atoms
that had been added by the previous amine, leaving the acid in its
original form. Depends on what subsequent processing might have
done with the newly formed molecule.

In the repo there is an example python script that was used for
testing `Position3D`, [test_position_3d](/contrib/bin/test_position_3d.py).
That tool looks for all breakable bonds in a
set of molecules, breaks each of those bonds, randomly positions
one of the fragments, and then re-assembles the starting molecule.

Given 10k random molecules from Chembl, this generates 76k
broken and rejoined molecules and takes about 10 seconds.

That script also demonstrates how you can them perform a systematic
dihedral scan around the newly formed bond, to whatever degree of
granularity is needed. Of course if you have specified a dihedral
angle in the reaction, this is not necessary.

## Smiles Quirk
While trxn can be very efficient, there is a feature of the smiles
language that can lead to very efficient reaction enumeration. The
smiles 'C1.C1' is a valid smiles for ethane, and `C1CC2.C1CC2`
is the same as `C1CCCCC1`, etc. So if you were to start with
isotopically labelled reagents, you could use text processing
to convert those isotopes to ring opening/closing numbers, join
the reagents as text, and have `fileconv` read the resulting
smiles. This avoids general reaction matching, but requires carefully controlled,
potentially error-prone preprocessing. It is a specialised alternative, not
the recommended starting point for reaction enumeration.

### Historical
The original reaction specification scheme for `trxn` was based on an
old file format from Cerius-2. Those reaction files are still recognised
but no new functionality is being added to them. They are not documented
here.
