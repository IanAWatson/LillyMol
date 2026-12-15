# reagent_shape_similarity

## Problem Statement

Given a set of reagents whose 3D conformers have already been placed into a
common anchor frame - for example, every carboxylic acid aligned so its
hydroxyl oxygen sits at the origin, its carbonyl carbon lies on the X axis,
and its carbonyl oxygen lies toward +Y, via a reactive-group query and
`align_molecule` - `reagent_shape_similarity` computes a
pairwise 3D similarity between every pair of reagents, using a ROCS-style
Gaussian atom-atom overlap sum. Optionally it also reports an electrostatic
(partial-charge) similarity for the same winning pose.

This tool does **no alignment of its own**. It assumes the input coordinates
already share a common reference frame, and only scores.

## Background: the anchor idea

Full 3D shape comparison (ROCS and similar tools) requires searching over
the relative 6-degree-of-freedom rigid-body pose between two molecules,
which is the expensive part of shape comparison. If every reagent is
anchored at a common reactive-group frame first, most or all of that search
disappears, and how much is left over depends on the reagent class:

- **Carboxylic acid** (`[OD2H]-C=O`, 3 chemically distinct matched atoms):
  fixing atom 0 at the origin, atom 1 on +X, and atom 2 toward +Y fully
  determines the pose. Zero rotational degrees of freedom remain - no
  search is needed, and this tool should be run *without* `-r`.
- **Primary amine** (only the N and its one attached carbon are chemically
  distinguishable; the two N-H's are symmetric): a 2-point anchor leaves
  **one continuous rotational degree of freedom** about the shared N-C
  (X) axis. This tool searches that rotation when `-r` is given.
- Other reagent classes with a discrete symmetry (e.g. a secondary amine's
  two carbon substituents, which could be labelled either way by the query
  match) are not handled by this tool - that would need trying each
  discrete assignment and keeping the best, which is a different kind of
  search than the continuous one `-r` performs.

The scoring itself (`shape_overlap_lib.h`/`.cc`) does not care which case
produced its input coordinates - it just scores two sets of already-
positioned atoms. The anchor-dependent part is entirely in the upstream
alignment step (`align_molecule`), not in this tool.

## Usage

```
Pairwise 3D shape-overlap similarity between already-aligned reagents.
Input molecules must already share a common 3D anchor frame (e.g. produced
by align_molecule against a reactive-group query) - this tool does no
alignment of its own, only scoring.
 -P <atype>     atom typing specification used to restrict overlap to
                same-type atom pairs (default: no restriction, score every
                heavy-atom pair regardless of type).
 -a <alpha>     Gaussian decay constant (default: 2.0, OpenEye ROCS's
                published default).
 -H             include explicit hydrogen atoms in the overlap sum
                (default: heavy atoms only).
 -n <n>         treat consecutive same-named input records as up to <n>
                conformers of one reagent (input-side filter, assuming
                conformers are sorted best-first e.g. by energy); a
                reagent pair's score is the best score over all
                conformer-pair combinations. Default: every input record
                is its own reagent (no conformer grouping).
 -M <n>         keep only the <n> top-scoring neighbours per reagent in the
                output (output-side filter, independent of -n). Default:
                write every pairwise score (full all-pairs output).
 -r             the input anchor only fixes 2 points (e.g. a primary
                amine), so one rotational degree of freedom about the
                shared X axis remains undetermined - search over that
                rotation for the best-scoring relative angle for every
                conformer pair. Do not use this for anchors that already
                fix 3 points (e.g. a carboxylic acid).
 -F <n>         skip pairs whose heavy atom counts differ by more than <n>
                (cheap heuristic pre-filter).
 -F ring=<n>    skip pairs whose ring counts differ by more than <n>.
 -F arom=<n>    skip pairs whose aromatic ring counts differ by more than
                <n>.
 -F bound=<x>   skip the expensive -r rotation search whenever a cheap,
                rigorous upper bound on the best achievable rotated score
                already falls below <x>. Has no effect without -r.
 -F tanimoto=<x> only meaningful together with -P: skip pairs whose sets of
                distinct atom types have a Tanimoto similarity below <x>.
 -F axis=<r>    only meaningful together with -r: atoms within <r> of the
                shared X axis are excluded from the per-angle rotation
                search. See "Tuning and performance" below - this is not,
                in practice, a useful speed lever on typical reagent data.
 -F maxdx=<x>   skip individual atom pairs (not whole reagent pairs)
                separated by more than <x> along the shared X axis. On by
                default; see "Tuning and performance" below.
 -C <method>    also compute an electrostatic similarity using per-atom
                partial charges from <method> (one of, case-insensitive:
                gasteiger, gasteiger_rdkit, huckel, gasteiger_huckel,
                abraham). Requires -2. See "Electrostatic similarity"
                below.
 -X             strip explicit hydrogen atoms from every input molecule
                right after reading.
 -S <fname>     write shape-similarity results to <fname> as
                nnbr::NearNeighbours textproto.
 -2 <fname>     write electrostatic-similarity results to <fname>, same
                format as -S. Required if -C is given.
 -v             verbose output.
```

## Input

Molecules whose 3D coordinates have already been placed into a common
anchor frame, in LillyMol's 3D-SMILES format (the `{{x,y,z}}`-per-atom
notation). 3D-SMILES is a valid SMILES string - it carries full
connectivity, not just coordinates - so no accompanying `.sdf` is needed.

By default, every input record is its own reagent. If `-n <n>` is given,
consecutive records sharing the same name are instead treated as up to
`<n>` conformers of one reagent (extras dropped, with a warning); this
assumes conformers of the same reagent are adjacent in the input and sorted
best-first (e.g. by energy), typically because they came from a conformer
generator applied to one input structure at a time. A reagent pair's score
is then the best score over every (conformer of A, conformer of B)
combination - the "best conformer pair" convention.

If any two reagents end up with the same name after reading (e.g. because
conformer-generation output was never renamed from the source reagent
name), the duplicated names are made unique by appending `.0`, `.1`, ...
to every occurrence, with one warning per duplicated name.

## Output

For every reagent, one `nnbr::NearNeighbours` record (see
`Utilities/GFP_Tools/nearneighbours.proto`) is written to the `-S` file,
listing that reagent's score against every other reagent - a full
all-pairs comparison by default, or only the top `-M <n>` scoring
neighbours if `-M` is given. This is the same proto and text-printing
convention already used by `Utilities/General/grid_overlap.cc` for a
different 3D-overlap tool, so existing tooling that reads
`nnbr::NearNeighbours`/`nnbr::Nbr` can read this output unchanged.

Example output line (one reagent per line, `-M 3`):
```
name: "CHEMBL403325" nbr { id: "CHEMBL1170054" dist: 18.1881504 } nbr { id: "CHEMBL1170061" dist: 18.1879902 } nbr { id: "CHEMBL1182776" dist: 16.0341816 }
```

`dist` is the raw Gaussian overlap sum, not a normalized similarity - it is
larger for a bigger reagent compared to another bigger reagent, simply
because there are more atom pairs contributing. A self-comparison (a
reagent against an identical copy of itself) gives the maximum possible
value for that reagent; there is currently no built-in normalization
(e.g. a shape Tanimoto) - if a bounded, size-independent similarity is
needed, normalize downstream using each reagent's self-score.

## A minimal example

Align a set of carboxylic acid reagents against their reactive-group query
first (see `align_molecule`), then compare them pairwise, keeping only the
10 best neighbours per reagent:

```
align_molecule -s '[OD2H]-C=O' ... acids.smi > acids_aligned.smi
reagent_shape_similarity -M 10 -S acids.nn.textproto acids_aligned.smi
```

For a reagent class with one remaining rotational degree of freedom (e.g.
primary amines anchored on N and its one carbon substituent), add `-r`:

```
reagent_shape_similarity -r -M 10 -S amines.nn.textproto amines_aligned.smi
```

## Electrostatic similarity (-C / -2)

With `-C <method>`, the tool also computes, for the same winning conformer
pair that produced the shape score (and, with `-r`, at the *same* rotation
angle that maximized the shape score - not an independently re-optimized
charge alignment), a Carbo/Hodgkin-style normalized electrostatic
similarity using per-atom partial charges from `<method>`
(`Molecule::PartialCharges`). This is the same pairwise Gaussian-overlap
formula as the shape score, just with each atom's weight set to its
partial charge instead of a constant 1.0, normalized by each reagent's
self-overlap:

```
sim(A, B) = Score(A, B) / sqrt(Score(A, A) * Score(B, B))
```

The result is bounded to [-1, +1]: +1 means identical charge distributions
in the aligned frame, -1 means exactly anti-correlated (e.g. every charge
flipped in sign at the same positions), 0 means uncorrelated.

Electrostatic similarity is reported, never used for ranking - the shape
score from `-S` is always the sole criterion for which neighbours are kept
and in what order. `-2 <fname>` is required together with `-C`, and
receives a second, complete `nnbr::NearNeighbours` file with the *same*
reagent names and the *same* neighbour set and order, per reagent, as the
`-S` file - only the `dist` values differ (shape vs. charge similarity).
This is a deliberate, separate-file design rather than a second field
packed onto the existing `Nbr` message, so every existing consumer of
`nnbr::Nbr`/`nnbr::NearNeighbours` keeps working unchanged against either
file on its own.

```
reagent_shape_similarity -C gasteiger -2 charge.nn.textproto \
    -M 10 -S shape.nn.textproto acids_aligned.smi
```

If partial-charge calculation fails for a reagent (most commonly because
it contains an element the charge model does not support, e.g. boron),
that reagent is dropped **entirely** - excluded from both output files,
not just from the electrostatic one - with one warning to stderr. This
keeps one unsupported molecule in a large batch from aborting the whole
run, and avoids a reagent that has a shape score but no charge score
against every other reagent.

The `-F` pre-filters (heavy atom count, ring count, aromatic ring count,
atom-type Tanimoto/empty-intersection) apply at the whole-reagent-pair
level, before any per-conformer scoring. A pair skipped by one of those
never gets either a shape score or a charge similarity computed, even
though none of those filters are actually about charge.

## Atom typing and the -P option

`-P <atype>` restricts the overlap sum to atom pairs of equal type (using
LillyMol's usual `Atom_Typing_Specification` scheme - see
[atom_typing.md](../Molecule_Lib/atom_typing.md)). Without `-P`, every
heavy-atom pair contributes regardless of type. With `-P` active, two
additional checks become available:

- A **rigorous** check runs unconditionally: if two reagents have no atom
  type in common at all, their overlap can only ever be exactly 0 under
  `-P`, so the pair is skipped without being scored - this never discards
  a pair the real computation would have scored differently.
- `-F tanimoto=<x>` additionally skips pairs whose atom-type sets have a
  Tanimoto similarity below `<x>` even when some overlap exists. This is a
  heuristic, not a rigorous bound - type sets are aggregated over the
  whole reagent, not pairwise-position-specific, so a low-but-nonzero
  overlap could in principle still score well.

## Tuning and performance

Exhaustive all-pairs comparison is expensive at realistic reagent-set
sizes (tens or hundreds of thousands of reagents), and the `-r` rotation
search is roughly an order of magnitude more expensive per pair than
direct scoring (it tries ~46 trial angles by default: 36 coarse steps plus
10 refinement steps). The `-F` options exist to prune work before it is
done, cheapest first:

1. **Heavy atom count / ring count / aromatic ring count** (`-F <n>`,
   `-F ring=<n>`, `-F arom=<n>`) - reagent-level, essentially free,
   heuristic (not provably safe, but chemically defensible: a pair whose
   sizes or ring systems differ wildly has little chance of a high shape
   overlap).
2. **Atom-type Tanimoto / empty intersection** (only with `-P`) - see
   above.
3. **Rotation upper bound** (`-F bound=<x>`, only with `-r`) - a rigorous,
   cheap (one ordinary score evaluation, not a full rotation search) upper
   bound on what the real rotation search could ever find for a given
   conformer pair. A pair whose bound already falls below `<x>` cannot
   possibly beat `<x>` however the real search is run, so this is safe to
   use without second-guessing it.
4. **`-F maxdx=<x>`** - on by default (not something you need to opt into
   to benefit from it). This is a within-pair optimization, not a
   whole-pair filter: individual atom pairs separated by more than `<x>`
   along the shared X axis are never evaluated at all, since rotation
   about X never changes any atom's X coordinate, so the true distance
   between two atoms is always at least their X separation - once that
   alone makes the Gaussian term negligible, no rotation could ever bring
   it back into relevance. This measurably reduces work on typical reagent
   data, because real molecules have substantial X-extent relative to the
   Gaussian's effective range.

`-F axis=<r>` (also only with `-r`) exists but, in testing on real aligned
reagent data, is **not** a useful speed lever: real aligned reagents have
a hard gap in the atom-distance-from-axis distribution between the anchor
atoms (sitting exactly on the axis) and the first real bonded substituent
(a normal bond length away, ~1.4-1.5 Angstrom), with essentially no atoms
in between. Raising `<r>` below that gap buys nothing beyond the tight
default; raising it past the gap starts discarding real chemistry for only
a small speed gain. `-F maxdx=<x>` above, which prunes whole atom pairs by
their X separation rather than near-axis atoms by their distance from the
axis, is the one that actually helps - it benefits from real reagents'
substantial X-extent rather than running into this near-axis gap. See
`shape_overlap_lib.h`'s `BestRotationScore` doc comment for the measured
numbers behind this.

Stripping explicit hydrogens (`-X`) before scoring, when hydrogens are
present in the input but not wanted in the overlap sum (`-H` not given,
the default), removes the per-atom cost of carrying them through atom
typing and ring/aromaticity computation - it does not change the result in
the usual case, since scoring already excludes explicit H by default.

## Known limitations

- No alignment is performed - a garbage or inconsistent anchor in the
  input produces a meaningless score with no warning.
- Only a continuous rotational degree of freedom (`-r`) is handled.
  Reagent classes with a discrete arm-symmetry ambiguity (e.g. a secondary
  amine's two carbon substituents) are not supported.
- The overlap formula is the standard pairwise-Gaussian-sum approximation
  to shape similarity, not a full higher-order (inclusion-exclusion)
  overlap - it overcounts regions where three or more atoms overlap
  simultaneously. This effect is small for sparse heavy-atom molecules,
  but is not corrected for.
- `dist` in the output is a raw overlap sum, not a normalized, bounded
  similarity.
