# Ring membership versus ring-bond counts

The ring-bond-count definitions are now the catalog defaults. `R0` remains
unchanged; `R1` uses `x2`, benzodiazepine junctions use `x3`, and
`fr_junctionbond` uses `[x3]~[x3]` in place of `fr_bicyclic`. The tables below
record the experiments that led to those choices.

This experiment tests candidate replacements for the six fragment queries
containing ring-membership (`R`) predicates. It uses the Python bindings and the
same LillyMol-standardized `rand100k.smi` structures as the descriptor comparison.
RDKit rejects one input, leaving 99,999 comparable molecules. Both engines use
the **same candidate SMARTS** for each candidate comparison below.

For a fixed molecular graph, an atom's ring-bond count is the number of incident
bonds that lie on cycles. It does not depend on which complete ring basis is
chosen. The number of perceived rings containing that atom can vary with SSSR
and symmetrized-ring choices.

| Change | Meaning and limitation |
| --- | --- |
| `R0` to `x0` | Both specify an atom outside rings; this gains little because the zero/nonzero distinction is already stable. |
| `R1` to `x2` | Replaces membership in exactly one perceived ring with two incident ring bonds. Includes degree-two atoms on shared paths that can belong to several perceived rings. |
| `R2` to `x3` | Replaces exactly two perceived rings with three incident ring bonds. Targets ring junctions, but is not equivalent: `R2` atoms can have two, three, or four ring bonds, and a three-ring-bond atom need not have `R2` membership. |

## Results

The first two numeric columns count molecule/descriptor disagreements between
LillyMol and RDKit. The last column counts how many LillyMol descriptor values
change when adopting the candidate definition, including changes on molecules
where the original two toolkits agreed.

| Descriptor | Disagreements with R | Disagreements with x | Changed LillyMol counts |
| --- | ---: | ---: | ---: |
| `fr_lactone` | 2 | 0 | 0 |
| `fr_unbrch_alkane` | 0 | 0 | 0 |
| `fr_bicyclic` | 1018 | 14 | 5591 |
| `fr_benzodiazepine` | 0 | 0 | 0 |
| `fr_Ndealkylation2` | 85 | 1 | 572 |
| `fr_HOCCN` | 1 | 1 | 4 |

[Full SMARTS and numeric results](ring_predicate_comparison.tsv).

The remaining candidate disagreements (14 for `fr_bicyclic`, one each for
`fr_Ndealkylation2` and `fr_HOCCN`) have corresponding aromaticity/bond-type
differences. Their ring-bond counts agree. These experiments preceded adoption of the defaults.

`R1` to `x2` looks useful for lactones, cyclic N-dealkylation sites, and the
cyclic-amine branch of `fr_HOCCN`. The benzodiazepine candidate produced the same
counts in this sample; its intended restriction against additional ring fusions
still merits explicit chemical review. These are local connectivity constraints,
not a universal encoding of a ring-system definition.

## Defining a junction-bond feature

Replacing `[R2][R2]` with `[x3][x3]` greatly improves agreement but changes 5,591
LillyMol counts. The implicit bond still means single or aromatic, making it
sensitive to aromaticity/bond representation. Explicitly specifying the intended
bond predicate gives:

| Candidate | Meaning | Disagreements in 99,999 molecules |
| --- | --- | ---: |
| `[x3][x3]` | Single or aromatic bond between atoms with three ring bonds | 14 |
| `[x3]~[x3]` | Any bond between atoms with three ring bonds | 0 |
| `[x3]@[x3]` | A ring bond between atoms with three ring bonds | 0 |

`[x3]~[x3]` is a graph-connectivity feature and avoids dependence on aromaticity
for this particular count. `[x3]@[x3]` additionally requires the connecting bond
to be in a ring. Neither expression is a count of bicyclic ring systems or a
guarantee that the bond is a shared fusion bond in a chosen ring basis.

The controls show why changing the definition deserves a new, descriptive name:

| Structure | LillyMol R2-R2 | RDKit R2-R2 | LillyMol x3-x3 | RDKit x3-x3 |
| --- | ---: | ---: | ---: | ---: |
| benzene | 0 | 0 | 0 | 0 |
| naphthalene | 1 | 1 | 1 | 1 |
| decalin | 1 | 1 | 1 | 1 |
| spiro | 0 | 0 | 0 | 0 |
| norbornane | 2 | 2 | 0 | 0 |
| adamantane | 3 | 0 | 0 | 0 |
| cubane | 4 | 0 | 12 | 12 |

Norbornane and adamantane have separated bridgeheads, so an adjacency-of-junctions
feature is zero. All cubane atoms have three ring bonds, giving 12 matching edges
in both toolkits. A further control joining two adamantane bridgeheads by a
single non-ring bond gives one match to `[x3]~[x3]` and zero to `[x3]@[x3]` in
both engines. The distinction between these two candidate definitions is real,
even though their counts happened to be identical in the 100k sample.
