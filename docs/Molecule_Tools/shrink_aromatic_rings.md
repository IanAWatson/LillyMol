# Contracting fused aromatic rings

`shrink_aromatic_rings.sh` applies a ring-contraction reaction independently at
each scaffold embedding and writes only products whose aromatic atom count is
at least the parent's count minus one. The default reaction contracts a
heteroatom-containing six-membered ring in an isolated aromatic 6/6 system.

```shell
PYTHON=/path/to/matching/venv/bin/python \
  shrink_aromatic_rings.sh -v input.smi > products.smi
```

The wrapper uses `run_python.sh`, so Python must match the installed LillyMol
bindings. Input is SMILES followed by an optional identifier; `-` reads stdin.
Output contains unique SMILES, the original identifier, and `shrink_atom=N`, the
zero-based parent atom removed for that representative product. Products are
deduplicated within each parent. Unmatched parents are omitted. `-v` reports
counts of matches, rejected products, duplicates, and accepted products to stderr.

The query and transformation come from
`data/MedchemWizard/shrink_6a6a_aromatic_ring.rxn`. Use `-r other.rxn` to experiment
with another textproto reaction. Each embedding is applied to the original
parent into a fresh product. Invalid-valence products and products losing more
than one aromatic atom are rejected. The script does not attempt additional
Kekule or tautomer repair beyond the reaction's own behaviour.

For example, quinoline yields indole; contractions of quinoline that leave only
the benzene ring aromatic are rejected. All tested contractions of
CHEMBL1487316 (`S=C1N(C(=O)C2=CC=CN=C2N1)CCCOC`) are rejected.

The aromatic atom count is a global acceptance test, rather than proof that
every surviving atom of the original ring system remains aromatic. This is
appropriate for the local single-carbon deletion used here; a custom reaction
that creates aromaticity elsewhere could compensate for a local loss. Aromatic
products are exploratory structures, not claims of stability or synthetic
accessibility. Adjacent nitrogens are permitted; no additional element-adjacency
filter is currently applied.

Tests:

```shell
PYTHON=/path/to/matching/venv/bin/python \
  "$LILLYMOL_HOME/run_python.sh" \
  "$LILLYMOL_HOME/contrib/bin/test/shrink_aromatic_rings_test.py"
```
