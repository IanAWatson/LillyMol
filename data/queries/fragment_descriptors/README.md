# Fragment descriptor queries

Generate a table of unique substructure-match counts with:

```shell
fragment_descriptors.sh molecules.smi > fragments.w
```

The wrapper is `${LILLYMOL_HOME}/contrib/bin/fragment_descriptors.sh`. It runs
`tsubstructure -g all -u -M nokekule -a` with `queries.smt`. Other command-line
options and input filenames are passed through; `-` reads SMILES from stdin.
It uses `${LILLYMOL_HOME}/bin/$(uname)/tsubstructure` and infers `LILLYMOL_HOME`
from its location if the environment variable is absent.

* `queries.smt`: the 85 default LillyMol queries, with descriptor names.
* `descriptors.tsv`: names, descriptions, and active SMARTS.
* `rdkit_name_map.tsv`: the renamed junction-bond feature's RDKit source name.
* `queries_rdkit_original.smt`: original RDKit 2026.09.3 SMARTS, for reference.
* `queries_before_ring_bonds.smt`: snapshot used by the earlier comparison.
* `LICENSE.txt`: RDKit license and attribution for the derived queries.

Nitroso and azide patterns target LillyMol-standardized forms. Ring-connectivity
constraints use ring-bond counts where appropriate. `fr_junctionbond` counts
any bond joining atoms with three ring bonds, and is not a bicyclic-system count.

See the [descriptor documentation](../../../docs/Molecule_Tools/rdkit_fragment_descriptors.md)
for definitions, coverage, comparison results, timings, and reproduction scripts.
