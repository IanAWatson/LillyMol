# Converted legacy reaction coverage

This case retains golden inputs and outputs for 216 of the 219 registered
MedchemWizard reactions migrated from MSI to textproto. It does not claim
coverage of all the reactions in `REACTIONS`.

`coverage.tsv` lists every migrated reaction, its example/product counts, and
whether it has a positive fixture. The three rows marked `no_chembl_match` were
searched against `/d1/ian/CHEMBL/chemblgO.sorted.smi` but found no examples. Those
queries need investigation or independently constructed positive examples;
they are not counted as exercised.

The fixture contains 648 input records, 1,369 valid product records, and two
invalid product records. The invalid outputs existed with the legacy reactions
and are retained to detect changes, not endorsed as usable products.

## Running

From `src`, using optimised executables:

```shell
test/run_all_test.sh -bindir "$PWD/bazel-bin/Molecule_Tools" \
  -rx '^reaction_coverage$' medchemwizard
```

The harness calls `trxn` from the same binary directory. ChEMBL, protobuf Python
packages, and LillyMol Python bindings are not needed at test time.

## How examples were selected

Each scaffold was extracted from its converted reaction and searched against
standardised ChEMBL, stopping after three matching molecules:

```shell
tsubstructure -q "RXN:/path/to/reaction.rxn" -M stopm=3 \
  -m matches /path/to/chemblgO.sorted.smi
```

A matching query is insufficient: both original and converted reactions were
then run on the same examples, and valid and invalid product streams compared
with `same_structures -s`. The frozen expected outputs came from the **legacy**
reactions. No expected structures were silently replaced by converted output.

The shared invocation is:

```shell
trxn -r reaction.rxn -m each -z i -J numok -M do=0 \
  -V products_invalid -o usmi -S products matches.smi
```

`-J numok` avoids imposing trxn's implicit unique-embedding setting on the
scaffold. This preserves the ordered matches used by MedchemWizard unless the
reaction itself requires unique embeddings. Because `-J numok` also affects
sidechain matching, `-M do=0` explicitly chooses the first match of each fixed
reagent. Otherwise symmetric reagents can cause a multiple-match error. The
fixtures exercise those explicit choices; they do not assert identical
implicit matching defaults between the old and new file formats.

Migration validation also required the complete default MedchemWizard regression
output to remain byte-for-byte unchanged, including duplicate products and
transformation labels. Its expected output was not regenerated.
