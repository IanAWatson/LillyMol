# RDKit-to-LillyMol migration examples

These are small executable references for porting Python applications. They use
LillyMol and the Python standard library; neither RDKit nor Chemprop is needed.

- `io_and_annotations.py`: `slurp`, streaming `MolReaderContext`, and Python-owned
  molecule/atom/bond metadata with explicit deep-copy semantics.
- `molecule_graph.py`: atomic number, formal charge, H count and aromatic atom
  features; bond order and ring flags; two directed edges per bond and an
  explicit reverse-edge mapping. Aromatic bonds take precedence over Kekule
  single/double order.

The graph schema is **not Chemprop-compatible**. It omits mass, hybridization,
conjugation and stereo features, as well as version-specific tensors, padding
and MolGraph constructors. It is a starting point for a tested adapter, not a
replacement for Chemprop's featurizer. The Python loops are readable reference
code, not a claim of production throughput.

With an installed compatible wheel, from the repository root:

```shell
python src/nanobind/examples/rdkit_migration/io_and_annotations.py \
  src/nanobind/examples/rdkit_migration/molecules.smi
python src/nanobind/examples/rdkit_migration/molecule_graph.py \
  src/nanobind/examples/rdkit_migration/molecules.smi
python src/nanobind/rdkit_migration_test.py
```

For staged checkout bindings, replace `python` with
`"$LILLYMOL_HOME/run_python.sh"`, setting `PYTHON=/path/to/matching/python` as
needed. A wheel installation does not require that wrapper.

With Bazel, from `src`:

```shell
bazel test -c opt //nanobind:rdkit_migration_test --test_output=errors
```

See [RDKitMigration.md](../../../../docs/python/RDKitMigration.md),
[ChempropPorting.md](../../../../docs/python/ChempropPorting.md), and
[AttachingPythonVariables.md](../../../../docs/python/AttachingPythonVariables.md).
