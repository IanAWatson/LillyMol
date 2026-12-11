"""Supported I/O and Python-owned molecule/atom/bond metadata."""
import copy

from lillymol import Molecule, MolReaderContext, slurp


def load_all(path):
    """Preferred for throughput when the whole collection fits in memory."""
    molecules = slurp(str(path))
    if molecules is None:
        raise ValueError(f'cannot read {path}')
    return molecules


def stream_names(path):
    """Streaming alternative: native file parsing, one iteration per molecule."""
    with MolReaderContext(str(path)) as reader:
        for mol in reader:
            yield mol.name()


def annotations_example(mol):
    """Return a molecule and sidecar metadata with explicit copy semantics.

    These indices apply to this topology and atom ordering only. Rebuild or
    remap them after any operation that deletes, inserts or reorders atoms.
    """
    annotations = {'molecule': {'source': mol.name()}, 'atoms': {}, 'bonds': {}}
    if mol.natoms():
        annotations['atoms'][0] = {'role': 'example', 'scores': [0.5]}
    for bond in mol.bonds():
        key = tuple(sorted((bond.a1(), bond.a2())))
        annotations['bonds'][key] = {'reviewed': False}
    clone = Molecule(mol)
    clone_annotations = copy.deepcopy(annotations)
    return clone, annotations, clone_annotations


def main():
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input')
    args = parser.parse_args()
    molecules = load_all(args.input)
    assert [mol.name() for mol in molecules] == list(stream_names(args.input))
    for mol in molecules:
        _, annotations, independent = annotations_example(mol)
        if annotations['atoms']:
            independent['atoms'][0]['scores'].append(1.0)
            assert annotations['atoms'][0]['scores'] == [0.5]
    print(f'Read and annotated {len(molecules)} molecules')


if __name__ == '__main__':
    main()
