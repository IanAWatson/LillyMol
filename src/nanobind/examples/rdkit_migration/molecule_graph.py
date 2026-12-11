"""Small LillyMol graph example; deliberately not a Chemprop-compatible featurizer.

Uses only Python's standard library and the installed LillyMol bindings.
Feature definitions and directed-edge ordering are explicit so an application
can test its adapter rather than assume equivalence with RDKit features.
"""
from dataclasses import dataclass, field


@dataclass
class MolecularGraph:
    # Per atom: atomic number, formal charge, total H count, aromatic flag.
    atom_features: list
    # Per directed edge: bond order (4 means aromatic), in-ring flag, conjugation flag.
    bond_features: list
    edges: list
    reverse_edge: list
    # Python-owned metadata, indexed by the source molecule's atom numbers or
    # sorted endpoint pairs. These are not attributes on LillyMol C++ objects.
    atom_annotations: dict = field(default_factory=dict)
    bond_annotations: dict = field(default_factory=dict)


def bond_order(bond):
    """Aromaticity takes precedence over the underlying Kekule bond order."""
    if bond.is_aromatic():
        return 4
    if bond.is_single_bond():
        return 1
    if bond.is_double_bond():
        return 2
    if bond.is_triple_bond():
        return 3
    raise ValueError('unsupported bond type')


def molecule_graph(mol):
    """Build a teaching graph without changing topology or atom numbering.

    Perception populates internal caches. This straightforward Python reference
    still makes calls per atom and bond; profile before using it at scale.
    Empty molecules yield empty lists; disconnected components share one graph.
    """
    mol.compute_aromaticity_if_needed()
    # One bulk call avoids a separate atomic-number call for each atom.
    numbers = mol.atomic_numbers()
    atoms = [(z, mol.formal_charge(i), mol.hcount(i), int(mol.is_aromatic(i)))
             for i, z in enumerate(numbers)]
    edges, reverse, features = [], [], []
    for bond, conjugated in zip(mol.bonds(), mol.bond_conjugation()):
        a, b = bond.a1(), bond.a2()
        offset = len(edges)
        edges.extend(((a, b), (b, a)))
        reverse.extend((offset + 1, offset))
        feature = (bond_order(bond), int(bond.nrings() > 0), conjugated)
        features.extend((feature, feature))
    return MolecularGraph(atoms, features, edges, reverse)


def main():
    import argparse
    from lillymol import slurp

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', help='molecule file, inferred from filename')
    parser.add_argument('--max-molecules', type=int, default=None)
    args = parser.parse_args()
    mols = slurp(args.input, max_molecules=args.max_molecules)
    if mols is None:
        parser.error(f'cannot read molecules from {args.input}')
    for mol in mols:
        graph = molecule_graph(mol)
        print(mol.name(), len(graph.atom_features), len(graph.edges))


if __name__ == '__main__':
    main()
