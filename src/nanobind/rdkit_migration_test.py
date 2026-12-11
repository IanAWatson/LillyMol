"""Behavioral checks for the portable Python migration examples."""
import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest

from lillymol import MolFromSmiles, Molecule, slurp

EXAMPLES = Path(__file__).resolve().parent / 'examples/rdkit_migration'


def load_module(name):
    spec = importlib.util.spec_from_file_location(name, EXAMPLES / (name + '.py'))
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


graphs = load_module('molecule_graph')
annotations = load_module('io_and_annotations')


class MigrationExamples(unittest.TestCase):
    def graph(self, smiles):
        mol = MolFromSmiles(smiles)
        self.assertIsNotNone(mol)
        before = Molecule(mol).unique_smiles()
        graph = graphs.molecule_graph(mol)
        self.assertEqual(mol.unique_smiles(), before)
        self.assertEqual(len(graph.atom_features), mol.natoms())
        self.assertEqual(len(graph.edges), 2 * len(list(mol.bonds())))
        for i, reverse in enumerate(graph.reverse_edge):
            self.assertEqual(graph.reverse_edge[reverse], i)
            self.assertEqual(graph.edges[reverse], graph.edges[i][::-1])
            self.assertEqual(graph.bond_features[reverse], graph.bond_features[i])
        return graph

    def test_aromatic_bonds_and_hydrogens(self):
        graph = self.graph('c1ccccc1')
        self.assertEqual(graph.atom_features, [(6, 0, 1, 1)] * 6)
        self.assertEqual(graph.bond_features, [(4, 1, 1)] * 12)

    def test_single_double_triple_bonds(self):
        for smiles, order in [('CC', 1), ('C=C', 2), ('C#C', 3)]:
            with self.subTest(smiles=smiles):
                self.assertEqual(self.graph(smiles).bond_features, [(order, 0, 0)] * 2)

    def test_formal_charges_and_disconnected_graph(self):
        graph = self.graph('C[NH3+].[Cl-]')
        self.assertEqual(graph.atom_features, [(6, 0, 3, 0), (7, 1, 3, 0), (17, -1, 0, 0)])
        self.assertEqual(len(graph.edges), 2)
        self.assertTrue(all(2 not in edge for edge in graph.edges))

    def test_empty_and_single_atom(self):
        graph = graphs.molecule_graph(Molecule())
        self.assertEqual(graph.atom_features, [])
        self.assertEqual(graph.edges, [])
        self.assertEqual(graph.reverse_edge, [])
        self.assertEqual(self.graph('[Na+]').edges, [])

    def test_stereochemistry_is_not_destroyed(self):
        self.graph('C[C@H](F)Cl')
        self.graph('C/C=C/C')
        # The teaching graph deliberately omits stereo features. Do not mistake
        # equal feature arrays here for RDKit/Chemprop stereo compatibility.
        self.assertEqual(self.graph('C[C@H](F)Cl').atom_features,
                         self.graph('C[C@@H](F)Cl').atom_features)

    def test_slurp_streaming_names_and_limits(self):
        path = EXAMPLES / 'molecules.smi'
        molecules = annotations.load_all(path)
        self.assertEqual(len(molecules), 6)
        self.assertEqual([mol.name() for mol in molecules], list(annotations.stream_names(path)))
        self.assertEqual(len(slurp(str(path), max_molecules=2)), 2)
        self.assertEqual(len(slurp(str(path), max_molecules=0)), 0)

    def test_failed_read_is_not_empty_dataset(self):
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaises(ValueError):
                annotations.load_all(Path(directory) / 'missing.smi')

    def test_metadata_has_explicit_copy_semantics(self):
        mol = MolFromSmiles('CCO')
        clone, original, independent = annotations.annotations_example(mol)
        independent['atoms'][0]['scores'].append(1.0)
        self.assertEqual(original['atoms'][0]['scores'], [0.5])
        self.assertEqual(set(original['bonds']), {(0, 1), (1, 2)})
        self.assertEqual(clone.unique_smiles(), mol.unique_smiles())


if __name__ == '__main__':
    unittest.main()
