"""Run via LillyMol's run_python.sh with matching Python ABI."""
from collections import Counter
import importlib.util
from pathlib import Path
import unittest

from lillymol import Molecule
from lillymol_reaction import Reaction

HOME = Path(__file__).resolve().parents[3]
spec = importlib.util.spec_from_file_location('shrink', HOME / 'contrib/bin/shrink_aromatic_rings.py')
shrink = importlib.util.module_from_spec(spec)
spec.loader.exec_module(shrink)


class ShrinkTest(unittest.TestCase):
    def setUp(self):
        self.reaction = Reaction()
        self.assertTrue(self.reaction.read_proto(str(HOME / 'data/MedchemWizard/shrink_6a6a_aromatic_ring.rxn')))

    def run_parent(self, smiles):
        mol = Molecule()
        self.assertTrue(mol.build_from_smiles(smiles))
        before = mol.unique_smiles()
        counts = Counter()
        products = list(shrink.products(mol, self.reaction, counts))
        self.assertEqual(mol.unique_smiles(), before)
        return mol, products, counts

    def test_quinoline(self):
        parent, products, counts = self.run_parent('c1ccc2ncccc2c1')
        self.assertEqual(len(products), 1)
        reference = Molecule()
        self.assertTrue(reference.build_from_smiles('c1ccc2[nH]ccc2c1'))
        self.assertEqual(products[0][0].unique_smiles(), reference.unique_smiles())
        self.assertEqual(products[0][0].natoms(), parent.natoms() - 1)
        self.assertEqual(products[0][0].aromatic_atom_count(), 9)
        self.assertGreater(counts['aromaticity_rejected'], 0)
        self.assertGreater(counts['duplicates'], 0)

    def test_reported_failure(self):
        _, products, counts = self.run_parent('S=C1N(C(=O)C2=CC=CN=C2N1)CCCOC')
        self.assertFalse(products)
        self.assertGreater(counts['aromaticity_rejected'], 0)
        self.assertEqual(counts['aromaticity_rejected'], counts['embeddings'])

    def test_all_carbon_excluded(self):
        _, products, counts = self.run_parent('c1ccc2ccccc2c1')
        self.assertFalse(products)
        self.assertEqual(counts['unmatched'], 1)

    def test_adjacent_nitrogens_allowed(self):
        _, products, _ = self.run_parent('c1ccc2ncncc2c1')
        self.assertEqual(len(products), 2)
        for product, _ in products:
            self.assertTrue(product.valence_ok())
            self.assertEqual(product.aromatic_atom_count(), 9)


if __name__ == '__main__':
    unittest.main()
