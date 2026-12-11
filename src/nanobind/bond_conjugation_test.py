"""Pair conjugation flags with bonds without exposing native bond indices."""
import unittest

from lillymol import Molecule, MolFromSmiles, BondType


class BondConjugation(unittest.TestCase):
    def flags_by_endpoints(self, mol):
        flags = mol.bond_conjugation()
        bonds = mol.bonds()
        self.assertEqual(len(flags), len(bonds))
        return {tuple(sorted((bond.a1(), bond.a2()))): bool(flag)
                for bond, flag in zip(bonds, flags)}

    def test_amide_alignment(self):
        mol = MolFromSmiles('CC(=O)N')
        self.assertEqual(self.flags_by_endpoints(mol),
                         {(0, 1): False, (1, 2): True, (1, 3): True})

    def test_aromaticity_is_perceived_on_demand(self):
        mol = MolFromSmiles('Cc1ccccc1')
        flags = mol.bond_conjugation()
        self.assertEqual(sum(flags), 6)
        for bond, flag in zip(mol.bonds(), flags):
            self.assertEqual(bool(flag), bond.is_aromatic())

    def test_directed_edges_reuse_one_flag(self):
        mol = MolFromSmiles('C=CC=C')
        edges, features, reverse = [], [], []
        for bond, flag in zip(mol.bonds(), mol.bond_conjugation()):
            index = len(edges)
            edges.extend([(bond.a1(), bond.a2()), (bond.a2(), bond.a1())])
            features.extend([flag, flag])
            reverse.extend([index + 1, index])
        self.assertEqual(features, [1] * 6)
        for i, r in enumerate(reverse):
            self.assertEqual(edges[i], edges[r][::-1])
            self.assertEqual(features[i], features[r])
            self.assertEqual(reverse[r], i)

    def test_bond_edit_requires_new_result(self):
        mol = MolFromSmiles('C=CC=C')
        flags = mol.bond_conjugation()
        mol.set_bond_type_between_atoms(0, 1, BondType.SINGLE_BOND)
        self.assertEqual(mol.bond_conjugation(), [0, 0, 0])
        self.assertEqual(flags, [1, 1, 1])

    def test_no_bonds(self):
        self.assertEqual(Molecule().bond_conjugation(), [])
        self.assertEqual(MolFromSmiles('[Na+]').bond_conjugation(), [])

    def test_nitro_representations(self):
        for smiles in ('CN(=O)=O', 'C[N+](=O)[O-]'):
            with self.subTest(smiles=smiles):
                mol = MolFromSmiles(smiles)
                before = mol.unique_smiles()
                self.assertEqual(mol.bond_conjugation(), [0, 1, 1])
                self.assertEqual(mol.unique_smiles(), before)


if __name__ == '__main__':
    unittest.main()
