"""Stored tetrahedral tags relative to native atom adjacency order."""
import unittest
from lillymol import Molecule, MolFromSmiles


class AtomChiralTags(unittest.TestCase):
    def test_unspecified(self):
        self.assertEqual(Molecule().atom_chiral_tags(), [])
        self.assertEqual(MolFromSmiles('NC(C)O').atom_chiral_tags(), [0]*4)

    def test_opposite_enantiomers(self):
        for left, right in [('N[C@](F)(Cl)Br', 'N[C@@](F)(Cl)Br'),
                            ('N[C@H](C)O', 'N[C@@H](C)O'),
                            ('C[S@](=O)CC', 'C[S@@](=O)CC')]:
            a, b = MolFromSmiles(left), MolFromSmiles(right)
            x, y = a.atom_chiral_tags(), b.atom_chiral_tags()
            self.assertEqual({x[1], y[1]}, {1, 2})
            a.invert_chirality_on_atom(1)
            self.assertEqual(a.atom_chiral_tags(), y)
            a.remove_all_chiral_centres()
            self.assertEqual(a.atom_chiral_tags(), [0]*a.natoms())

    def test_reordered_neighbours(self):
        # Swapping two branches and inverting @ preserves the enantiomer,
        # but reverses the tag relative to the new connection order.
        a = MolFromSmiles('N[C@](F)(Cl)Br')
        b = MolFromSmiles('N[C@@](Cl)(F)Br')
        self.assertEqual(a.unique_smiles(), b.unique_smiles())
        self.assertEqual(a.atom_chiral_tags()[1], 3-b.atom_chiral_tags()[1])

    def test_reference_tags(self):
        # Reference RDKit tags with explicit hydrogens retained.
        for smiles, centre, tag in [('N[C@](F)(Cl)Br', 1, 2),
                                     ('N[C@@](F)(Cl)Br', 1, 1),
                                     ('N[C@H](C)O', 1, 2),
                                     ('[C@H](N)(C)O', 0, 1),
                                     ('[H][C@](N)(C)O', 1, 2),
                                     ('C[S@](=O)CC', 1, 2),
                                     ('C[P@](N)O', 1, 2),
                                     ('C[C@H]1CCCCO1', 1, 1)]:
            with self.subTest(smiles=smiles):
                mol = MolFromSmiles(smiles)
                expected = [0]*mol.natoms()
                expected[centre] = tag
                self.assertEqual(mol.atom_chiral_tags(), expected)


if __name__ == '__main__':
    unittest.main()
