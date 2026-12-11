"""Opaque integer storage in existing molecule/atom user-data slots."""
import copy
import struct
import unittest

from lillymol import Atom, Molecule, MolFromSmiles
from lillymol import set_copy_user_specified_void_ptr_in_molecule_copy_constructor as copy_keys


class UserDataKeys(unittest.TestCase):
    def setUp(self):
        copy_keys(0)
        self.addCleanup(copy_keys, 0)
        self.mol = MolFromSmiles('CCO')
        self.assertIsNotNone(self.mol)
        self.maximum = (1 << (8 * struct.calcsize('P'))) - 1

    def test_initial_values_and_standalone_atom(self):
        self.assertEqual(self.mol.user_data_key(), 0)
        self.assertEqual([self.mol.atom_user_data_key(i) for i in range(3)], [0, 0, 0])
        atom = Atom(6)
        self.assertEqual(atom.user_data_key(), 0)
        atom.set_user_data_key(42)
        self.assertEqual(atom.user_data_key(), 42)

    def test_full_unsigned_pointer_width(self):
        # Includes values beyond exact float precision and above signed max.
        values = [0, 1, 42, self.maximum // 2 + 1, self.maximum]
        if struct.calcsize('P') >= 8:
            values.append((1 << 53) + 7)
        for value in values:
            with self.subTest(value=value):
                self.mol.set_user_data_key(value)
                self.mol.set_atom_user_data_key(1, value)
                self.assertEqual(self.mol.user_data_key(), value)
                self.assertEqual(self.mol.atom_user_data_key(1), value)
                self.assertEqual(self.mol[1].user_data_key(), value)
                self.mol[2].set_user_data_key(value)
                self.assertEqual(self.mol.atom_user_data_key(2), value)

    def test_storage_outlives_temporary_atom_wrapper(self):
        self.mol[0].set_user_data_key(123)
        self.assertEqual(self.mol.atom_user_data_key(0), 123)
        self.assertEqual(self.mol[0].user_data_key(), 123)

    def test_atom_access_paths_share_storage(self):
        for atom in (self.mol[0], self.mol.atom(0), self.mol.GetAtomWithIdx(0),
                     next(iter(self.mol))):
            atom.set_user_data_key(321)
            self.assertEqual(self.mol.atom_user_data_key(0), 321)
            self.mol.clear_atom_user_data_keys()

    def test_indexed_atom_keeps_its_molecule_alive(self):
        def make_atom():
            mol = MolFromSmiles('CO')
            atom = mol[1]
            atom.set_user_data_key(456)
            return atom

        atom = make_atom()
        self.assertEqual(atom.atomic_number(), 8)
        self.assertEqual(atom.user_data_key(), 456)

    def test_clear_and_zero(self):
        self.mol.set_user_data_key(99)
        for i in range(3):
            self.mol.set_atom_user_data_key(i, i + 1)
        self.mol.clear_atom_user_data_keys()
        self.assertEqual([atom.user_data_key() for atom in self.mol], [0, 0, 0])
        self.assertEqual(self.mol.user_data_key(), 99)
        self.mol.set_user_data_key(0)
        self.assertEqual(self.mol.user_data_key(), 0)

    def test_invalid_integer_values(self):
        for setter in (self.mol.set_user_data_key,
                       lambda value: self.mol.set_atom_user_data_key(0, value),
                       self.mol[1].set_user_data_key):
            for value in (-1, self.maximum + 1, 1.5, '12', None, {}):
                with self.subTest(value=value):
                    with self.assertRaises((TypeError, OverflowError)):
                        setter(value)
        self.assertEqual(self.mol.user_data_key(), 0)
        self.assertEqual(self.mol.atom_user_data_key(0), 0)

    def test_invalid_atom_numbers(self):
        for atom in (-1, self.mol.natoms()):
            with self.assertRaises(IndexError):
                self.mol[atom]
            with self.assertRaises(IndexError):
                self.mol.atom_user_data_key(atom)
            with self.assertRaises(IndexError):
                self.mol.set_atom_user_data_key(atom, 1)
        with self.assertRaises(IndexError):
            Molecule().atom_user_data_key(0)

    def test_atom_keys_survive_copy_independently(self):
        for i in range(3):
            self.mol.set_atom_user_data_key(i, i + 100)
        for clone in (Molecule(self.mol), self.mol.copy(), copy.copy(self.mol), copy.deepcopy(self.mol)):
            self.assertEqual([clone.atom_user_data_key(i) for i in range(3)], [100, 101, 102])
            clone.set_atom_user_data_key(0, 999)
            self.assertEqual(self.mol.atom_user_data_key(0), 100)

    def test_molecule_key_copy_is_opt_in(self):
        self.mol.set_user_data_key(567)
        self.assertEqual(Molecule(self.mol).user_data_key(), 0)
        copy_keys(1)
        for clone in (Molecule(self.mol), self.mol.copy(), copy.copy(self.mol), copy.deepcopy(self.mol)):
            self.assertEqual(clone.user_data_key(), 567)
            clone.set_user_data_key(678)
            self.assertEqual(self.mol.user_data_key(), 567)
        copy_keys(0)
        self.assertEqual(Molecule(self.mol).user_data_key(), 0)

    def test_atom_keys_follow_surviving_atoms(self):
        for i in range(3):
            self.mol.set_atom_user_data_key(i, 10 + i)
        self.mol.remove_atom(0)
        self.assertEqual([self.mol.atom_user_data_key(i) for i in range(2)], [11, 12])

    def test_user_data_does_not_change_chemical_identity(self):
        before = self.mol.unique_smiles()
        self.mol.set_user_data_key(self.maximum)
        self.mol.set_atom_user_data_key(0, self.maximum)
        self.assertTrue(self.mol.valence_ok())
        self.assertEqual(self.mol.unique_smiles(), before)
        reparsed = MolFromSmiles(before)
        self.assertEqual(reparsed.user_data_key(), 0)
        self.assertEqual(reparsed.atom_user_data_key(0), 0)


if __name__ == '__main__':
    unittest.main()
