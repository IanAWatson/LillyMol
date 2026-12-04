import os
from pathlib import Path
import sys
import unittest

sys.path.insert(0, os.path.dirname(__file__))
if "TEST_SRCDIR" in os.environ:
    root = Path(os.environ["TEST_SRCDIR"]) / os.environ.get("TEST_WORKSPACE", "_main")
    sys.path.insert(0, str(root / "nanobind"))
import lillymol
import lillymol_binary_storage as storage

class TestMoleculeProto(unittest.TestCase):
    def test_default_molecule_has_no_storage_methods(self):
        self.assertFalse(hasattr(lillymol.Molecule, "to_proto"))
        self.assertFalse(hasattr(lillymol.Molecule, "from_proto"))

    def test_binary_round_trip(self):
        for smiles in ("CC", "[13CH3][NH3+].[Cl-]", "N[C@@H](C)O", "c1ccccc1.CC"):
            with self.subTest(smiles=smiles):
                mol = lillymol.MolFromSmiles(smiles)
                mol.set_name("example with spaces")
                blob = storage.to_proto(mol)
                self.assertIsInstance(blob, bytes)
                restored = storage.from_proto(blob)
                self.assertEqual(restored.unique_smiles(), mol.unique_smiles())
                self.assertEqual(restored.name(), mol.name())
                self.assertEqual(restored.natoms(), mol.natoms())
                self.assertEqual(storage.to_proto(restored), blob)

    def test_empty_and_known_hydrogens(self):
        mol = lillymol.Molecule()
        restored = storage.from_proto(storage.to_proto(mol))
        self.assertEqual(restored.natoms(), 0)
        mol = lillymol.MolFromSmiles("[13CH3][NH3+]")
        restored = storage.from_proto(storage.to_proto(mol))
        for atom in range(mol.natoms()):
            self.assertEqual(restored.implicit_hydrogens_known(atom),
                             mol.implicit_hydrogens_known(atom))
            self.assertEqual(restored.implicit_hydrogens(atom), mol.implicit_hydrogens(atom))

    def test_optional_geometry_and_fragments(self):
        mol = lillymol.MolFromSmiles("CC.C")
        mol.setxyz(0, 1.25, 2.5, -3.0)
        blob = storage.to_proto(mol, include_coordinates=True, include_fragment_membership=True)
        restored = storage.from_proto(blob, validate_fragment_membership=True)
        self.assertEqual(restored.number_fragments(), 2)
        self.assertAlmostEqual(restored.x(0), 1.25)
        self.assertAlmostEqual(restored.z(0), -3.0)
        plain = storage.from_proto(storage.to_proto(mol))
        self.assertAlmostEqual(plain.x(0), 0.0)

    def test_fragment_validation_is_optional(self):
        mol = lillymol.MolFromSmiles("CC")
        blob = storage.to_proto(mol, include_fragment_membership=True)
        # Change the packed fragment labels from 0,0 to 0,1 without requiring
        # a Python protobuf runtime or generated molecule-storage module.
        ending = b"\x3a\x04\x0a\x02\x00\x00"
        self.assertTrue(blob.endswith(ending))
        inconsistent = blob[:-1] + b"\x01"
        trusted = storage.from_proto(inconsistent)
        self.assertEqual(trusted.number_fragments(), 2)
        with self.assertRaises(ValueError):
            storage.from_proto(inconsistent, validate_fragment_membership=True)

    def test_invalid_bytes_and_records(self):
        for blob in (b"", b"\xff", b"not a protobuf", b"\x08\x02", b"\x08\x01\x1a\x02\x08\x00"):
            with self.subTest(blob=blob), self.assertRaises(ValueError):
                storage.from_proto(blob)
        for value in (None, "text", 123):
            with self.subTest(value=value), self.assertRaises(TypeError):
                storage.from_proto(value)

    def test_unsupported_molecules(self):
        for smiles in ("F/C=C/F", "[CH3:1]", "*"):
            with self.subTest(smiles=smiles), self.assertRaises(ValueError):
                storage.to_proto(lillymol.MolFromSmiles(smiles))



if __name__ == "__main__":
    unittest.main()
