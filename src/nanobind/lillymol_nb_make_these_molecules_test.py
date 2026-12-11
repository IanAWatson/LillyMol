"""Named-reagent assembly, failure handling, configuration and product ownership."""
import gc
import os
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(__file__))
import lillymol


AMIDE = '''name: "amide"
scaffold { smarts: "[NH2+0]-C" }
sidechain {
  id: 1 smarts: "[CX3](=O)[OH]" remove_atom: 2
  join { a1: 0 a2: 0 btype: SS_SINGLE_BOND }
}
'''


class MakeTheseMoleculesTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="make these molecules ")
        self.addCleanup(self.tmp.cleanup)
        self.directory = Path(self.tmp.name)
        self.reaction = self.write("amide.textproto", AMIDE)
        self.amines = self.write("amines.smi", "CCN ethylamine\nCCCN propylamine\n")
        self.acids = self.write("acids.smi", "CC(=O)O acetic\nCCC(=O)O propionic\n")

    def write(self, filename, text):
        path = self.directory / filename
        path.write_text(text)
        return path

    def maker(self, **options):
        return lillymol.MakeTheseMolecules(reactions=[self.reaction], **options)

    def loaded(self, **options):
        maker = self.maker(**options)
        self.assertEqual(maker.read_reagents([self.amines, self.acids]), [2, 2])
        return maker

    def assert_structure(self, mol, smiles):
        self.assertIsInstance(mol, lillymol.Molecule)
        self.assertEqual(mol.unique_smiles(), lillymol.MolFromSmiles(smiles).unique_smiles())

    def test_basic_generation(self):
        maker = self.maker()
        self.assertIs(maker.ready, False)
        self.assertEqual(maker.number_reactions, 1)
        self.assertEqual(maker.number_reagent_sets, 2)
        self.assertIn("ready=False", repr(maker))
        self.assertEqual(maker.read_reagents([self.amines, self.acids]), [2, 2])
        self.assertIs(maker.ready, True)
        self.assertEqual(maker.number_reagents(0), 2)
        self.assertEqual(maker.number_reagents(1), 2)
        product = maker.make(["ethylamine", "acetic"])
        self.assert_structure(product, "CCNC(=O)C")
        self.assertEqual(product.name(), "ethylamine + acetic")
        other = maker.make(("propylamine", "propionic"), name_stem="batch")
        self.assert_structure(other, "CCCNC(=O)CC")
        self.assertEqual(other.name(), "batch + propylamine + propionic")
        self.assertIn("ready=True", repr(maker))

    def test_repeated_requests_and_product_lifetime(self):
        maker = self.loaded()
        first = maker.make(["ethylamine", "acetic"])
        second = maker.make(["ethylamine", "acetic"])
        self.assertIsNot(first, second)
        first.set_name("changed")
        self.assertEqual(second.name(), "ethylamine + acetic")
        del maker
        gc.collect()
        self.assert_structure(first, "CCNC(=O)C")
        self.assert_structure(second, "CCNC(=O)C")
        self.assertTrue(second.valence_ok())

    def test_request_errors_and_recovery(self):
        maker = self.maker()
        with self.assertRaises(RuntimeError):
            maker.make(["ethylamine", "acetic"])
        with self.assertRaises(RuntimeError):
            maker.number_reagents(0)
        maker.read_reagents([self.amines, self.acids])
        for ids in (["missing", "acetic"], ["ethylamine", "missing"]):
            with self.assertRaises(KeyError):
                maker.make(ids)
        for ids in ([], ["ethylamine"], ["ethylamine", "acetic", "extra"]):
            with self.assertRaises(ValueError):
                maker.make(ids)
        for ids in (None, "ethylamine", b"ethylamine", [None, "acetic"], [1, "acetic"]):
            with self.assertRaises(TypeError):
                maker.make(ids)
        for index in (-1, 2):
            with self.assertRaises(IndexError):
                maker.number_reagents(index)
        self.assert_structure(maker.make(["ethylamine", "acetic"]), "CCNC(=O)C")

    def test_reagent_setup_is_fixed_and_failure_can_be_retried(self):
        maker = self.maker()
        with self.assertRaises(ValueError):
            maker.read_reagents([self.amines])
        with self.assertRaises(FileNotFoundError):
            maker.read_reagents([self.amines, self.directory / "missing.smi"])
        self.acids.write_text("CC(=O)O same first\nCCC(=O)O same second\n")
        with self.assertRaisesRegex(ValueError, "duplicate identifier"):
            maker.read_reagents([self.amines, self.acids])
        self.assertIs(maker.ready, False)
        self.acids.write_text("CC(=O)O acetic\n")
        self.assertEqual(maker.read_reagents([self.amines, self.acids]), [2, 1])
        with self.assertRaises(ValueError):
            maker.read_reagents([self.amines, self.acids])
        with self.assertRaises(AttributeError):
            maker.ready = False
        self.assert_structure(maker.make(["ethylamine", "acetic"]), "CCNC(=O)C")

    def test_constructor_errors(self):
        for paths in ([], "", [""], ["bad\0path"]):
            with self.assertRaises(ValueError):
                lillymol.MakeTheseMolecules(paths)
        for paths in (None, [None], [123]):
            with self.assertRaises(TypeError):
                lillymol.MakeTheseMolecules(paths)
        with self.assertRaises(FileNotFoundError):
            lillymol.MakeTheseMolecules(self.directory / "missing.textproto")
        bad = self.write("bad.textproto", "not a reaction\n")
        with self.assertRaises(ValueError):
            lillymol.MakeTheseMolecules(bad)

    def test_explicit_file_type(self):
        maker = self.maker()
        amines = self.write("amines.data", self.amines.read_text())
        acids = self.write("acids.data", self.acids.read_text())
        with self.assertRaises(ValueError):
            maker.read_reagents([amines, acids])
        self.assertEqual(maker.read_reagents([amines, acids], file_type=lillymol.FileType.SMI), [2, 2])
        self.assert_structure(maker.make(["ethylamine", "acetic"]), "CCNC(=O)C")

    def test_iterables_and_single_path(self):
        maker = lillymol.MakeTheseMolecules(str(self.reaction))
        maker.read_reagents(path for path in (self.amines, self.acids))
        product = maker.make(identifier for identifier in ("ethylamine", "acetic"))
        self.assert_structure(product, "CCNC(=O)C")

    def test_nonmatching_reagents(self):
        self.acids.write_text(self.acids.read_text() + "CC invalid\n")
        strict = self.maker()
        with self.assertRaises(ValueError):
            strict.read_reagents([self.amines, self.acids])
        maker = self.maker(allow_nonmatching_reagents=True)
        self.assertEqual(maker.read_reagents([self.amines, self.acids]), [2, 3])
        self.assertIsNone(maker.make(["ethylamine", "invalid"]))
        with self.assertRaises(KeyError):
            maker.make(["ethylamine", "unknown"])
        self.assert_structure(maker.make(["ethylamine", "acetic"]), "CCNC(=O)C")
        self.acids.write_text("CC invalid\n")
        maker = self.maker(allow_nonmatching_reagents=True)
        self.assertEqual(maker.read_reagents([self.amines, self.acids]), [2, 1])
        self.assertIsNone(maker.make(["ethylamine", "invalid"]))

    def test_standardization_and_largest_fragment(self):
        self.amines.write_text("CC[NH3+].CN ethylamine\n")
        self.acids.write_text("CC(=O)[O-] acetic\n")
        for options in ({}, {"standardize": True}):
            with self.assertRaises(ValueError):
                self.maker(**options).read_reagents([self.amines, self.acids])
        maker = self.maker(standardize=True, largest_fragment=True)
        self.assertEqual(maker.read_reagents([self.amines, self.acids]), [1, 1])
        self.assert_structure(maker.make(["ethylamine", "acetic"]), "CCNC(=O)C")

    def test_product_isotopes_and_fragment_reduction(self):
        self.amines.write_text("[7CH3]CN.[Na+] ethylamine\n")
        maker = self.maker()
        self.assertEqual(maker.read_reagents([self.amines, self.acids]), [1, 2])
        product = maker.make(["ethylamine", "acetic"])
        self.assertIn(".", product.smiles())
        self.assertTrue(any(product.isotope(i) for i in range(product.natoms())))
        maker = self.maker(largest_product_fragment=True, remove_product_isotopes=True)
        self.assertEqual(maker.read_reagents([self.amines, self.acids]), [1, 2])
        self.assert_structure(maker.make(["ethylamine", "acetic"]), "CCNC(=O)C")

    def test_multiple_embeddings(self):
        self.amines.write_text("NCCN diamine\n")
        with self.assertRaises(ValueError):
            self.maker().read_reagents([self.amines, self.acids])
        maker = self.maker(take_first_match=True)
        maker.read_reagents([self.amines, self.acids])
        self.assert_structure(maker.make(["diamine", "acetic"]), "NCCNC(=O)C")

    def test_independent_separators(self):
        first = self.loaded(separator="_")
        second = self.loaded(separator="/")
        self.assertEqual(first.make(["ethylamine", "acetic"], name_stem="batch").name(),
                         "batch_ethylamine_acetic")
        self.assertEqual(second.make(["ethylamine", "acetic"]).name(), "ethylamine/acetic")
        self.assertEqual(first.make(["ethylamine", "acetic"]).name(), "ethylamine_acetic")

    def test_embedded_and_external_sources(self):
        reaction = self.write("mixed.textproto", '''
scaffold { smarts: "N" }
sidechain { id: 1 smarts: "C" reagent: "C methyl"
  join { a1: 0 a2: 0 btype: SS_SINGLE_BOND } }
sidechain { id: 2 smarts: "O"
  join { a1: 0 a2: 0 btype: SS_SINGLE_BOND } }
''')
        oxygen = self.write("oxygen.smi", "O hydroxyl\n")
        maker = lillymol.MakeTheseMolecules(reaction)
        self.assertEqual(maker.number_reagent_sets, 2)
        maker.read_reagents([self.amines, oxygen])
        product = maker.make(["ethylamine", "hydroxyl"], name_stem="batch")
        self.assert_structure(product, "CCN(C)O")
        self.assertEqual(product.name(), "batch + ethylamine + methyl + hydroxyl")

    def test_sequence_and_failed_intermediate(self):
        sulfur = self.write("sulfur.textproto", '''name: "sulfur"
scaffold { smarts: "S" isotope { atom: 0 isotope: 8 } }
''')
        self.amines.write_text("CCN ethylamine\nNCCS sulfur_amine\n")
        maker = lillymol.MakeTheseMolecules([self.reaction, sulfur])
        self.assertEqual(maker.number_reactions, 2)
        maker.read_reagents([self.amines, self.acids])
        self.assertIsNone(maker.make(["ethylamine", "acetic"]))
        product = maker.make(["sulfur_amine", "acetic"])
        self.assertIsNotNone(product)
        self.assertTrue(any(product.isotope(i) == 8 for i in range(product.natoms())))
        self.assertEqual(product.name(), "sulfur_amine + acetic + sulfur")

    def test_legacy_reaction(self):
        legacy = self.write("amide.rxn", '''(0 Reaction
 (A C Comment "amide")
 (0 Scaffold
  (A C smarts "[NH2+0]-C")
 )
 (1 Sidechain
  (A C smarts "C(=O)[OH]")
  (A I remove_atom 2)
  (A I join (0 0))
 )
)
''')
        maker = lillymol.MakeTheseMolecules(legacy, legacy=True)
        maker.read_reagents([self.amines, self.acids])
        self.assert_structure(maker.make(["ethylamine", "acetic"]), "CCNC(=O)C")


if __name__ == "__main__":
    unittest.main()
