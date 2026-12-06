"""MinorChanges defaults, caching, configuration and ownership regressions."""
import gc
import os
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(__file__))
import lillymol


class MinorChangesTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.directory = Path(self.tmp.name)

    def config(self, text, name="config.textproto"):
        path = self.directory / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
        return str(path)

    def identities(self, products):
        return {mol.unique_smiles() for mol in products}

    def test_small_explicit_default(self):
        mol = lillymol.MolFromSmiles("CCC parent")
        products = lillymol.MinorChanges().generate(mol)
        expected = self.identities([lillymol.MolFromSmiles(s)
                                    for s in ("NCC", "CNC", "OCC", "COC", "CCCC", "CC")])
        self.assertEqual(self.identities(products), expected)
        self.assertEqual(len(products), len(expected))
        self.assertTrue(all(isinstance(p, lillymol.Molecule) for p in products))
        self.assertTrue(all(p.name() == "parent" for p in products))
        self.assertNotIn(mol.unique_smiles(), expected)

    def test_nonpersistent_calls_are_independent(self):
        mol = lillymol.MolFromSmiles("CCC")
        generator = lillymol.MinorChanges()
        self.assertIs(generator.remember_products, False)
        self.assertEqual(generator.molecule_cache_size(), 0)
        first = generator.generate(mol)
        self.assertEqual(generator.molecule_cache_size(), len(first) + 1)
        second = generator.generate(mol)
        self.assertEqual(self.identities(first), self.identities(second))
        self.assertEqual(len(second), len(first))

    def test_persistent_cache_and_clearing(self):
        mol = lillymol.MolFromSmiles("CCC")
        generator = lillymol.MinorChanges(remember_products=True)
        first = generator.generate(mol)
        self.assertIs(generator.remember_products, True)
        self.assertEqual(generator.molecule_cache_size(), len(first) + 1)
        self.assertEqual(generator.generate(mol), [])
        self.assertIsNone(generator.clear_molecule_cache())
        self.assertEqual(generator.molecule_cache_size(), 0)
        self.assertEqual(self.identities(generator.generate(mol)), self.identities(first))

    def test_nonpersistent_mode_can_generate_a_previous_parent(self):
        config = self.config("single_to_double_bond: true double_to_single_bond: true")
        generator = lillymol.MinorChanges(config_file=config)
        generator.generate(lillymol.MolFromSmiles("CCC"))
        products = generator.generate(lillymol.MolFromSmiles("C=CC"))
        self.assertEqual(self.identities(products), self.identities([lillymol.MolFromSmiles("CCC")]))

    def test_clearing_keeps_the_prepared_fragment_configuration(self):
        config = self.config('add_fragments: true fragment: "F"')
        generator = lillymol.MinorChanges(config_file=config, remember_products=True)
        mol = lillymol.MolFromSmiles("CC")
        first = generator.generate(mol)
        self.assertTrue(first)
        self.assertEqual(generator.generate(mol), [])
        Path(config).unlink()
        generator.clear_molecule_cache()
        self.assertEqual(self.identities(generator.generate(mol)), self.identities(first))

    def test_cache_mode_is_fixed_at_construction(self):
        generator = lillymol.MinorChanges()
        with self.assertRaises(AttributeError):
            generator.remember_products = True
        with self.assertRaises(TypeError):
            generator.generate(lillymol.MolFromSmiles("CCC"), remember_products=True)

    def test_previous_parent_is_cached_in_persistent_mode(self):
        config = self.config("single_to_double_bond: true double_to_single_bond: true")
        generator = lillymol.MinorChanges(config_file=config, remember_products=True)
        generator.generate(lillymol.MolFromSmiles("CCC"))
        self.assertEqual(generator.generate(lillymol.MolFromSmiles("C=CC")), [])

    def test_explicit_configuration_and_soft_override(self):
        config = self.config("single_to_double_bond: true")
        products = lillymol.MinorChanges(config_file=config, max_variants=1).generate(
            lillymol.MolFromSmiles("CCCCCCCC parent"))
        self.assertEqual(len(products), 4)  # a completed transformation can exceed the limit
        self.assertTrue(all(m.natoms() == 8 for m in products))
        unlimited = lillymol.MinorChanges(config_file=config, max_variants=0).generate(
            lillymol.MolFromSmiles("CCCCCCCC"))
        self.assertEqual(self.identities(products), self.identities(unlimited))

    def test_empty_or_ineffective_supplied_configuration_is_rejected(self):
        for text in ("", "# comments only\n", "max_variants: 5",
                     "single_to_double_bond: false", "echo_bad_valence: true",
                     "fuse_biphenyls: true", "add_fragments: true"):
            with self.subTest(text=text):
                with self.assertRaises(ValueError):
                    lillymol.MinorChanges(config_file=self.config(text))

    def test_configuration_errors(self):
        with self.assertRaises(ValueError):
            lillymol.MinorChanges(config_file="")
        with self.assertRaises(FileNotFoundError):
            lillymol.MinorChanges(config_file=str(self.directory / "missing.textproto"))
        for text in ("not a valid config", 'single_to_double_bond: true only_process_query: "SMARTS:["',
                     'reaction: "missing.rxn"', 'single_to_double_bond: true only_process_query: "help"'):
            with self.subTest(text=text):
                with self.assertRaises(ValueError):
                    lillymol.MinorChanges(config_file=self.config(text))
        for count in (-1, 1 << 32):
            with self.assertRaises(ValueError):
                lillymol.MinorChanges(max_variants=count)

    def test_no_matching_products_is_an_empty_list(self):
        config = self.config('single_to_double_bond: true only_process_query: "SMARTS:N"')
        self.assertEqual(lillymol.MinorChanges(config_file=config).generate(
            lillymol.MolFromSmiles("CCC")), [])

    def test_empty_molecule_is_rejected(self):
        with self.assertRaises(ValueError):
            lillymol.MinorChanges().generate(lillymol.Molecule())

    def test_input_structure_and_name_are_preserved(self):
        mol = lillymol.MolFromSmiles("C[C@H](O)[13CH2]CC parent")
        original = mol.unique_smiles()
        atoms = [(mol.atomic_number(i), mol.isotope(i), mol.formal_charge(i))
                 for i in range(mol.natoms())]
        lillymol.MinorChanges().generate(mol)
        self.assertEqual(mol.unique_smiles(), original)
        self.assertEqual(mol.name(), "parent")
        self.assertEqual([(mol.atomic_number(i), mol.isotope(i), mol.formal_charge(i))
                          for i in range(mol.natoms())], atoms)

    def test_no_implicit_largest_fragment_preprocessing(self):
        mol = lillymol.MolFromSmiles("CCC.[Na+] salt")
        products = lillymol.MinorChanges().generate(mol)
        self.assertTrue(products)
        self.assertTrue(all(p.number_fragments() == 2 for p in products))
        self.assertEqual(mol.number_fragments(), 2)

    def test_products_have_independent_ownership(self):
        generator = lillymol.MinorChanges()
        parent = lillymol.MolFromSmiles("CCC parent")
        products = generator.generate(parent)
        self.assertGreater(len(products), 1)
        original_second = products[1].unique_smiles()
        products[0].set_name("edited")
        products[0].set_isotope(0, 17)
        self.assertEqual(products[1].name(), "parent")
        self.assertEqual(products[1].unique_smiles(), original_second)
        self.assertEqual(parent.name(), "parent")
        generator.clear_molecule_cache()
        del generator, parent
        gc.collect()
        self.assertTrue(all(p.natoms() > 0 and p.valence_ok() for p in products))
        self.assertEqual(products[0].name(), "edited")

    def test_hundreds_of_products_are_transferred(self):
        config = self.config("add_fragments: true\n" + "\n".join(
            f'fragment: "{"C" * n}"' for n in range(1, 41)))
        generator = lillymol.MinorChanges(config_file=config)
        products = generator.generate(lillymol.MolFromSmiles("CCCCCCCCCCCC parent"))
        self.assertGreater(len(products), 200)
        self.assertEqual(len(products), len(self.identities(products)))
        del generator
        gc.collect()
        self.assertTrue(all(p.name() == "parent" and p.valence_ok() for p in products))

    def test_large_unsigned_fragment_size_is_ignored(self):
        config = self.config("remove_fragment: 4294967295")
        self.assertEqual(lillymol.MinorChanges(config_file=config).generate(
            lillymol.MolFromSmiles("CCCC")), [])

    def test_relative_reaction_and_fragment_configuration(self):
        config = self.config('reaction: "alcohol.rxn"', "reactions with spaces/config.textproto")
        (self.directory / "reactions with spaces" / "alcohol.rxn").write_text('''name: "alcohol_to_amine"
scaffold { smarts: "[C]-[OD1H1]" change_element { atom: 1 element: "N" } }
''')
        products = lillymol.MinorChanges(config_file=config).generate(
            lillymol.MolFromSmiles("CCO alcohol"))
        self.assertEqual(self.identities(products), self.identities([lillymol.MolFromSmiles("CCN")]))
        self.assertTrue(all(p.name() == "alcohol" for p in products))
        config = self.config('add_fragments: true fragment: "F"')
        products = lillymol.MinorChanges(config_file=config).generate(lillymol.MolFromSmiles("CC"))
        self.assertEqual(self.identities(products), self.identities([lillymol.MolFromSmiles("CCF")]))


if __name__ == "__main__":
    unittest.main()
