"""CLI regressions for configuration, reaction loading and atom restrictions."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

EXE = str(Path(sys.argv.pop(1)).resolve())
REACTION = '''# An ordinary scaffold-only textproto reaction.
name: "alcohol_to_amine"
scaffold {
  smarts: "[C]-[OD1H1]"
  change_element { atom: 1 element: "N" }
}
'''


class MinorChangesCli(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        (self.root / "alcohol.rxn").write_text(REACTION)

    def run_tool(self, config, *args, smiles="CCO parent\n", config_name="config.textproto", env=None):
        path = self.root / config_name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(config)
        (self.root / "input.smi").write_text(smiles)
        return subprocess.run([EXE, "-C", config_name, *args, "input.smi"], cwd=self.root,
                              env=env, text=True, capture_output=True, timeout=15)

    def products(self, result):
        self.assertEqual(result.returncode, 0, result.stderr)
        return [line.split()[0] for line in result.stdout.splitlines()]

    def test_formula_difference(self):
        config = 'reaction: "alcohol.rxn"'
        self.assertEqual(self.products(self.run_tool(config, '-f', '0')), [])
        self.assertEqual(self.products(self.run_tool(config, '-f', '1')), [])
        self.assertEqual(self.products(self.run_tool(config, '-f', '2')), ['NCC'])
        self.assertEqual(self.products(self.run_tool(config + ' max_formula_difference: 1')), [])
        # Command line overrides the config, including an explicit zero.
        self.assertEqual(self.products(self.run_tool(
            config + ' max_formula_difference: 0', '-f', '2')), ['NCC'])
        self.assertEqual(self.products(self.run_tool(
            config + ' max_formula_difference: 2', '-f', '0')), [])
        # Each input gets its own reference, even when product identities persist.
        self.assertEqual(len(self.products(self.run_tool(
            config, '-f', '2', smiles='CCO first\nCCCCCO second\n'))), 2)
        # Formula-identical changes remain possible at zero.
        self.assertTrue(self.products(self.run_tool(
            'single_to_double_bond: true', '-f', '0', smiles='CCCC parent\n')))
        for value in ('-1', 'bad', '1.5'):
            with self.subTest(value=value):
                self.assertNotEqual(self.run_tool(config, '-f', value).returncode, 0)

    def test_existing_absolute_reaction_path(self):
        self.assertEqual(self.products(self.run_tool(f'reaction: "{self.root}/alcohol.rxn"')), ["NCC"])

    def test_current_directory_reaction(self):
        self.assertEqual(self.products(self.run_tool('reaction: "alcohol.rxn"')), ["NCC"])

    def test_environment_in_reaction_path(self):
        env = dict(os.environ, MINOR_CHANGES_REACTIONS=str(self.root))
        result = self.run_tool('reaction: "${MINOR_CHANGES_REACTIONS}/alcohol.rxn"', env=env)
        self.assertEqual(self.products(result), ["NCC"])

    def test_relative_reaction_uses_config_directory(self):
        (self.root / "configs").mkdir()
        (self.root / "configs" / "alcohol.rxn").write_text(REACTION)
        (self.root / "alcohol.rxn").write_text("not a reaction")
        result = self.run_tool('reaction: "alcohol.rxn"', config_name="configs/settings.textproto")
        self.assertEqual(self.products(result), ["NCC"])

    def test_reaction_list_is_relative_to_config_and_its_entries_to_list(self):
        directory = self.root / "configs" / "lists"
        directory.mkdir(parents=True)
        (directory / "alcohol.rxn").write_text(REACTION)
        (directory / "reactions.list").write_text("  # list comment\n\n  alcohol.rxn  \n")
        result = self.run_tool('file_of_reactions: "lists/reactions.list"',
                               config_name="configs/settings.textproto")
        self.assertEqual(self.products(result), ["NCC"])

    def test_configuration_failures_are_fatal(self):
        (self.root / "bad.rxn").write_text("not a valid reaction")
        for config in ('reaction: "missing.rxn"', 'reaction: "bad.rxn"',
                       'only_process_query: "SMARTS:["'):
            with self.subTest(config=config):
                result = self.run_tool(config)
                self.assertGreater(result.returncode, 0, result.stderr)
                self.assertEqual(result.stdout, "")

    def test_cli_query_option(self):
        config = "single_to_double_bond: true"
        result = self.run_tool(config, "-q", "SMARTS:C", smiles="CCCCCCCC parent\n")
        self.assertEqual(len(self.products(result)), 4)
        result = self.run_tool(config, "-q", "SMARTS:N", smiles="CCCCCCCC parent\n")
        self.assertEqual(self.products(result), [])

    def test_cli_exclusion_only(self):
        result = self.run_tool("single_to_double_bond: true", "-n", "N",
                               smiles="CCCCCCCC parent\n")
        self.assertEqual(len(self.products(result)), 4)

    def test_reaction_respects_atom_restrictions(self):
        for option, smarts in (("-s", "C"), ("-n", "O")):
            result = self.run_tool('reaction: "alcohol.rxn"', option, smarts)
            self.assertEqual(self.products(result), [])
        result = self.run_tool('reaction: "alcohol.rxn"', "-s", "[C]-[O]")
        self.assertEqual(self.products(result), ["NCC"])

    def test_bivalent_library_has_its_own_limit(self):
        (self.root / "fragments.textproto").write_text(
            'smi: "[1CH4]" n: 10\nsmi: "[1CH3][1CH3]" n: 9\n')
        result = self.run_tool('insert_fragments: true max_bivalent_fragment_lib_size: 1',
                               "-B", "fragments.textproto", smiles="CC parent\n")
        products = self.products(result)
        self.assertEqual(len(products), 1)
        self.assertEqual(products[0].count("C"), 3)
        result = self.run_tool('insert_fragments: true max_fragment_lib_size: 1 '
                               'max_bivalent_fragment_lib_size: 2',
                               "-B", "fragments.textproto", smiles="CC parent\n")
        self.assertEqual(sorted(s.count("C") for s in self.products(result)), [3, 4])

    def test_soft_limit_can_be_exceeded(self):
        result = self.run_tool("single_to_double_bond: true", "-M", "1",
                               smiles="CCCCCCCC parent\n")
        self.assertEqual(len(self.products(result)), 4)


if __name__ == "__main__":
    unittest.main()
