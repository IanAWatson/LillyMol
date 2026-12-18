"""Reaction SMILES reversal, rejection and output error checks."""
import pathlib
import subprocess
import sys
import tempfile
import unittest

EXE = str(pathlib.Path(sys.argv.pop(1)).resolve())
FORWARD = '[CH3:1][CH2:2][OH:3]>>[CH3:1][CH:2]=[O:3] oxidation\n'


class ReactionReverse(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = pathlib.Path(self.temp.name)
        self.source = self.root / 'reactions.rsmi'
        self.source.write_text(FORWARD)

    def run_tool(self, *args):
        return subprocess.run([EXE, '-i', 'rsmi', *args, str(self.source)],
                              capture_output=True, text=True, timeout=30)

    def test_stdout_and_counts(self):
        result = self.run_tool('-v')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn('Read 1 reactions, wrote 1', result.stderr)
        self.assertNotIn('SMILES INPUT', result.stderr)
        self.assertEqual(result.stdout.strip(),
                         '[CH3:1][CH:2]=[O:3]>>[CH3:1][CH2:2][OH:3] oxidation')

    def test_output_file(self):
        output = self.root / 'reversed.rsmi'
        expected = self.run_tool().stdout
        result = self.run_tool('-S', str(output))
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout, '')
        self.assertEqual(output.read_text(), expected)

    def test_discard_does_not_stop_processing(self):
        self.source.write_text('[CH3:1][O:2][CH3:3]>>[CH3:1][OH:2]+[CH4:3] split\n' + FORWARD)
        result = self.run_tool('-p', '-v')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(len(result.stdout.splitlines()), 1)
        self.assertIn('Read 2 reactions, wrote 1', result.stderr)
        self.assertIn('1 reactions_containing_multi_component_products', result.stderr)

    def test_unmapped_or_disjoint_mapping_is_skipped(self):
        for invalid in ('CO>>C=O unmapped',
                        '[CH3:1][OH:2]>>[CH2:3]=[O:4] disjoint'):
            with self.subTest(invalid=invalid):
                self.source.write_text(invalid + '\n' + FORWARD)
                result = self.run_tool('-v')
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(len(result.stdout.splitlines()), 1)
                self.assertIn('Read 2 reactions, wrote 1', result.stderr)

    def test_write_error_is_fatal(self):
        if not pathlib.Path('/dev/full').exists():
            self.skipTest('/dev/full unavailable')
        result = self.run_tool('-S', '/dev/full')
        self.assertGreater(result.returncode, 0, result.stderr)

    def test_output_cannot_overwrite_input(self):
        alias = self.root / 'alias.rsmi'
        alias.symlink_to(self.source)
        for output in (self.source, alias):
            with self.subTest(output=output):
                result = self.run_tool('-S', str(output))
                self.assertGreater(result.returncode, 0, result.stderr)
                self.assertEqual(self.source.read_text(), FORWARD)

    def test_bad_input_is_fatal(self):
        self.source.write_text('not_a_reaction\n')
        self.assertGreater(self.run_tool().returncode, 0)


if __name__ == '__main__':
    unittest.main()
