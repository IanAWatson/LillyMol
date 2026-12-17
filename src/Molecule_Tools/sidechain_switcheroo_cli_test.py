"""Formula filtering against pooled starting molecules in Sidechain Switcheroo."""
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

EXE = str(Path(sys.argv.pop(1)).resolve())
INPUT = 'CO small\nCCCOCCC large\n'


class FormulaDifference(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.input = Path(self.tmp.name) / 'input.smi'

    def run_tool(self, *args, smiles=INPUT, query="O-C"):
        self.input.write_text(smiles)
        return subprocess.run([EXE, '-s', query, '-I', '-V', '-z', 'i',
                               *args, str(self.input)], capture_output=True,
                              text=True, timeout=30)

    def products(self, result):
        self.assertEqual(result.returncode, 0, result.stderr)
        return [line.split()[0] for line in result.stdout.splitlines()]

    def test_disabled_and_inclusive_limit(self):
        baseline = self.run_tool()
        self.assertEqual(self.products(baseline), ['OCCC', 'CCCOC'])
        for limit in ('0', '1', '2', '3'):
            with self.subTest(limit=limit):
                self.assertEqual(self.products(self.run_tool('-f', limit)), [])
        self.assertEqual(self.run_tool('-f', '4').stdout, baseline.stdout)
        # The upper atom-count bound must not overflow for a large valid limit.
        self.assertEqual(self.run_tool('-f', '4294967295').stdout, baseline.stdout)

    def test_atom_count_rejection_before_formula_comparison(self):
        result = self.run_tool('-f', '0', '-v')
        self.assertEqual(self.products(result), [])
        self.assertIn('2 had no compatible starting atom count', result.stderr)
        self.assertIn('2 products discarded for formula difference', result.stderr)
        result = self.run_tool('-f', '2', '-v')
        self.assertEqual(self.products(result), [])
        self.assertIn('0 had no compatible starting atom count', result.stderr)

    def test_any_starting_formula_and_zero_limit(self):
        # Propanol generated on the methanol scaffold matches the formula of
        # isopropanol, rather than that of either of its contributing parents.
        result = self.run_tool('-f', '0', smiles=INPUT + 'CC(O)C isomer\n')
        self.assertEqual(self.products(result), ['OCCC', 'CCCOC(C)C'])

    def test_formula_deduplication(self):
        result = self.run_tool('-f', '0', '-v',
                               smiles=INPUT + 'CC(O)C isomer\nCC(C)O duplicate\n')
        self.products(result)
        self.assertIn('Stored 3 distinct starting formulas in 3 atom count buckets',
                      result.stderr)

    def test_reference_is_preprocessed(self):
        baseline = self.products(self.run_tool('-f', '4'))
        result = self.run_tool('-l', '-f', '4', '-v',
                               smiles='CO.Cl small\nCCCOCCC.Cl large\n')
        self.assertEqual(self.products(result), baseline)
        self.assertIn('Stored 2 distinct starting formulas in 2 atom count buckets',
                      result.stderr)

    def test_unmatched_input_still_contributes_reference_formula(self):
        # Split only ethers. Hydrogen replacement generates propanol, while
        # isopropanol never matches the splitting query.
        result = self.run_tool('-h', '-f', '0', query='[OD2]-C',
                               smiles=INPUT + 'CC(O)C isomer\n')
        self.assertIn('OCCC', self.products(result))

    def test_large_formula_counts_are_not_clamped(self):
        # With >255 carbons, clamped fixed-count vectors would hide the lost
        # carbon/hydrogen-bearing-carbon counts and incorrectly pass at limit 1.
        smiles = 'CO small\n' + 'C' * 300 + 'OC large\n'
        self.assertEqual(self.products(self.run_tool('-f', '1', smiles=smiles)), [])
        self.assertEqual(len(self.products(self.run_tool('-f', '3', smiles=smiles))), 2)

    def test_invalid_limits(self):
        for limit in ('-1', '1.5', 'bad', '4294967296'):
            with self.subTest(limit=limit):
                result = self.run_tool('-f', limit)
                self.assertNotEqual(result.returncode, 0)
                self.assertEqual(result.stdout, '')
                self.assertIn('maximum formula difference', result.stderr)


if __name__ == '__main__':
    unittest.main()
