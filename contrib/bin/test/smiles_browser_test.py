#!/usr/bin/env python3
"""Regression tests for zero-depiction diagnostics; requires RDKit."""
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SCRIPT = Path(__file__).resolve().parents[1] / 'smiles_browser.py'


class DiagnosticsTest(unittest.TestCase):
    def run_browser(self, text, *options, suffix='.txt', stdin=False):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            source = root / ('input' + suffix)
            source.write_text(text)
            output = root / 'output.html'
            command = [sys.executable, str(SCRIPT), '-' if stdin else str(source),
                       '-o', str(output), *options]
            result = subprocess.run(command, input=text if stdin else None,
                                    capture_output=True, text=True, timeout=30)
            self.assertEqual(result.returncode, 0, result.stderr)
            return result.stderr, output.read_text()

    def test_csv_header(self):
        stderr, html = self.run_browser('id,activity,SMILES\nid_1,1.2,CCO\nid_2,2.3,CCN\n',
                                        suffix='.csv')
        self.assertIn("Column 3 ('SMILES')", stderr)
        self.assertIn('Retry with --smiles_column 3.', stderr)
        self.assertIn('</html>', html)

    def test_undeclared_header(self):
        stderr, _ = self.run_browser('id smi\nid_1 CCO\nid_2 CCN\n')
        self.assertIn('Retry with --smiles_column 2 --header.', stderr)

    def test_headerless_stdin(self):
        stderr, _ = self.run_browser('id_1 1.2 CCO\nid_2 2.3 CCN\n', stdin=True)
        self.assertIn('Retry with --smiles_column 3.', stderr)

    def test_declared_tab_header(self):
        stderr, _ = self.run_browser('id\tcanonical_smiles\nid_1\tCCO\nid_2\tCCN\n',
                                     '--header', '--separator', r'\t', stdin=True)
        self.assertIn('Retry with --smiles_column 2.', stderr)

    def test_ambiguous(self):
        stderr, _ = self.run_browser('id_1 CCO CCN\nid_2 CCC CCF\n')
        self.assertIn('Several columns qualify (2, 3)', stderr)
        self.assertNotIn('Retry with', stderr)

    def test_no_candidate(self):
        stderr, _ = self.run_browser('id_1 12.3\nid_2 45.6\n')
        self.assertIn('No consistent SMILES column found', stderr)

    def test_success_suppresses_diagnostic(self):
        stderr, html = self.run_browser('CCO id_1\nCCN id_2\n')
        self.assertIn('<svg', html)
        self.assertNotIn('no structures were rendered', stderr)

    def test_partial_success_suppresses_diagnostic(self):
        stderr, html = self.run_browser('invalid_token id_1\nCCN id_2\n')
        self.assertIn('<svg', html)
        self.assertNotIn('no structures were rendered', stderr)

    def test_multiple_selected_columns(self):
        stderr, html = self.run_browser('id_1 CCO\nid_2 CCN\n', '--smiles_column', '1,2')
        self.assertIn('<svg', html)
        self.assertNotIn('no structures were rendered', stderr)

    def test_empty_selected_cells(self):
        stderr, _ = self.run_browser('id,SMILES\n,CCO\n,CCN\n', suffix='.csv')
        self.assertIn('Retry with --smiles_column 2.', stderr)

    def test_bounded_sample(self):
        stderr, _ = self.run_browser('id smiles\n' + ''.join(
            f'id_{i} CCO\n' for i in range(100)), '--header')
        self.assertIn('all 20 sampled records', stderr)

    def test_empty(self):
        stderr, _ = self.run_browser('')
        self.assertIn('No data records were available', stderr)

    def test_inconsistent_candidate(self):
        stderr, _ = self.run_browser('id_1 CCO\nid_2 invalid_token\n')
        self.assertIn('No consistent SMILES column found', stderr)

    def test_selected_column_retry(self):
        stderr, html = self.run_browser('id_1 CCO\nid_2 CCN\n', '--smiles_column', '2')
        self.assertIn('<svg', html)
        self.assertNotIn('no structures were rendered', stderr)


if __name__ == '__main__':
    unittest.main()
