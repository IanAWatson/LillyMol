"""Formula prescreens must not remove exact structural matches."""
import pathlib
import subprocess
import sys
import tempfile
import unittest

EXE = str(pathlib.Path(sys.argv.pop(1)).resolve())


class GrepMoleculeTest(unittest.TestCase):
    def matches(self, needle, haystack, *options):
        with tempfile.TemporaryDirectory() as directory:
            source = pathlib.Path(directory) / 'haystack.smi'
            source.write_text(haystack)
            result = subprocess.run([EXE, *options, needle, str(source)],
                                    capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            return result.stdout.splitlines()

    def test_element_counts_and_names(self):
        self.assertEqual(self.matches('B(O)O boronic',
                                     'CC carbon\nOB(O) example\n'),
                         ['OB(O) example boronic'])
        self.assertEqual(self.matches('[Na+] sodium',
                                     'N nitrogen\n[Na+] sodium2\n'),
                         ['[Na+] sodium2 sodium'])

    def test_aromatic_kekule_equivalence(self):
        self.assertEqual(self.matches('c1ccccc1 benzene',
                                     'C1=CC=CC=C1 kekule\nC1CCCCC1 cyclohexane\n'),
                         ['C1=CC=CC=C1 kekule benzene'])

    def test_preprocess_before_filter(self):
        self.assertEqual(self.matches('CC ethane', 'CC.[Na+] salt\n', '-l'),
                         ['CC.[Na+] salt ethane'])
        self.assertEqual(self.matches('CN(=O)=O nitro',
                                     'C[N+](=O)[O-] charged\n', '-g', 'all'),
                         ['C[N+](=O)[O-] charged nitro'])

    def test_formula_is_only_a_screen(self):
        self.assertEqual(self.matches('CCO ethanol',
                                     'COC ether\nOCC ethanol2\n'),
                         ['OCC ethanol2 ethanol'])


if __name__ == '__main__':
    unittest.main()
