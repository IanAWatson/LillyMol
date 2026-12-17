#!/usr/bin/env python3
"""Native AutoClickChem examples and targeted scope/atom-conservation checks."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

TRXN = Path(sys.argv.pop(1)).resolve()
FILECONV = TRXN.parent / 'fileconv'
DATA = Path(__file__).resolve().parents[4] / 'data/autoclickchem'
EXAMPLES = json.loads((DATA / 'examples.json').read_text())


class AutoClickChemTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='autoclickchem examples ')
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def canonical(self, smiles):
        if not smiles:
            return set()
        path = self.root / 'expected.smi'
        path.write_text(''.join(f'{s} expected{i}\n' for i, s in enumerate(smiles)))
        result = subprocess.run([str(FILECONV), '-g', 'azid', '-o', 'usmi', '-S', '-', str(path)],
                                capture_output=True, text=True, timeout=30)
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = [line.split()[0] for line in result.stdout.splitlines()]
        self.assertEqual(len(rows), len(smiles), result.stderr)
        return set(rows)

    def products(self, number, reactants):
        example = next(e for e in EXAMPLES if e['number'] == number)
        paths = []
        for i, smi in enumerate(reactants):
            path = self.root / f'reagent{i}.smi'
            path.write_text(f'{smi} example\n')
            paths.append(str(path))
        bad = self.root / 'bad.smi'
        bad.unlink(missing_ok=True)
        result = subprocess.run([str(TRXN), '-P', str(DATA / example['file']),
                                 '-m', 'each', '-M', 'all', '-z', 'i', '-V', 'bad',
                                 '-o', 'usmi', '-S', '-', *paths], cwd=self.root,
                                capture_output=True, text=True, timeout=30)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertFalse(bad.read_text(), result.stderr)
        return [line.split()[0] for line in result.stdout.splitlines()]

    def test_single_input_manifest(self):
        expected = {'PROTO:' + e['file'] for e in EXAMPLES if len(e['reactants']) == 1}
        actual = (DATA / 'SINGLE_INPUT_REACTIONS').read_text().splitlines()
        self.assertEqual(len(actual), len(set(actual)))
        self.assertEqual(set(actual), expected)

    def test_supplied_examples(self):
        for e in EXAMPLES:
            with self.subTest(reaction=e['name']):
                self.assertEqual(self.canonical(self.products(e['number'], e['reactants'])),
                                 self.canonical(e['expected_products']))

    def test_cycloaddition_preserves_both_alkyne_carbons(self):
        products = self.products(5, ['CC#C', 'CN=[N+]=[N-]'])
        self.assertEqual(self.canonical(products), self.canonical([
            'Cc1n(C)nnc1', 'Cc1nnn(C)c1']))

    def test_neutral_azide_input(self):
        self.assertEqual(self.canonical(self.products(11, ['CCN=N#N'])),
                         self.canonical(['CCN']))
        self.assertEqual(self.canonical(self.products(5, ['CC#C', 'CN=N#N'])),
                         self.canonical(self.products(5, ['CC#C', 'CN=[N+]=[N-]'])))

    def test_azide_outputs_are_neutral(self):
        for number in (6, 8, 17, 22, 30):
            e = next(e for e in EXAMPLES if e['number'] == number)
            with self.subTest(reaction=number):
                products = self.products(number, e['reactants'])
                self.assertTrue(products)
                self.assertTrue(all('+' not in s and '-' not in s for s in products))

    def test_ester_leaving_group_is_removed(self):
        self.assertEqual(self.canonical(self.products(23, ['CC(=O)OCC', 'CN'])),
                         self.canonical(['CC(=O)NC']))

    def test_protonated_amine_is_neutralised(self):
        self.assertEqual(self.canonical(self.products(13, ['CC(=O)O', 'C[NH3+]'])),
                         self.canonical(['CC(=O)NC']))

    def test_lactone_is_not_an_acyclic_ester(self):
        for number, reagent in ((23, 'CN'), (24, 'CO'), (25, 'CS')):
            with self.subTest(reaction=number):
                self.assertEqual(self.products(number, ['O=C1OCCC1', reagent]), [])


if __name__ == '__main__':
    unittest.main()
