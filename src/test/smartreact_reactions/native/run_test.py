#!/usr/bin/env python3
"""Exercise native SMARTReact reactions and their substrate restrictions."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

TRXN = Path(sys.argv.pop(1)).resolve()
FILECONV = TRXN.parent / 'fileconv'
TSUBSTRUCTURE = TRXN.parent / 'tsubstructure'
DATA = Path(__file__).resolve().parents[4] / 'data/smartreact'
EXAMPLES = json.loads((DATA / 'examples.json').read_text())


class SmartReactTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='smartreact examples ')
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)

    def reaction_file(self, number):
        files = {e['file'] for e in EXAMPLES if e['native_id'] == number}
        self.assertEqual(len(files), 1)
        return DATA / files.pop()

    def canonical(self, smiles):
        if not smiles:
            return set()
        path = self.root / 'expected.smi'
        path.write_text(''.join(f'{s} example{i}\n' for i, s in enumerate(smiles)))
        result = subprocess.run([str(FILECONV), '-o', 'usmi', '-S', '-', str(path)],
                                capture_output=True, text=True, timeout=30)
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = [line.split()[0] for line in result.stdout.splitlines()]
        self.assertEqual(len(rows), len(smiles), result.stderr)
        return set(rows)

    def products(self, number, reactants, skip_nonmatching_reagents=False):
        paths = []
        for i, smiles in enumerate(reactants):
            path = self.root / f'reactant{i}.smi'
            molecules = [smiles] if isinstance(smiles, str) else smiles
            path.write_text(''.join(f'{s} reactant{i}_{j}\n' for j, s in enumerate(molecules)))
            paths.append(str(path))
        bad = self.root / 'bad.smi'
        bad.unlink(missing_ok=True)
        options = ['-Z'] if skip_nonmatching_reagents else []
        result = subprocess.run([str(TRXN), '-P', str(self.reaction_file(number)),
                                 '-m', 'each', '-M', 'all', '-z', 'i', '-V', 'bad',
                                 '-o', 'usmi', '-S', '-', *options, *paths], cwd=self.root,
                                capture_output=True, text=True, timeout=30)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertFalse(bad.read_text(), result.stderr)
        return [line.split()[0] for line in result.stdout.splitlines()]

    def query_matches(self, number, smiles, sidechain=False):
        path = self.root / 'query_input.smi'
        path.write_text(smiles + ' example\n')
        query = 'RXN:' + str(self.reaction_file(number))
        if sidechain:
            query += ',sidechain=0'
        result = subprocess.run([str(TSUBSTRUCTURE), '-q', query, '-m', '-', str(path)],
                                capture_output=True, text=True, timeout=30)
        self.assertEqual(result.returncode, 0, result.stderr)
        return bool(result.stdout.strip())

    def test_example_products(self):
        for example in EXAMPLES:
            with self.subTest(case=example['case']):
                self.assertEqual(self.canonical(self.products(example['native_id'], example['reactants'])),
                                 self.canonical(example['products']))

    def test_manifest(self):
        index = json.loads((DATA / 'native_index.json').read_text())
        self.assertEqual(len(index), 4)
        self.assertEqual(len({r['id'] for r in index}), 4)
        self.assertEqual(set((DATA / 'REACTIONS').read_text().splitlines()),
                         {'PROTO:' + r['file'] for r in index})
        self.assertTrue(all((DATA / r['file']).is_file() for r in index))

    def test_phenyl_scope(self):
        for number, sidechain in ((1, False), (3, True), (4, False), (4, True)):
            for smiles in ('Brc1ccncc1', 'Brc1ccc2ccccc2c1', 'Ic1ccccc1',
                           'Clc1ccccc1', 'O=S(=O)(Oc1ccccc1)C(F)(F)F',
                           'BrC1=CC=C[CH-]1',
                           'C1(=CC=CC=C(Br)C1=O)N1CCN(CC1)CCO'):
                with self.subTest(reaction=number, sidechain=sidechain, rejected=smiles):
                    self.assertFalse(self.query_matches(number, smiles, sidechain))
            self.assertTrue(self.query_matches(number, 'Brc1ccccc1', sidechain))
            self.assertTrue(self.query_matches(number, 'Brc1ccc(I)cc1', sidechain))

    def test_compact_phenyl_query_matches_explicit_ring(self):
        old = self.root / 'explicit_ring.textproto'
        old.write_text('''query {
  smarts: "[Br:3]-[c:4]"
  matched_atom_must_be {
    atom: 1
    smarts: "[cR1]1:[cR1]:[cR1]:[cR1]:[cR1]:[cR1]:1"
  }
}
''')
        cases = [('Brc1ccccc1', 1), ('Brc1ccncc1', 0),
                 ('Brc1ccc2ccccc2c1', 0), ('Brc1ccc(I)cc1', 1),
                 ('BrC1=CC=C[CH-]1', 0),
                 ('C1(=CC=CC=C(Br)C1=O)N1CCN(CC1)CCO', 0),
                 ('Brc1ccccc1-c1ccccc1', 1), ('Brc1ccc(Br)cc1', 2)]
        molecules = self.root / 'ring_examples.smi'
        molecules.write_text(''.join(f'{s} case{i}\n' for i, (s, _) in enumerate(cases)))
        result = subprocess.run([str(TSUBSTRUCTURE), '-q', 'PROTO:' + str(old),
                                 '-s', '[Br:3]-[/IWfss1/IWrh0cr6:4] compact',
                                 '-a', str(molecules)], capture_output=True, text=True, timeout=30)
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = result.stdout.splitlines()[1:]
        self.assertEqual(len(rows), len(cases))
        for row, (_, expected) in zip(rows, cases):
            self.assertEqual(list(map(int, row.split()[1:])), [expected, expected], row)

    def test_alcohol_scope(self):
        for smiles in ('CC(C)(C)O', 'OCc1ccccc1', 'Oc1ccccc1', 'C=CO', 'CC(=O)O', 'CCOC'):
            with self.subTest(rejected=smiles):
                self.assertFalse(self.query_matches(1, smiles, True))
        for smiles in ('CO', 'CCO', 'OC1CCCCC1', 'C=CCO'):
            with self.subTest(accepted=smiles):
                self.assertTrue(self.query_matches(1, smiles, True))

    def test_alkyl_scope(self):
        for number, sidechain in ((2, False), (2, True), (3, False)):
            for smiles in ('C=CBr', 'C#CBr', 'CC(=O)Br', 'BrCC(=O)C', 'BrCC(=S)C'):
                with self.subTest(reaction=number, sidechain=sidechain, rejected=smiles):
                    self.assertFalse(self.query_matches(number, smiles, sidechain))
            for smiles in ('CBr', 'CCBr', 'BrC1CCCCC1', 'CC(Br)C(=O)C'):
                with self.subTest(reaction=number, sidechain=sidechain, accepted=smiles):
                    self.assertTrue(self.query_matches(number, smiles, sidechain))

    def test_alcohol_enantiomers_converge(self):
        left = self.products(1, ['COc1ccc(Br)cc1', 'CCCCCC[C@H](C)O'])
        right = self.products(1, ['COc1ccc(Br)cc1', 'CCCCCC[C@@H](C)O'])
        self.assertEqual(self.canonical(left), self.canonical(right))
        self.assertTrue(left)
        self.assertTrue(all('@' not in s for s in left + right))

    def test_both_alkyl_centres_become_unspecified(self):
        products = self.products(2, ['CCCCCC[C@H](C)Br', 'CC[C@H](C)Br'])
        self.assertTrue(products)
        self.assertTrue(all('@' not in s for s in products))

    def test_unrelated_configuration_is_retained(self):
        a = self.canonical(self.products(3, ['CCBr', 'C[C@H](O)c1ccc(Br)cc1']))
        b = self.canonical(self.products(3, ['CCBr', 'C[C@@H](O)c1ccc(Br)cc1']))
        self.assertTrue(a)
        self.assertTrue(b)
        self.assertNotEqual(a, b)
        self.assertEqual(a, self.canonical(['C[C@H](O)c1ccc(CC)cc1']))

    def test_both_phenyl_sites_are_enumerated(self):
        products = self.products(4, ['Brc1ccc(Br)c(C)c1', 'Brc1ccccc1'])
        self.assertEqual(len(self.canonical(products)), 2)


if __name__ == '__main__':
    unittest.main()
