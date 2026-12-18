#!/usr/bin/env python3
"""Exercise native SAVI reactions and their substrate restrictions."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

TRXN = Path(sys.argv.pop(1)).resolve()
FILECONV = TRXN.parent / 'fileconv'
TSUBSTRUCTURE = TRXN.parent / 'tsubstructure'
DATA = Path(__file__).resolve().parents[4] / 'data/savi'
EXAMPLES = json.loads((DATA / 'examples.json').read_text())


class SaviReactionTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='savi native examples ')
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)

    def reaction_file(self, number):
        files = {e['file'] for e in EXAMPLES if e['id'] == number}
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
                self.assertEqual(self.canonical(self.products(example['id'], example['reactants'])),
                                 self.canonical(example['products']))

    def test_inventory_and_manifest(self):
        inventory = json.loads((DATA / 'inventory.json').read_text())
        self.assertEqual(len(inventory), 53)
        self.assertEqual(len({r['id'] for r in inventory}), 53)
        self.assertEqual(sum(r['templates'] for r in inventory), 85)
        files = [v['file'] for r in inventory for v in r['native_variants']]
        self.assertEqual(len(files), 9)
        self.assertEqual(len(files), len(set(files)))
        self.assertTrue(all((DATA / f).is_file() for f in files))
        self.assertEqual(set((DATA / 'REACTIONS').read_text().splitlines()),
                         {'PROTO:' + f for f in files})

    def test_suzuki_halogen_priority(self):
        for sidechain in (False, True):
            with self.subTest(sidechain=sidechain):
                self.assertFalse(self.query_matches(6004,
                    'OB(O)c1ccc(I)cc1' if sidechain else 'Brc1ccc(I)cc1', sidechain))
                for halogen in ('Br', 'I'):
                    self.assertFalse(self.query_matches(6006,
                        f'OB(O)c1ccc({halogen})cc1' if sidechain else f'Clc1ccc({halogen})cc1',
                        sidechain))
        self.assertFalse(self.query_matches(6004, 'Brc1ccccc1.CI'))
        self.assertTrue(self.query_matches(6004, 'Brc1ccc(Cl)cc1'))
        self.assertTrue(self.query_matches(6005, 'Ic1ccc(Br)cc1'))
        self.assertTrue(self.query_matches(6005, 'OB(O)c1ccc(I)cc1', True))

    def test_boronic_acid_not_ester(self):
        for number in (6004, 6005, 6006):
            with self.subTest(reaction=number):
                self.assertTrue(self.query_matches(number, 'OB(O)c1ccccc1', True))
                self.assertFalse(self.query_matches(number, 'COB(OC)c1ccccc1', True))

    def test_reaction_filters_competing_halogens_in_both_pools(self):
        products = self.products(6004,
            [['Brc1ccccc1', 'Brc1ccc(I)cc1'],
             ['OB(O)c1ccccc1', 'OB(O)c1ccc(I)cc1']],
            skip_nonmatching_reagents=True)
        self.assertEqual(self.canonical(products), self.canonical(['c1ccc(-c2ccccc2)cc1']))

    def test_acylsulfonamide_local_restrictions(self):
        for smiles in ('NS(N)(=O)=O', 'OCS(N)(=O)=O', 'CC(=O)S(N)(=O)=O'):
            with self.subTest(rejected=smiles):
                self.assertFalse(self.query_matches(7009, smiles))
        for smiles in ('CS(N)(=O)=O', 'CCS(N)(=O)=O', 'NS(=O)(=O)c1ccncc1'):
            with self.subTest(accepted=smiles):
                self.assertTrue(self.query_matches(7009, smiles))
        self.assertFalse(self.query_matches(7009, 'CC(=O)OC', True))

    def test_benzazepinone_scope(self):
        self.assertFalse(self.query_matches(2630, 'CC(=O)C', True))
        self.assertFalse(self.query_matches(2630, 'CN(C)C(=O)CCc1ccccc1'))
        self.assertTrue(self.query_matches(2630, 'C=O', True))
        self.assertTrue(self.query_matches(2630, 'CC=O', True))

    def test_acyl_benzofuran_scope(self):
        self.assertFalse(self.query_matches(2684, 'Oc1ccccc1C#CC'))
        self.assertFalse(self.query_matches(2684, 'COc1ccccc1C#C'))
        self.assertFalse(self.query_matches(2684, 'O=CCl', True))
        self.assertFalse(self.query_matches(2684, 'CC(=O)OC', True))

    def test_aryl_sulfonyl_chloride_scope(self):
        self.assertFalse(self.query_matches(6026, 'CS(=O)(=O)Cl'))
        self.assertFalse(self.query_matches(6026, 'CN(C)C', True))
        self.assertTrue(self.query_matches(6026, 'O=S(=O)(Cl)c1ccccc1'))


if __name__ == '__main__':
    unittest.main()
