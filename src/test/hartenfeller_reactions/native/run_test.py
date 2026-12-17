#!/usr/bin/env python3
"""Check native reactions against independently specified product structures."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

TRXN = Path(sys.argv.pop(1)).resolve()
FILECONV = TRXN.parent / 'fileconv'
HOME = Path(__file__).resolve().parents[4]
REACTIONS = HOME / 'data/hartenfeller/native'
DIAMINE = 'c1c(NC)c(N)ccc1'
BENZIMIDAZOLE = 'Cn1c(C)nc2ccccc21'


class NativeReactionTestCase(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='native benzimidazole ')
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)

    def canonical(self, smiles):
        path = self.root / 'expected.smi'
        path.write_text(''.join(f'{s} expected{i}\n' for i, s in enumerate(smiles)))
        result = subprocess.run([str(FILECONV), '-o', 'usmi', '-S', '-', str(path)],
                                capture_output=True, text=True, timeout=30)
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = [line.split()[0] for line in result.stdout.splitlines()]
        self.assertEqual(len(rows), len(smiles), result.stderr)
        return sorted(rows)

    def products(self, number, scaffolds, reagents=(), skip_sidechains=False, extra_args=(),
                 scaffold_mode='each', sidechain_mode='all'):
        files = list(REACTIONS.glob(f'{number:02d}_*.textproto'))
        self.assertEqual(len(files), 1)
        for name, molecules in [('scaffold', scaffolds), ('reagent', reagents)]:
            (self.root / (name + '.smi')).write_text(
                ''.join(f'{smi} {name}{i}\n' for i, smi in enumerate(molecules)))
        args = [str(TRXN), '-P', str(files[0]), '-M', sidechain_mode,
                '-z', 'i', '-V', 'bad', '-o', 'usmi', '-S', '-', *extra_args]
        if scaffold_mode is not None:
            args.extend(['-m', scaffold_mode])
        if skip_sidechains:
            args.append('-Z')
        inputs = ['scaffold.smi'] + (['reagent.smi'] if reagents else [])
        result = subprocess.run([*args, *inputs], cwd=self.root,
                                capture_output=True, text=True, timeout=30)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertFalse((self.root / 'bad.smi').read_text(), result.stderr)
        return sorted(line.split()[0] for line in result.stdout.splitlines())


class NativeBenzimidazole(NativeReactionTestCase):
    def test_supplied_examples(self):
        for number, reagent in [(2, 'CC(=O)O'), (3, 'CC(=O)')]:
            with self.subTest(reaction=number):
                self.assertEqual(self.products(number, [DIAMINE], [reagent]),
                                 self.canonical([BENZIMIDAZOLE]))

    def test_acid_and_methyl_ester_leave_no_extra_fragments(self):
        self.assertEqual(self.products(2, [DIAMINE], ['CC(=O)O', 'CC(=O)OC']),
                         self.canonical([BENZIMIDAZOLE, BENZIMIDAZOLE]))
        expected = 'Cn1c(-c2ccccc2)nc2ccccc21'
        self.assertEqual(self.products(2, [DIAMINE], ['O=C(O)c1ccccc1', 'COC(=O)c1ccccc1']),
                         self.canonical([expected, expected]))
        self.assertEqual(self.products(3, [DIAMINE], ['O=Cc1ccccc1']),
                         self.canonical([expected]))

    def test_starting_kekule_forms_and_explicit_hydrogens(self):
        scaffolds = [DIAMINE, 'CNC1=C(N)C=CC=C1', 'CNC1=CC=CC=C1N',
                     'C[NH]c1c([NH2])cccc1']
        for number, reagent in [(2, 'CC(=O)O'), (3, 'CC=O')]:
            with self.subTest(reaction=number):
                self.assertEqual(self.products(number, scaffolds, [reagent]),
                                 self.canonical([BENZIMIDAZOLE] * len(scaffolds)))

    def test_substitution_heteroaromatic_and_fused_rings(self):
        scaffolds = ['CNc1c(N)cc(F)cc1', 'CNc1c(N)ccnc1',
                     'CNc1c(N)ccc2ccccc12']
        expected = ['Cn1c(C)nc2cc(F)ccc21', 'Cn1c(C)nc2ccncc21',
                    'Cn1c(C)nc2ccc3ccccc3c21']
        for number, reagent in [(2, 'CC(=O)O'), (3, 'CC=O')]:
            with self.subTest(reaction=number):
                self.assertEqual(self.products(number, scaffolds, [reagent]),
                                 self.canonical(expected))

    def test_unmatched_functional_groups_are_preserved(self):
        scaffold = 'CNc1c(N)cc(C(=O)O)cc1'
        expected = 'Cn1c(C)nc2cc(C(=O)O)ccc21'
        for number, reagent in [(2, 'CC(=O)O'), (3, 'CC=O')]:
            with self.subTest(reaction=number):
                self.assertEqual(self.products(number, [scaffold], [reagent]),
                                 self.canonical([expected]))
        # Remove only the reacting carbonyl oxygen, preserving the other one.
        self.assertEqual(self.products(2, [DIAMINE], ['CC(=O)CC(=O)O']),
                         self.canonical(['Cn1c(CC(C)=O)nc2ccccc21']))

    def test_remote_chirality_is_preserved(self):
        scaffold = 'C[C@H](F)Nc1ccccc1N'
        expected = 'C[C@H](F)n1c(C)nc2ccccc21'
        for number, reagent in [(2, 'CC(=O)O'), (3, 'CC=O')]:
            with self.subTest(reaction=number):
                self.assertEqual(self.products(number, [scaffold], [reagent]),
                                 self.canonical([expected]))

    def test_scaffold_selectivity(self):
        scaffolds = [DIAMINE, 'CNc1cc(N)ccc1', 'CNc1ccc(N)cc1',
                     'Nc1ccccc1N', 'CN(C)c1ccccc1N']
        for number, reagent in [(2, 'CC(=O)O'), (3, 'CC=O')]:
            with self.subTest(reaction=number):
                self.assertEqual(self.products(number, scaffolds, [reagent]),
                                 self.canonical([BENZIMIDAZOLE]))

    def test_reagent_selectivity(self):
        # Keep a positive control so ignoring nonmatching sidechains is not
        # confused with the tool failing to construct or load the reaction.
        self.assertEqual(self.products(2, [DIAMINE],
            ['CC(=O)O', 'CC(C)=O', 'CCOC(C)=O', 'O=CO'], skip_sidechains=True),
            self.canonical([BENZIMIDAZOLE]))
        self.assertEqual(self.products(3, [DIAMINE],
            ['CC=O', 'CC(C)=O', 'CC(=O)O', 'C=O'], skip_sidechains=True),
            self.canonical([BENZIMIDAZOLE]))



class NativeOtherReactions(NativeReactionTestCase):
    def test_benzothiazole(self):
        self.assertEqual(self.products(4, ['Sc1ccccc1N'], ['CC=O', 'CCC=O']),
                         self.canonical(['Cc1nc2ccccc2s1', 'CCc1nc2ccccc2s1']))
        self.assertEqual(self.products(4, ['Sc1c(N)ccnc1'], ['CC=O']),
                         self.canonical(['Cc1nc2ccncc2s1']))

    def test_benzoxazole(self):
        scaffold = 'Oc1ccccc1N'
        self.assertEqual(self.products(5, [scaffold], ['O=Cc1ccccc1', 'O=Cc1ccc(F)cc1']),
                         self.canonical(['c1ccc(-c2nc3ccccc3o2)cc1',
                                         'Fc1ccc(-c2nc3ccccc3o2)cc1']))
        self.assertEqual(self.products(6, [scaffold], ['CC(=O)O']),
                         self.canonical(['Cc1nc2ccccc2o1']))
        self.assertEqual(self.products(6, ['Oc1c(N)ccnc1'], ['CC(=O)O']),
                         self.canonical(['Cc1nc2ccncc2o1']))

    def test_aryl_cyclisation_kekule_and_selectivity(self):
        for number, atom, reagent, expected in (
            (4, 'S', 'CC=O', 'Cc1nc2ccccc2s1'),
            (5, 'O', 'O=Cc1ccccc1', 'c1ccc(-c2nc3ccccc3o2)cc1'),
            (6, 'O', 'CC(=O)O', 'Cc1nc2ccccc2o1')):
            with self.subTest(reaction=number):
                scaffolds = [f'{atom}C1=C(N)C=CC=C1', f'{atom}C1=CC=CC=C1N',
                             f'{atom}c1cc(N)ccc1', f'{atom}c1ccc(N)cc1',
                             f'{atom}c1ccccc1NC']
                self.assertEqual(self.products(number, scaffolds, [reagent]),
                                 self.canonical([expected, expected]))
        self.assertEqual(self.products(5, ['Oc1ccccc1N'], ['O=Cc1ccccc1', 'CC=O'],
                                       skip_sidechains=True),
                         self.canonical(['c1ccc(-c2nc3ccccc3o2)cc1']))
        self.assertEqual(self.products(6, ['Oc1ccccc1N'], ['CC(=O)O', 'CC(=O)OC'],
                                       skip_sidechains=True),
                         self.canonical(['Cc1nc2ccccc2o1']))

    def test_thiazole(self):
        self.assertEqual(self.products(7, ['CC(=O)C(Cl)C', 'CC(=O)C(Br)C',
                                           'CC(=O)C(I)C', 'CC(=O)[C@H](Br)C',
                                           'CC(=O)[C@@H](Br)C'], ['NC(=S)C']),
                         self.canonical(['Cc1nc(C)c(C)s1'] * 5))
        self.assertEqual(self.products(7, ['COCC(=O)C(Br)C'], ['NC(=S)C']),
                         self.canonical(['COCc1nc(C)sc1C']))
        self.assertEqual(self.products(7, ['CC(=O)C(Br)C'], ['NC(=S)N']),
                         self.canonical(['Cc1nc(N)sc1C']))
        # The source requires a CH1 alpha carbon and Cl/Br/I, not fluorine.
        self.assertEqual(self.products(7, ['CC(=O)C(Br)C', 'CC(=O)CBr',
                                           'CC(=O)C(F)C'], ['NC(=S)C']),
                         self.canonical(['Cc1nc(C)c(C)s1']))

    def test_hydroxynicotinonitrile(self):
        self.assertEqual(self.products(17, ['CC(=O)CC(=O)C', 'CC(=O)C(C)C(=O)C',
                                           'CC(=O)C', 'CC(=O)CC(=O)O',
                                           'CC(=O)C(O)C(=O)C']),
                         self.canonical(['Cc1cc(C)c(C#N)c(O)n1',
                                         'Cc1c(C)c(C)c(C#N)c(O)n1']))
        # The native net transformation explicitly removes both carbonyl
        # oxygens and introduces an unlabelled hydroxyl oxygen. The isotope
        # labels break starting symmetry, so two orientations yield the same
        # unlabelled product after those atoms are removed.
        self.assertEqual(self.products(17, ['CC(=[18O])CC(=[17O])C']),
                         self.canonical(['Cc1cc(C)c(C#N)c(O)n1'] * 2))

    def test_diketone_regioisomers_and_loss_of_reacting_chirality(self):
        self.assertEqual(self.products(17, ['CC(=O)[C@H](C)C(=O)CC']),
                         self.canonical(['CCc1c(C)c(C)c(C#N)c(O)n1',
                                         'Cc1c(C)c(CC)c(C#N)c(O)n1']))

    def test_friedlaender_quinoline(self):
        scaffold = 'Nc1ccccc1C=O'
        self.assertEqual(self.products(24, [scaffold], ['CCC(=O)C', 'CCCC(=O)C']),
                         self.canonical(['Cc1nc2ccccc2cc1C', 'Cc1nc2ccccc2cc1CC']))
        self.assertEqual(self.products(24, [scaffold, 'NC1=C(C=O)C=CC=C1',
                                            'NC1=CC=CC=C1C=O', 'Nc1cccc(C=O)c1C'],
                                       ['CCC(=O)C']),
                         self.canonical(['Cc1nc2ccccc2cc1C'] * 3))
        # Ketones without a qualifying alpha CH2 must not be used.
        self.assertEqual(self.products(24, [scaffold], ['CCC(=O)C', 'CC(C)=O',
                                                        'CC=O'], skip_sidechains=True),
                         self.canonical(['Cc1nc2ccccc2cc1C']))

    def test_mitsunobu_tautomer_and_regioisomer_pairs(self):
        for number in (37, 38, 39, 40):
            reagent = 'N1=NNC=N1' if number < 39 else 'N1N=NC=N1'
            other = 'N1N=NC=N1' if number < 39 else 'N1=NNC=N1'
            ring = 'n1nnnc1' if number in (37, 39) else 'n1nncn1'
            with self.subTest(reaction=number):
                self.assertEqual(self.products(number, ['CC(O)C', 'CCO'],
                                               [reagent, other], skip_sidechains=True),
                                 self.canonical(['CC(C)' + ring, 'CC' + ring]))
                self.assertEqual(self.products(number, ['CC(O)C', 'CC(C)(O)C',
                                                        'CO', 'c1ccccc1O'], [reagent]),
                                 self.canonical(['CC(C)' + ring]))

    def test_triazole_acids_and_esters(self):
        self.assertEqual(self.products(16, ['CC#N'], ['CC(=O)O', 'CC(=O)OC', 'CC(=O)OCC']),
                         self.canonical(['Cc1n[nH]c(C)n1'] * 3))
        self.assertEqual(self.products(16, ['CCC#N'], ['O=C(O)c1ccccc1']),
                         self.canonical(['CCc1n[nH]c(-c2ccccc2)n1']))
        self.assertEqual(self.products(16, ['CC#N', 'C#N'], ['CC(=O)O', 'CC(C)=O'],
                                       skip_sidechains=True),
                         self.canonical(['Cc1n[nH]c(C)n1']))

    def test_terminal_alkyne_annulations(self):
        for number, scaffold, expected in (
            (25, 'Ic1ccccc1O', 'Cc1oc2ccccc2c1'),
            (26, 'Ic1ccccc1SC', 'Cc1sc2ccccc2c1'),
            (27, 'Ic1ccccc1N', 'Cc1[nH]c2ccccc2c1')):
            with self.subTest(reaction=number):
                bromide = scaffold.replace('I', 'Br', 1)
                chloride = scaffold.replace('I', 'Cl', 1)
                self.assertEqual(self.products(number, [scaffold, bromide, chloride],
                                               ['CC#C', 'CC#CC'], skip_sidechains=True),
                                 self.canonical([expected] * 2))
                kekule = scaffold.replace('c1ccccc1', 'C1=CC=CC=C1')
                self.assertEqual(self.products(number, [kekule], ['CC#C']),
                                 self.canonical([expected]))

    def test_decarboxylative_activation_and_nitro_forms(self):
        nitro = 'O=[N+]([O-])c1ccccc1C(=O)O'
        expected = 'O=[N+]([O-])c1ccccc1-c1ccccc1'
        self.assertEqual(self.products(53, [nitro, 'CC(=O)c1ccccc1C(=O)O',
                                        'CS(=O)(=O)c1ccccc1C(=O)O'],
                                       ['Brc1ccccc1']),
                         self.canonical([expected, 'CC(=O)c1ccccc1-c1ccccc1',
                                         'CS(=O)(=O)c1ccccc1-c1ccccc1']))
        self.assertEqual(self.products(53, [nitro], ['Brc1ccccc1'], extra_args=['-g', 'all']),
                         self.canonical(['O=N(=O)c1ccccc1-c1ccccc1']))
        self.assertEqual(self.products(53, [nitro, 'O=C(O)c1ccccc1',
                                           'O=C(O)c1ccc([N+](=O)[O-])cc1',
                                           'O=C(O)c1ccccc1O', 'O=C(O)c1ccccc1C(=O)O'],
                                       ['Brc1ccccc1']), self.canonical([expected]))

    def test_tetrazole_carbon_substituent_is_retained(self):
        for number in (37, 38, 39, 40):
            reagent = 'Cc1nnn[nH]1' if number < 39 else 'Cc1nn[nH]n1'
            expected = 'CCn1nnnc1C' if number in (37, 39) else 'CCn1nnc(C)n1'
            with self.subTest(reaction=number):
                self.assertEqual(self.products(number, ['CCO'], [reagent]),
                                 self.canonical([expected]))

    def test_mitsunobu_inverts_alcohol_stereochemistry(self):
        for number in (37, 38, 39, 40):
            reagent = 'N1=NNC=N1' if number < 39 else 'N1N=NC=N1'
            ring = 'n1nnnc1' if number in (37, 39) else 'n1nncn1'
            with self.subTest(reaction=number):
                self.assertEqual(self.products(number, ['CC[C@H](O)C'], [reagent]),
                                 self.canonical(['CC[C@@H](' + ring + ')C']))


class NativeCompleteCatalogue(NativeReactionTestCase):
    def test_all_58_supplied_examples(self):
        examples = json.loads((REACTIONS.parent / 'examples.json').read_text())['examples']
        self.assertEqual([e['id'] for e in examples], list(range(1, 59)))
        self.assertEqual(len(list(REACTIONS.glob('*.textproto'))), 58)
        for case in examples:
            with self.subTest(id=case['id'], reaction=case['source_name']):
                sidechains = [case['sidechain']] if case['sidechain'] else []
                actual = self.products(case['id'], [case['scaffold']], sidechains)
                self.assertEqual(sorted(set(actual)), self.canonical(case['expected_products']))

    def test_scaffold_match_modes(self):
        mono = 'CCOCCO'
        both = 'CCOCCOCC'
        expected = {
            'each': [mono, mono],
            'do=0': [mono],
            'do=1': [mono],
            '1': [mono],
            '2': [both],
            'comb': [mono, both],
            'RMX': [],
            None: [both],
        }
        for mode, products in expected.items():
            with self.subTest(mode=mode):
                self.assertEqual(self.products(29, ['OCCO'], ['CCBr'], scaffold_mode=mode),
                                 self.canonical(products) if products else [])

    def test_external_sidechain_match_modes(self):
        first = 'CC(=O)NCC(N)C'
        second = 'CC(=O)NC(C)CN'
        self.assertEqual(self.products(47, ['CC(=O)O'], ['NCC(N)C'], sidechain_mode='all'),
                         self.canonical([first, second]))
        self.assertEqual(self.products(47, ['CC(=O)O'], ['NCC(N)C'], sidechain_mode='do=0'),
                         self.canonical([first]))

    def test_corrected_aromatic_oxadiazole(self):
        self.assertEqual(self.products(28, ['CC#N'], ['CC(=O)O']),
                         self.canonical(['Cc1noc(C)n1']))
        self.assertEqual(self.products(28, ['CCC#N'], ['O=C(O)c1ccccc1']),
                         self.canonical(['CCc1noc(-c2ccccc2)n1']))

    def test_internal_heck_requires_an_aliphatic_alkene(self):
        self.assertEqual(self.products(42, ['CC=C(C)c1ccccc1', 'Cc1ccccc1'], ['Brc1ccccc1']),
                         self.canonical(['CC(=C(C)c1ccccc1)c1ccccc1']))

    def test_nitro_substitutions_accept_standardised_neutral_forms(self):
        for number, scaffold, expected in (
            (55, 'O=[N+]([O-])c1ccccc1F', 'O=N(=O)c1ccccc1NC'),
            (56, 'O=[N+]([O-])c1ccc(F)cc1', 'O=N(=O)c1ccc(NC)cc1')):
            with self.subTest(id=number):
                self.assertEqual(self.products(number, [scaffold], ['CN'], extra_args=['-g', 'all']),
                                 self.canonical([expected]))

    def test_other_mitsunobu_reactions_invert_specified_chirality(self):
        cases = [
            (34, 'CC(=O)NC(=O)C', 'CC[C@@H](N(C(C)=O)C(C)=O)C'),
            (35, 'Oc1ccccc1', 'CC[C@@H](Oc1ccccc1)C'),
            (36, 'CNS(=O)(=O)C', 'CC[C@@H](N(C)S(=O)(=O)C)C'),
        ]
        for number, reagent, expected in cases:
            with self.subTest(id=number):
                self.assertEqual(self.products(number, ['CC[C@H](O)C'], [reagent]),
                                 self.canonical([expected]))

if __name__ == '__main__':
    unittest.main()
