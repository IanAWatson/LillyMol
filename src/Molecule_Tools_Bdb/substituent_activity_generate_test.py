"""One-change generation from real exported local-context evidence."""
import copy
import csv
import gzip
import io
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from google.protobuf import text_format
from Molecule_Tools_Bdb import substituent_activity_pb2 as pb

GENERATOR, ANALYSER, BUILDER = [Path(p).resolve() for p in sys.argv[1:4]]
del sys.argv[1:4]


class TestGenerate(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp = tempfile.TemporaryDirectory()
        cls.work = Path(cls.temp.name)
        (cls.work / 'measured.smi').write_text('CCC propane\nCCO ethanol\nCCN ethylamine\nCC ethane\n')
        (cls.work / 'activity').write_text('Id endpoint\npropane 1\nethanol 3\nethylamine 5\nethane 0\n')
        cls.invoke(BUILDER, ['-B', '-d', 'fragments.bdb', '-R', '2', '-w', '1', '-M', '2',
                            '-g', 'all', '-Y', 'dbproto', '-Y', 'bit2smt=context.bdb', 'measured.smi'])
        cls.invoke(ANALYSER, ['-c', '-d', 'fragments.bdb', '-R', '1', '-X', 'activity',
                             '-g', 'all', '-Y', 'bit2smt=context.bdb', '-M', '2',
                             '-B', 'analysis.pb', 'measured.smi'])
        cls.analysis = pb.Analysis.FromString((cls.work / 'analysis.pb').read_bytes())
        cls.measured = {m.id: m.smiles for m in cls.analysis.molecule}
        # Real multi-pair evidence with two different explanations for a product.
        (cls.work / 'series.smi').write_text('CCCCl a\nCCCBr b\nFCCCl c\nFCCBr d\n')
        (cls.work / 'series.activity').write_text('Id endpoint\na 1\nb 3\nc 2\nd 8\n')
        cls.invoke(BUILDER, ['-B', '-d', 'series.bdb', '-R', '2', '-w', '1', '-M', '2',
                            '-Y', 'dbproto', '-Y', 'bit2smt=series_context.bdb', 'series.smi'])
        cls.invoke(ANALYSER, ['-c', '-d', 'series.bdb', '-R', '1', '-X', 'series.activity',
                             '-Y', 'bit2smt=series_context.bdb', '-B', 'series.pb', 'series.smi'])
        cls.series = pb.Analysis.FromString((cls.work / 'series.pb').read_bytes())
        cls.halogen = copy.deepcopy(cls.series)
        del cls.halogen.transformation[:]
        for t in cls.series.transformation:
            if 'Br' in t.from_fragment and 'Cl' in t.to_fragment:
                cls.halogen.transformation.add().CopyFrom(t)
        (cls.work / 'halogen.pb').write_bytes(cls.halogen.SerializeToString())

    @classmethod
    def tearDownClass(cls):
        cls.temp.cleanup()

    @classmethod
    def invoke(cls, tool, args, success=True, input=None):
        result = subprocess.run([str(tool), *args], input=input, cwd=cls.work,
                                capture_output=True, text=True, timeout=60)
        if result.returncode < 0 or (result.returncode == 0) != success:
            raise AssertionError((args, result.returncode, result.stdout, result.stderr))
        return result

    def generate(self, smiles, direction='increase', extra=(), evidence='analysis.pb', success=True):
        (self.work / 'parent.smi').write_text(smiles + '\n')
        args = ['-B', evidence, '-D', direction, '-u', '1', '-O', 'explanations.tsv']
        for flag, value in zip(extra[::2], extra[1::2]):
            if flag in args:
                args[args.index(flag) + 1] = value
            else:
                args.extend([flag, value])
        return self.invoke(GENERATOR, [*args, 'parent.smi'], success)

    def products(self, result):
        return {line.split()[0] for line in result.stdout.splitlines()}

    def explanations(self):
        with (self.work / 'explanations.tsv').open() as source:
            return list(csv.DictReader(source, delimiter='\t'))

    def test_forward_reverse_and_single_change(self):
        result = self.generate('CC parent')
        self.assertEqual(self.products(result), {self.measured[k] for k in ['propane', 'ethanol', 'ethylamine']})
        self.assertEqual(len(result.stdout.splitlines()), 3)  # symmetry does not inflate products
        for row in self.explanations():
            self.assertGreater(float(row['observed_mean_delta']), 0)
            self.assertEqual(row['fraction_requested_direction'], '1.000')
        # Includes deletion to implicit hydrogen, which the donor DB API lacks.
        result = self.generate('CCN parent', direction='decrease')
        self.assertEqual(self.products(result), {self.measured[k] for k in ['ethane', 'propane', 'ethanol']})
        self.assertTrue(any(r['to_fragment'] == 'H' for r in self.explanations()))
        self.assertTrue(all(float(r['observed_mean_delta']) < 0 for r in self.explanations()))
        self.assertTrue(all(r['fraction_requested_direction'] == '1.000' for r in self.explanations()))
        # Different parents are never chained through an earlier generated product.
        result = self.generate('CC parent', extra=['-m', '4', '-f', '1'])
        self.assertEqual(self.products(result), {self.measured['ethylamine']})

    def test_support_direction_and_limits(self):
        result = self.generate('CC parent', extra=['-u', '2'])
        self.assertFalse(result.stdout)
        result = self.generate('CC parent', extra=['-m', '99'])
        self.assertFalse(result.stdout)
        result = self.generate('CC parent', extra=['-n', '1'])
        self.assertEqual(len(result.stdout.splitlines()), 1)
        self.assertIn('Product limit', result.stderr)
        # Default support of three excludes the one-pair toy evidence.
        self.assertFalse(self.invoke(GENERATOR, ['-B', 'analysis.pb', '-D', 'increase', 'parent.smi']).stdout)

    def test_multiple_explanations_and_departing_fragment(self):
        result = self.generate('CCCCl parent', evidence='halogen.pb')
        expected = next(m.smiles for m in self.series.molecule if m.id == 'b')
        self.assertEqual(self.products(result), {expected})
        self.assertEqual(len(result.stdout.splitlines()), 1)
        self.assertEqual(len(self.explanations()), 2)
        self.assertIn('explanations=2', result.stdout)
        capped = self.generate('CCCCl parent', evidence='halogen.pb', extra=['-n', '1'])
        self.assertEqual(capped.stdout, result.stdout)
        self.assertEqual(len(self.explanations()), 2)
        # Same carbon context, but F is not the departing Cl fragment.
        self.assertFalse(self.generate('CCCF parent', evidence='halogen.pb').stdout)
        # Right departing fragment, wrong aromatic context.
        self.assertFalse(self.generate('Clc1ccccc1 parent', evidence='halogen.pb').stdout)

    def test_binary_text_gzip_and_preprocessing(self):
        (self.work / 'analysis.textproto').write_text(text_format.MessageToString(self.analysis))
        (self.work / 'analysis.pb.gz').write_bytes(gzip.compress(self.analysis.SerializeToString()))
        expected = self.generate('CC parent').stdout
        self.assertEqual(self.generate('CC parent', evidence='analysis.pb.gz').stdout, expected)
        no_smarts = copy.deepcopy(self.analysis)
        for record in no_smarts.transformation:
            record.ClearField('context_smarts')
        (self.work / 'no_smarts.pb').write_bytes(no_smarts.SerializeToString())
        self.assertEqual(self.generate('CC parent', evidence='no_smarts.pb').stdout, expected)
        text = self.invoke(GENERATOR, ['-T', 'analysis.textproto', '-D', 'increase', '-u', '1', 'parent.smi'])
        self.assertEqual(text.stdout, expected)
        # Largest-fragment selection comes from the saved configuration.
        self.assertEqual(self.generate('CC.[Na+] parent').stdout, expected)
        self.generate('[13CH3]C parent', success=False)
        isotope = copy.deepcopy(self.analysis)
        isotope.configuration.standardisation.append('isotope')
        (self.work / 'isotope.pb').write_bytes(isotope.SerializeToString())
        self.assertEqual(self.generate('[13CH3]C parent', evidence='isotope.pb').stdout, expected)
        stereo = copy.deepcopy(self.analysis)
        stereo.configuration.remove_chirality = False
        (self.work / 'stereo.pb').write_bytes(stereo.SerializeToString())
        preserved = self.generate('CC[C@H](F)Cl parent', evidence='stereo.pb')
        self.assertTrue(preserved.stdout)
        self.assertTrue(all('@' in smi for smi in self.products(preserved)))
        removed = self.generate('CC[C@H](F)Cl parent')
        self.assertTrue(removed.stdout)
        self.assertTrue(all('@' not in smi for smi in self.products(removed)))

    def test_zero_effects_and_fraction_direction(self):
        # Use real endpoints with zero, positive and negative effects in one group.
        mixed = copy.deepcopy(self.halogen)
        del mixed.transformation[:]
        record = next(t for t in self.halogen.transformation if t.from_fragment == '[1BrH]')
        mixed.transformation.add().CopyFrom(record)
        group = mixed.transformation[0]
        # Keep one pair at -2, make the second pair exactly zero; all associated
        # measured values and statistics are updated consistently.
        first, second = group.observation
        mixed.molecule[second.to_molecule].activity = mixed.molecule[second.from_molecule].activity
        second.delta = 0
        group.statistics.mean = group.statistics.median = -1
        group.statistics.sd = 2 ** .5
        group.statistics.min = -2
        group.statistics.max = 0
        group.statistics.q25 = -1.5
        group.statistics.q75 = -0.5
        group.statistics.negative = 1
        group.statistics.zero = 1
        group.statistics.positive = 0
        group.statistics.fraction_positive = 0
        (self.work / 'mixed.pb').write_bytes(mixed.SerializeToString())
        result = self.generate('CCCCl parent', evidence='mixed.pb', extra=['-f', '0.5'])
        self.assertTrue(result.stdout)
        self.assertEqual(self.explanations()[0]['fraction_requested_direction'], '0.500')
        self.assertFalse(self.generate('CCCCl parent', evidence='mixed.pb', extra=['-f', '0.51']).stdout)
        all_zero = copy.deepcopy(mixed)
        for obs in all_zero.transformation[0].observation:
            all_zero.molecule[obs.to_molecule].activity = all_zero.molecule[obs.from_molecule].activity
            obs.delta = 0
        stats = all_zero.transformation[0].statistics
        stats.mean = stats.median = stats.sd = stats.fraction_positive = 0
        stats.min = stats.max = stats.q25 = stats.q75 = 0
        stats.negative = 0
        stats.zero = 2
        (self.work / 'zero.pb').write_bytes(all_zero.SerializeToString())
        self.assertFalse(self.generate('CCCCl parent', evidence='zero.pb', extra=['-f', '0']).stdout)

    def test_errors_and_output_protection(self):
        for extra in [['-f', '1.1'], ['-n', '0'], ['-m', '-1'], ['-u', '0'], ['-D', 'sideways']]:
            # D and numeric limits are intentionally single values: replace rather than repeat.
            if extra[0] == '-D':
                (self.work / 'parent.smi').write_text('CC parent\n')
                self.invoke(GENERATOR, ['-B', 'analysis.pb', '-D', 'sideways', 'parent.smi'], False)
            else:
                self.generate('CC parent', extra=extra, success=False)
        self.generate('CC parent', extra=['-O', '-'], success=False)
        self.generate('CC parent', extra=['-S', 'parent.smi'], success=False)
        before = (self.work / 'analysis.pb').read_bytes()
        self.generate('CC parent', extra=['-S', 'analysis.pb'], success=False)
        self.assertEqual(before, (self.work / 'analysis.pb').read_bytes())
        for field, value in [('format_version', 99), ('format_version', 0)]:
            bad = copy.deepcopy(self.analysis)
            setattr(bad, field, value)
            (self.work / 'bad.pb').write_bytes(bad.SerializeToString())
            self.generate('CC parent', evidence='bad.pb', success=False)
        bad = copy.deepcopy(self.analysis)
        bad.configuration.standardisation.append('not-a-standardisation')
        (self.work / 'bad.pb').write_bytes(bad.SerializeToString())
        self.generate('CC parent', evidence='bad.pb', success=False)
        bad = copy.deepcopy(self.analysis)
        bad.configuration.fingerprint_algorithm = 'unsupported'
        (self.work / 'bad.pb').write_bytes(bad.SerializeToString())
        self.generate('CC parent', evidence='bad.pb', success=False)
        bad = copy.deepcopy(self.analysis)
        bad.transformation[0].statistics.positive += 1
        (self.work / 'bad.pb').write_bytes(bad.SerializeToString())
        self.generate('CC parent', evidence='bad.pb', success=False)
        bad = copy.deepcopy(self.analysis)
        bad.transformation[0].observation[0].from_molecule = 9999
        (self.work / 'bad.pb').write_bytes(bad.SerializeToString())
        self.generate('CC parent', evidence='bad.pb', success=False)
        (self.work / 'bad.pb').write_bytes(b'invalid proto')
        self.generate('CC parent', evidence='bad.pb', success=False)


if __name__ == '__main__':
    unittest.main()
