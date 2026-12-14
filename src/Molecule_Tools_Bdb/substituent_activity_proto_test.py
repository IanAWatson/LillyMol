"""Exercise exported analysis messages using Bazel-built protobuf bindings."""
import csv
import gzip
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from google.protobuf import text_format
from Molecule_Tools_Bdb import substituent_activity_pb2 as pb

EXE = Path(sys.argv[1]).resolve()
BUILDER = Path(sys.argv[2]).resolve()
del sys.argv[1:3]


class TestAnalysisProto(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp = tempfile.TemporaryDirectory()
        cls.work = Path(cls.temp.name)
        (cls.work / 'm.smi').write_text('CCC propane\nCCO ethanol\nCCN ethylamine\nCC ethane\n')
        (cls.work / 'activity').write_text(
            'Id activity\npropane 1.234567\nethanol 3.456789\n'
            'ethylamine 5.678912\nethane -0.000001\n')
        cls.invoke(BUILDER, ['-B', '-d', 'fragments.bdb', '-R', '2', '-w', '1', '-M', '2',
                            '-g', 'all', '-A', 'D', '-Y', 'dbproto',
                            '-Y', 'bit2smt=context.bdb', 'm.smi'])
        cls.base = ['-c', '-d', 'fragments.bdb', '-R', '1', '-X', 'activity',
                    '-g', 'all', '-A', 'D', '-Y', 'bit2smt=context.bdb', '-M', '2']

    @classmethod
    def tearDownClass(cls):
        cls.temp.cleanup()

    @classmethod
    def invoke(cls, exe, args, success=True):
        result = subprocess.run([str(exe), *args], cwd=cls.work, text=True,
                                capture_output=True, timeout=60)
        if (result.returncode == 0) != success or result.returncode < 0:
            raise AssertionError((args, result.returncode, result.stdout, result.stderr))
        return result

    def export(self, *args):
        return self.invoke(EXE, [*self.base, *args, 'm.smi'])

    def read(self, name='analysis.pb'):
        return pb.Analysis.FromString((self.work / name).read_bytes())

    def test_binary_text_and_tables_agree(self):
        self.export('-B', 'analysis.pb', '-T', 'analysis.textproto', '-S', 'summary.tsv',
                    '-O', 'observations.tsv', '-e', 'CHEMBL233_Ki', '-Y', 'units=log10(Ki)')
        analysis = self.read()
        text = text_format.Parse((self.work / 'analysis.textproto').read_text(), pb.Analysis())
        self.assertEqual(analysis, text)
        self.assertEqual(analysis.format_version, 1)
        config = analysis.configuration
        self.assertEqual(config.radius, 1)
        self.assertEqual(config.atom_typing, 'UST:AFUY')
        self.assertEqual(list(config.standardisation), ['all'])
        self.assertEqual(list(config.aromaticity), ['D'])
        self.assertTrue(config.remove_chirality)
        self.assertTrue(config.largest_fragment)
        self.assertTrue(config.discard_directional_bonds)
        self.assertTrue(config.single_bond_substitutions_only)
        self.assertEqual(config.attachment_isotope, 1)
        self.assertEqual(config.max_added_fragment_atoms, 2)
        self.assertEqual(config.min_donor_examples, 1)
        self.assertEqual(config.max_generated_per_molecule, 10000)
        self.assertEqual(config.endpoint, 'CHEMBL233_Ki')
        self.assertEqual(config.units, 'log10(Ki)')
        self.assertEqual(config.fingerprint_algorithm, 'substituent_identification.ec.v1')
        provenance = analysis.provenance
        self.assertEqual(list(provenance.molecule_file), ['m.smi'])
        self.assertEqual(list(provenance.fragment_database), ['fragments.bdb'])
        self.assertEqual(provenance.activity_file, 'activity')
        self.assertEqual(provenance.context_database, 'context.bdb')
        self.assertGreater(provenance.generated_candidates, 0)
        self.assertEqual(provenance.observations, 6)
        self.assertFalse(provenance.capped_molecule)
        self.assertEqual(len(analysis.molecule), 4)
        self.assertEqual(len(analysis.transformation), 6)
        self.assertEqual(analysis.molecule[0].activity, 1.234567)
        self.assertAlmostEqual(analysis.molecule[3].activity, -0.000001, delta=1e-20)
        for molecule in analysis.molecule:
            self.assertTrue(molecule.id)
            self.assertTrue(molecule.smiles)
        with (self.work / 'summary.tsv').open() as source:
            rows = list(csv.DictReader(source, delimiter='\t'))
        for record, row in zip(analysis.transformation, rows):
            self.assertEqual(record.from_fragment, row['from_fragment'])
            self.assertEqual(record.to_fragment, row['to_fragment'])
            self.assertEqual(record.context_bit, int(row['bit']))
            self.assertEqual(record.context_smarts, row['context_smarts'])
            self.assertEqual(record.statistics.npairs, 1)
            self.assertEqual(record.statistics.nmolecules, 2)
            self.assertFalse(record.statistics.HasField('sd'))
            self.assertEqual(row['sd'], 'NA')
            obs, = record.observation
            self.assertTrue(obs.HasField('from_molecule'))
            self.assertTrue(obs.HasField('to_molecule'))
            start, end = analysis.molecule[obs.from_molecule], analysis.molecule[obs.to_molecule]
            self.assertEqual(obs.delta, end.activity - start.activity)
            self.assertEqual(record.statistics.mean, obs.delta)
            self.assertLessEqual(abs(float(row['mean']) - obs.delta), .0005)
            self.assertEqual(record.statistics.positive + record.statistics.negative +
                             record.statistics.zero, record.statistics.npairs)
        # A zero-based index of zero must survive serialization with field presence.
        self.assertTrue(any(o.from_molecule == 0 or o.to_molecule == 0
                            for t in analysis.transformation for o in t.observation))

    def test_proto_only_and_header_endpoint(self):
        result = self.export('-B', 'only.pb')
        self.assertEqual(result.stdout, '')
        self.assertEqual(self.read('only.pb').configuration.endpoint, 'activity')
        result = self.export('-T', '-')
        self.assertEqual(text_format.Parse(result.stdout, pb.Analysis()), self.read('only.pb'))
        self.invoke(EXE, [*[a for a in self.base if a != '-c'],
                          '-B', 'chiral.pb', 'm.smi'])
        self.assertTrue(self.read('chiral.pb').configuration.HasField('remove_chirality'))
        self.assertFalse(self.read('chiral.pb').configuration.remove_chirality)

    def test_cap_and_zero_effects(self):
        self.export('-B', 'cap.pb', '-Y', 'maxgen=1')
        analysis = self.read('cap.pb')
        self.assertEqual(analysis.configuration.max_generated_per_molecule, 1)
        self.assertGreater(len(analysis.provenance.capped_molecule), 0)
        self.assertLessEqual(analysis.provenance.generated_candidates, len(analysis.molecule))
        self.assertTrue(all(i < len(analysis.molecule)
                            for i in analysis.provenance.capped_molecule))
        (self.work / 'zero.activity').write_text(
            'Id endpoint\npropane 1\nethanol 1\nethylamine 1\nethane 1\n')
        args = list(self.base)
        args[args.index('-X') + 1] = 'zero.activity'
        self.invoke(EXE, [*args, '-B', 'zero.pb', 'm.smi'])
        for group in self.read('zero.pb').transformation:
            self.assertEqual(group.statistics.zero, group.statistics.npairs)
            self.assertEqual(group.statistics.positive, 0)
            self.assertEqual(group.statistics.negative, 0)
            self.assertEqual(group.statistics.fraction_positive, 0)
            for observation in group.observation:
                self.assertTrue(observation.HasField('delta'))
                self.assertEqual(observation.delta, 0)

    def test_nontrivial_statistics(self):
        (self.work / 'series.smi').write_text('CCCCl a\nCCCBr b\nFCCCl c\nFCCBr d\n')
        (self.work / 'series.activity').write_text('Id endpoint\na 1\nb 3\nc 2\nd 8\n')
        self.invoke(BUILDER, ['-B', '-d', 'series.bdb', '-R', '2', '-w', '1', '-M', '2',
                             '-Y', 'dbproto', '-Y', 'bit2smt=series_context.bdb', 'series.smi'])
        self.invoke(EXE, ['-c', '-d', 'series.bdb', '-R', '1', '-X', 'series.activity',
                          '-Y', 'bit2smt=series_context.bdb', '-B', 'series.pb', 'series.smi'])
        group = next(t for t in self.read('series.pb').transformation
                     if t.from_fragment == '[1BrH]' and t.to_fragment == '[1ClH]')
        self.assertEqual(group.statistics.npairs, 2)
        self.assertEqual(group.statistics.nmolecules, 4)
        self.assertEqual(group.statistics.mean, -4)
        self.assertAlmostEqual(group.statistics.sd, math.sqrt(8), places=14)
        self.assertEqual(group.statistics.q25, -5)
        self.assertEqual(group.statistics.q75, -3)
        self.assertEqual(group.statistics.negative, 2)
        self.assertEqual({o.delta for o in group.observation}, {-2, -6})

    def test_large_and_compressed_exports(self):
        # Cross the output buffer boundary; binary data includes zero bytes.
        units = 'x' * 70000
        self.export('-B', 'large.pb', '-T', 'large.textproto', '-Y', 'units=' + units)
        analysis = self.read('large.pb')
        self.assertGreater((self.work / 'large.pb').stat().st_size, 32768)
        self.assertEqual(analysis.configuration.units, units)
        self.assertEqual(text_format.Parse((self.work / 'large.textproto').read_text(),
                                           pb.Analysis()), analysis)
        self.export('-B', 'compressed.pb.gz', '-Y', 'units=' + units)
        self.assertEqual(pb.Analysis.FromString(gzip.decompress(
            (self.work / 'compressed.pb.gz').read_bytes())), analysis)

    def test_output_protection_and_empty_evidence(self):
        before = (self.work / 'm.smi').read_bytes()
        self.invoke(EXE, [*self.base, '-B', 'm.smi', 'm.smi'], success=False)
        self.assertEqual(before, (self.work / 'm.smi').read_bytes())
        self.invoke(EXE, [*self.base, '-B', '-', '-T', '-', 'm.smi'], success=False)
        self.invoke(EXE, [*self.base, '-B', 'same', '-S', 'same', 'm.smi'], success=False)
        self.export('-B', 'empty.pb', '-u', '999')
        analysis = self.read('empty.pb')
        self.assertEqual(len(analysis.molecule), 4)
        self.assertEqual(len(analysis.transformation), 0)
        self.assertEqual(analysis.provenance.observations, 0)


if __name__ == '__main__':
    unittest.main()
