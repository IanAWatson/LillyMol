"""Exercise mol2SAFE libraries with multiple cut bonds on the same atom."""
import pathlib
import subprocess
import sys
import tempfile
import unittest

PRODUCER = str(pathlib.Path(sys.argv.pop(1)).resolve())
GENERATOR = str(pathlib.Path(sys.argv.pop(1)).resolve())


class AttachmentCounts(unittest.TestCase):
    def test_generated_library_swaps_two_connection_single_atoms(self):
        with tempfile.TemporaryDirectory() as directory:
            root = pathlib.Path(directory)
            molecules = root / 'molecules.smi'
            library = root / 'library.textproto'
            source = root / 'source.smi'
            molecules.write_text('COC ether\nCNC amine\n')
            made = subprocess.run([PRODUCER, '-I', '7', '-S', str(library),
                                   str(molecules)], capture_output=True, text=True, timeout=10)
            self.assertEqual(made.returncode, 0, made.stderr)
            source.write_text(made.stdout.splitlines()[0] + '\n')
            for mode, count in (('e', '0'), ('n', '100')):
                result = subprocess.run(
                    [GENERATOR, '-j', '7', '-I', '-' + mode, count,
                     '-Y', 'SMARTS:[O]', '-L', str(library), str(source)],
                    capture_output=True, text=True, timeout=10)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual({line.split()[0] for line in result.stdout.splitlines()},
                                 {'COC', 'CNC'}, result.stdout)
            source.write_text(made.stdout)
            result = subprocess.run(
                [GENERATOR, '-j', '7', '-I', '-b', '100', '-Y', 'SMARTS:[N,O]',
                 str(source)], capture_output=True, text=True, timeout=10)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual({line.split()[0] for line in result.stdout.splitlines()},
                             {'COC', 'CNC'}, result.stdout)
            source.write_text(made.stdout.splitlines()[0] + '\n')
            # Attachment distance zero permits the swap with an exact distance limit.
            config = root / 'config.textproto'
            config.write_text('max_distance_difference: 0\n')
            result = subprocess.run(
                [GENERATOR, '-j', '7', '-e', '0', '-s', '-Y', 'SMARTS:[O]',
                 '-C', str(config), '-L', str(library), str(source)],
                capture_output=True, text=True, timeout=10)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(len(result.stdout.splitlines()), 2, result.stdout)
            amine = next(line for line in result.stdout.splitlines() if ' amine.' in line)
            self.assertIn('[7NH]%11%10', amine)


if __name__ == '__main__':
    unittest.main()
