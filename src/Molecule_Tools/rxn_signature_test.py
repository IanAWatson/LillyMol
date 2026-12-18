"""Check that requesting other radii cannot change a reaction signature."""
import pathlib
import subprocess
import sys
import tempfile
import unittest

EXE = str(pathlib.Path(sys.argv.pop(1)).resolve())


class RadiusIndependence(unittest.TestCase):
    def test_each_radius_matches_its_standalone_signature(self):
        with tempfile.TemporaryDirectory() as directory:
            source = pathlib.Path(directory) / 'reactions.rsmi'
            source.write_text(
                '[CH3:1][CH2:2][OH:3]>>[CH3:1][CH:2]=[O:3] oxidation\n'
                '[CH3:1][Br:2]+[NH2:3][CH3:4]>>[CH3:1][NH:3][CH3:4] substitution\n')
            for side in ('l', 'r', 'b'):
                def signatures(radii):
                    result = subprocess.run([EXE, '-a', '-O', side, '-r', radii, str(source)],
                                            capture_output=True, text=True, timeout=30)
                    self.assertEqual(result.returncode, 0, result.stderr)
                    lines = result.stdout.splitlines()
                    self.assertEqual(len(lines), 2, result.stderr)
                    return [line.split()[3:] for line in lines]

                with self.subTest(side=side):
                    together = signatures('0,1,2')
                    for radius in range(3):
                        alone = signatures(str(radius))
                        for row, standalone in zip(together, alone):
                            self.assertEqual(row[radius], standalone[0])

    def test_invalid_mapping_fails_or_is_recorded_without_crashing(self):
        cases = (
            '[CH3:1][OH:2]>>[CH2:3]=[O:4] no_common',
            'CO>>C=O unmapped',
            '[CH3:1][OH:1]>>[CH2:1]=[O:2] duplicate',
        )
        with tempfile.TemporaryDirectory() as directory:
            source = pathlib.Path(directory) / 'invalid.rsmi'
            rejected = pathlib.Path(directory) / 'rejected.rsmi'
            for reaction in cases:
                source.write_text(reaction + '\n')
                for side in ('l', 'r', 'b'):
                    with self.subTest(reaction=reaction, side=side):
                        args = [EXE, '-a', '-O', side, '-r', '1']
                        result = subprocess.run(args + [str(source)], capture_output=True,
                                                text=True, timeout=30)
                        self.assertGreater(result.returncode, 0, result.stderr)
                        self.assertEqual(result.stdout, '')
                        result = subprocess.run(args + ['-F', str(rejected), str(source)],
                                                capture_output=True, text=True, timeout=30)
                        self.assertEqual(result.returncode, 0, result.stderr)
                        self.assertEqual(result.stdout, '')
                        self.assertEqual(rejected.read_text().strip(), reaction)


if __name__ == '__main__':
    unittest.main()
