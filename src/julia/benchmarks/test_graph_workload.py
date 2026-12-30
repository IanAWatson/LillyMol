#!/usr/bin/env python3
"""Independent graph fixtures and toolkit shortest-distance oracle checks."""
import importlib.util
from pathlib import Path
import unittest
import subprocess
import sys
import tempfile

spec = importlib.util.spec_from_file_location('graph_workload', Path(__file__).with_name('graph_workload.py'))
graph = importlib.util.module_from_spec(spec)
spec.loader.exec_module(graph)


class GraphWorkloads(unittest.TestCase):
    def test_graphs(self):
        cases = [
            ([], [], 0, 0),
            ([8], [[]], 0, 0),
            ([8, 7], [[], []], 0, 0),
            ([8, 6, 7], [[1], [0, 2], [1]], 2, 0),
            ([8, 6, 6, 6, 6, 7], [[1], [0, 2], [1, 3], [2, 4], [3, 5], [4]], 5, 1),
            ([7]*6, [[(i-1)%6, (i+1)%6] for i in range(6)], 3, 6),
            ([6]*4, [[1, 2, 3], [0], [0], [0]], 0, 0),
        ]
        for numbers, adjacency, distance, paths in cases:
            self.assertEqual(graph.separation(numbers, adjacency.__getitem__), distance)
            self.assertEqual(graph.paths(numbers, adjacency.__getitem__), paths)
        triangle = [[1, 2], [0, 2], [0, 1]]
        self.assertEqual(graph.paths([6]*3, triangle.__getitem__, 2), 3)
        self.assertEqual(graph.paths([6]*3, triangle.__getitem__, 3), 0)

    def test_cli_retains_explicit_hydrogens(self):
        directory = Path(__file__).parent
        with tempfile.TemporaryDirectory() as temp:
            outputs = []
            for backend in ('lillymol', 'rdkit'):
                output = Path(temp) / backend
                subprocess.run([sys.executable, str(directory / 'graph_workload.py'),
                                str(directory / 'connection_examples.smi'),
                                '--backend', backend, '--repeats', '1', '--values', str(output)],
                               check=True, capture_output=True, text=True, timeout=60)
                outputs.append(output.read_text())
            self.assertEqual(outputs[0], outputs[1])
            self.assertEqual(outputs[0].splitlines()[3], '2,14')

    def test_distance_oracle(self):
        from rdkit import Chem
        import lillymol
        for smiles in ('OCCN', 'N1CCOCC1', 'OCC.O', 'CC', 'NCC(CO)CN', '[H]OCCN'):
            molecule = Chem.MolFromSmiles(smiles)
            numbers = [a.GetAtomicNum() for a in molecule.GetAtoms()]
            adjacency = [[a.GetIdx() for a in atom.GetNeighbors()] for atom in molecule.GetAtoms()]
            distances = Chem.GetDistanceMatrix(molecule)
            expected = max((int(distances[i,j]) for i,z in enumerate(numbers) for j,w in enumerate(numbers)
                            if z not in (1,6) and w not in (1,6) and distances[i,j] < 1e6), default=0)
            self.assertEqual(graph.separation(numbers, adjacency.__getitem__), expected)
            native = lillymol.MolFromSmiles(smiles)
            z = [native.atomic_number(i) for i in range(native.natoms())]
            self.assertEqual(graph.separation(z, native.connections), expected)


if __name__ == '__main__':
    unittest.main()
