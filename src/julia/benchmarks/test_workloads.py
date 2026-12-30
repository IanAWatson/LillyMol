#!/usr/bin/env python3
"""Focused chemistry/oracle tests for the host-language benchmark kernels."""
import contextlib
import io
import importlib.util
import unittest
from pathlib import Path

import lillymol
def load_local(name):
    spec = importlib.util.spec_from_file_location(name, Path(__file__).with_name(name + ".py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


workload = load_local("property_workload")
report = load_local("report_workloads")
try:
    from rdkit import Chem
except ImportError:
    Chem = None


class ConnectionWorkloads(unittest.TestCase):
    def test_lillymol_definitions(self):
        molecules = lillymol.slurp(str(Path(__file__).with_name("connection_examples.smi")))
        self.assertEqual(len(molecules), 21)
        acid = workload.acid_lillymol_kernel(lillymol.BondType.SINGLE_BOND, lillymol.BondType.DOUBLE_BOND)
        for i, molecule in enumerate(molecules):
            with self.subTest(molecule=i):
                self.assertEqual(acid(molecule), i < 5)
                self.assertEqual(workload.lipinski_lillymol(molecule),
                                 (molecule.lipinski_num_h_donors(), molecule.lipinski_num_h_acceptors()))
        self.assertEqual(workload.lipinski_lillymol(lillymol.Molecule()), (0, 0))

    @unittest.skipIf(Chem is None, "RDKit is optional")
    def test_rdkit_matches_graph_definitions(self):
        acid = workload.acid_rdkit_kernel(Chem.BondType.SINGLE, Chem.BondType.DOUBLE)
        for i, line in enumerate(Path(__file__).with_name("connection_examples.smi").read_text().splitlines()):
            smiles = line.split()[0]
            molecule = Chem.MolFromSmiles(smiles)
            native = lillymol.MolFromSmiles(smiles)
            with self.subTest(molecule=i):
                self.assertIsNotNone(molecule)
                self.assertEqual(acid(molecule), i < 5)
                self.assertEqual(workload.lipinski_rdkit(molecule), workload.lipinski_lillymol(native))

    @unittest.skipIf(Chem is None, "RDKit is optional")
    def test_rdkit_explicit_hydrogen_nodes(self):
        parameters = Chem.SmilesParserParams()
        parameters.removeHs = False
        acid = workload.acid_rdkit_kernel(Chem.BondType.SINGLE, Chem.BondType.DOUBLE)
        molecule = Chem.MolFromSmiles("[H]OC(=O)c1ccccc1", parameters)
        self.assertTrue(acid(molecule))
        self.assertEqual(workload.lipinski_rdkit(molecule), (1, 2))
        ammonia = Chem.MolFromSmiles("[H]N([H])[H]", parameters)
        self.assertEqual(workload.lipinski_rdkit(ammonia), (3, 1))

    def test_native_reference_does_not_set_ratio_baseline(self):
        rows = [dict(backend="A",workload="lipinski",kernel="scalar",median=2.,molecules=21),
                dict(backend="B",workload="lipinski",kernel="scalar",median=4.,molecules=21),
                dict(backend="C",workload="lipinski",kernel="native",median=100.,molecules=21)]
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            report.render(rows)
        self.assertIn("| A scalar | 2.000000 | 2.00× |", output.getvalue())
        self.assertIn("| B scalar | 4.000000 | 1.00× |", output.getvalue())
        self.assertIn("excluded from interface ratios", output.getvalue())


if __name__ == "__main__":
    unittest.main()
