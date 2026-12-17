#!/usr/bin/env python3
"""Small chemical controls, including known limitations of the published queries."""
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

TSUB = Path(sys.argv.pop(1)).resolve()
HOME = Path(__file__).resolve().parents[3]
QUERIES = HOME / 'data/queries/kalgutkar/queries.smt'
PROBES = Path(__file__).resolve().parent / 'queries/in/probes.smi'
# A positive and a negative for every alert, chosen from chemically simple probes.
CONTROLS = {
    1: ('aniline', 'ethylamine'), 2: ('dimethylhydrazine', 'trisubstituted_hydrazine'),
    3: ('nitrobenzene', 'aniline'), 4: ('dibenzazepine', 'aniline'),
    5: ('benzylamine', 'ethylamine'), 6: ('ynamine', 'propargylamine'),
    7: ('cyclopropylamine', 'ethylamine'), 8: ('mptp', 'arylpiperidinol'),
    9: ('arylpiperidinol', 'mptp'), 10: ('methylformamide', 'dimethylformamide'),
    11: ('dimethylhydantoin', 'dimethylthiourea'),
    12: ('thioacetamide', 'thiourea'), 13: ('thiourea', 'thioacetamide'),
    14: ('sulfonylurea', 'dimethylthiourea'), 15: ('thiol', 'disulfide'),
    16: ('disulfide', 'thiol'), 17: ('catechol', 'resorcinol'),
    18: ('paraquinone', 'hydroquinone'), 19: ('ortho_cresol', 'meta_cresol'),
    20: ('quinone_methide', 'paraquinone'),
    21: ('hydroxymethylenedioxy', 'methylenedioxy'),
    22: ('ethylindole', 'methyleneindoline'), 23: ('furan', 'thiophene'),
    24: ('thiophene', 'furan'), 25: ('thiazole', 'thiophene'),
    26: ('thiazolidinedione', 'dimethylhydantoin'), 27: ('benzene', 'aniline'),
    28: ('bromobenzene', 'bromophenol'),
    29: ('para_chloropyridine', 'meta_chloropyridine'),
    30: ('pyridyl_sulfate', 'meta_chloropyridine'),
    31: ('terminal_alkyne', 'ethylamine'), 32: ('enone', 'ethanol'),
    33: ('chloroethane', 'trifluoroethane'), 34: ('acetic_acid', 'ethanol'),
    35: ('fluoroethyl_ether', 'ethanol'),
}


class AlertTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory(prefix='kalgutkar controls ')
        cls.addClassCleanup(cls.tmp.cleanup)
        cls.path = Path(cls.tmp.name)
        result = subprocess.run([str(TSUB.parent / 'fileconv'), '-g', 'all', '-S',
                                 str(cls.path / 'probes'), str(PROBES)],
                                capture_output=True, text=True, timeout=60)
        if result.returncode:
            raise RuntimeError(result.stderr)
        cls.target = cls.path / 'probes.smi'
        cls.explicit = cls.search(True)
        cls.implicit = cls.search(False)

    @classmethod
    def search(cls, explicit):
        command = [str(TSUB), '-q', f'S:{QUERIES}', '-a', '-x', '1']
        if explicit:
            command += ['-M', 'imp2exp']
        result = subprocess.run(command + [str(cls.target)], capture_output=True,
                                text=True, timeout=60)
        if result.returncode:
            raise RuntimeError(result.stderr)
        lines = result.stdout.splitlines()
        if len(lines[0].split()) != 36 or len(lines) != 69:
            raise RuntimeError('Missing queries or probe records')
        return {fields[0]: [int(x) > 0 for x in fields[1:]]
                for fields in (line.split() for line in lines[1:])}

    def test_all_alerts_have_a_positive_and_negative_control(self):
        for alert, (positive, negative) in CONTROLS.items():
            with self.subTest(alert=alert):
                self.assertTrue(self.explicit[positive][alert - 1], positive)
                self.assertFalse(self.explicit[negative][alert - 1], negative)

    def test_explicit_hydrogens_are_required(self):
        for alert, positive in ((1, 'aniline'), (5, 'benzylamine'), (8, 'mptp'),
                                (9, 'arylpiperidinol'), (25, 'thiazole')):
            with self.subTest(alert=alert):
                self.assertFalse(self.implicit[positive][alert - 1])
                self.assertTrue(self.explicit[positive][alert - 1])

    def test_documented_scope_and_known_defects(self):
        # These deliberately preserve source behaviour, not idealised names.
        for alert, positive in ((3, 'nitropyridine'), (15, 'thioacid'),
                                (17, 'hydroquinone'), (19, 'para_cresol'),
                                (29, 'ortho_chloropyridine')):
            with self.subTest(alert=alert):
                self.assertTrue(self.explicit[positive][alert - 1])
        # [CF3] does not mean a carbon with three fluorine neighbours.
        # The source query therefore fails on a pyridyl triflate.
        self.assertFalse(self.explicit['pyridyl_triflate'][29])
        # Hydrocarbon-only and C/H/Br-only are whole-molecule conditions.
        self.assertFalse(self.explicit['toluene'][27])
        self.assertFalse(self.explicit['bromobenzene'][26])


if __name__ == '__main__':
    unittest.main()
