#!/usr/bin/env python3
"""Check labelled MedchemWizard and isotope-preserving deprotection templates."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
fileconv = exe.with_name('fileconv')
home = Path(os.environ.get('LILLYMOL_HOME', Path(__file__).resolve().parents[4]))
fluorene = 'CC1c2ccccc2-c2ccccc21'
# (input, expected isotope-free-reaction product, expected MedchemWizard product)
boc = [
    ('CNC(=O)OC(C)(C)C', 'CN', 'C[1NH2]'),
    ('CN(C)C(=O)OC(C)(C)C', 'CNC', 'C[1NH]C'),
    ('CC(C)(C)OC(=O)N1CCCCC1', 'N1CCCCC1', '[1NH]1CCCCC1'),
    ('COC(=O)OC(C)(C)C', 'CO', 'C[1OH]'),
    ('CC(C)(C)OC(=O)n1cccc1', '[nH]1cccc1', '[1nH]1cccc1'),
    ('C[17NH]C(=O)OC(C)(C)C', 'C[17NH2]', 'C[1NH2]'),
    ('[13CH3]NC(=O)OC(C)(C)C', '[13CH3]N', '[13CH3][1NH2]'),
    ('CC(C)(C)OC(=O)NCCNC(=O)OC(C)(C)C', 'NCCN', '[1NH2]CC[1NH2]'),
    ('CC(C)(C)OC(=O)N[C@@H](C)C(=O)O', 'N[C@@H](C)C(=O)O', '[1NH2][C@@H](C)C(=O)O'),
]
for smi in ['CC(=O)OC(C)(C)C', 'COC(C)(C)C', 'CNC(=O)OC', 'CNC(=O)C', 'CN']:
    boc.append((smi, smi, smi))
fmoc = [
    ('CNC(=O)O' + fluorene, 'CN', 'C[1NH2]'),
    ('CN(C)C(=O)O' + fluorene, 'CNC', 'C[1NH]C'),
    ('COC(=O)O' + fluorene, 'CO', 'C[1OH]'),
    ('O=C(O' + fluorene + ')n1cccc1', '[nH]1cccc1', '[1nH]1cccc1'),
    ('C[17NH]C(=O)O' + fluorene, 'C[17NH2]', 'C[1NH2]'),
    ('O=C(O' + fluorene + ')NCCNC(=O)O' + fluorene, 'NCCN', '[1NH2]CC[1NH2]'),
]
for smi in ['CC(=O)O' + fluorene, 'CO' + fluorene, 'CNC(=O)OC', 'CNC(=O)C', 'CN']:
    fmoc.append((smi, smi, smi))


def run(command):
    result = subprocess.run(list(map(str, command)), capture_output=True, text=True, timeout=30)
    assert result.returncode == 0, (command, result.stderr)
    return result.stdout


def mapping(text):
    result = {}
    for line in text.splitlines():
        smi, name = line.split(maxsplit=1)
        assert name not in result
        result[name] = smi
    return result


with tempfile.TemporaryDirectory(prefix='deprotection patterns ') as temp:
    root = Path(temp)
    for short, old, cases in [('boc', 'rmtboc', boc), ('fmoc', 'rmfmoc', fmoc)]:
        source = root / 'input.smi'
        source.write_text(''.join(f'{smi} case{i}\n' for i, (smi, _, _) in enumerate(cases)))
        for version, filename, column in [
            ('new', home / 'data/deprotection' / f'{short}.rxn', 1),
            ('old', home / 'data/MedchemWizard' / f'{old}.rxn', 2),
        ]:
            stem = root / f'{short}_{version}'
            run([exe, '-R', filename, '-x', '.', '-z', 'w', '-q', '-V', 'drop',
                 '-o', 'usmi', '-S', stem, source])
            expected = root / 'expected.smi'
            expected.write_text(''.join(f'{case[column]} case{i}\n' for i, case in enumerate(cases)))
            canonical = mapping(run([fileconv, '-V', '-o', 'usmi', '-S', '-', expected]))
            actual = mapping(stem.with_suffix('.smi').read_text())
            assert len(actual) == len(cases), (short, version, actual)
            assert actual == canonical, (short, version, actual, canonical)
    # Individual rules must leave other protecting groups and ordinary motifs intact.
    extra = {
        'cbz': [
            ('CNC(=O)OCc1ccccc1', 'CN'),
            ('COC(=O)OCc1ccccc1', 'CO'),
            ('CC(=O)OCc1ccccc1', None),
            ('COCc1ccccc1', None),
            ('C[17NH]C(=O)OCc1ccccc1', 'C[17NH2]'),
        ],
        'tert_butyl_ester': [
            ('CC(=O)OC(C)(C)C', 'CC(=O)O'),
            ('O=COC(C)(C)C', 'O=CO'),
            ('CC(C)(C)OC(=O)[C@H](N)C', 'O=C(O)[C@H](N)C'),
            ('CNC(=O)OC(C)(C)C', None),
            ('COC(=O)OC(C)(C)C', None),
            ('COC(C)(C)C', None),
            ('CC(=O)OC(C)C', None),
        ],
        'benzyl_ester': [
            ('CC(=O)OCc1ccccc1', 'CC(=O)O'),
            ('O=COCc1ccccc1', 'O=CO'),
            ('CNC(=O)OCc1ccccc1', None),
            ('COC(=O)OCc1ccccc1', None),
            ('COCc1ccccc1', None),
            ('CC(=O)OCCc1ccccc1', None),
        ],
        'benzyl_ether': [
            ('COCc1ccccc1', 'CO'),
            ('c1ccccc1OCc1ccccc1', 'Oc1ccccc1'),
            ('[13CH3]OCc1ccccc1', '[13CH3]O'),
            ('CC(=O)OCc1ccccc1', None),
            ('CNC(=O)OCc1ccccc1', None),
            ('CNCc1ccccc1', None),
            ('COCCc1ccccc1', None),
            ('COC(C)c1ccccc1', None),
        ],
        'silyl_ether': [
            ('CO[Si](C)(C)C', 'CO'),
            ('CO[Si](C)(C)C(C)(C)C', 'CO'),
            ('CO[Si](C(C)C)(C(C)C)C(C)C', 'CO'),
            ('CO[Si](c1ccccc1)(c1ccccc1)C(C)(C)C', 'CO'),
            ('c1ccccc1O[Si](C)(C)C', 'Oc1ccccc1'),
            ('CN[Si](C)(C)C', None),
            ('CC(=O)O[Si](C)(C)C', None),
            ('CO[Si](OC)(OC)OC', None),
            ('C[Si](C)(C)C', None),
        ],
    }
    for short, cases in extra.items():
        source.write_text(''.join(f'{smi} case{i}\n' for i, (smi, _) in enumerate(cases)))
        expected.write_text(''.join(f'{product or smi} case{i}\n'
                                    for i, (smi, product) in enumerate(cases)))
        stem = root / short
        run([exe, '-R', home / 'data/deprotection' / f'{short}.rxn', '-x', '.',
             '-z', 'w', '-q', '-V', 'drop', '-o', 'usmi', '-S', stem, source])
        assert mapping(stem.with_suffix('.smi').read_text()) == mapping(
            run([fileconv, '-V', '-o', 'usmi', '-S', '-', expected])), short

    # Exercise all new schemes through the catalogue, including repeated sites
    # and different protecting groups on the same molecule.
    combined = [(smi, product) for cases in extra.values() for smi, product in cases
                if product is not None]
    combined.extend([
        ('O=C(OC(C)(C)C)C(NC(=O)OCc1ccccc1)CO[Si](C)(C)C', 'O=C(O)C(N)CO'),
        ('c1ccccc1COCCOCc1ccccc1', 'OCCO'),
        ('C[Si](C)(C)OCCO[Si](C)(C)C', 'OCCO'),
        ('O=C(OCc1ccccc1)CCC(=O)OC(C)(C)C', 'O=C(O)CCC(=O)O'),
    ])
    source.write_text(''.join(f'{smi} case{i}\n' for i, (smi, _) in enumerate(combined)))
    expected.write_text(''.join(f'{product} case{i}\n' for i, (_, product) in enumerate(combined)))
    stem = root / 'catalogue'
    run([exe, '-R', f'F:{home}/data/deprotection/REACTIONS', '-x', '.', '-z', 'w', '-q',
         '-V', 'drop', '-o', 'usmi', '-S', stem, source])
    assert mapping(stem.with_suffix('.smi').read_text()) == mapping(
        run([fileconv, '-V', '-o', 'usmi', '-S', '-', expected]))

    source.write_text('CC(C)(C)OC(=O)NCCNC(=O)O' + fluorene + ' mixed\n')
    stem = root / 'mixed'
    run([exe, '-R', f'F:{home}/data/deprotection/REACTIONS', '-x', '.', '-z', 'w', '-q',
         '-V', 'drop', '-o', 'usmi', '-S', stem, source])
    expected.write_text('NCCN mixed\n')
    assert mapping(stem.with_suffix('.smi').read_text()) == mapping(
        run([fileconv, '-V', '-o', 'usmi', '-S', '-', expected]))
print('Deprotection patterns preserve specificity, isotope policy and stereochemistry')
