#!/usr/bin/env python3
"""Check descriptor query adaptations after LillyMol standardization."""
from pathlib import Path
import os
import platform
import shutil
import tempfile
import subprocess
import sys

exe = Path(sys.argv[1]).resolve()
case_dir = Path(__file__).resolve().parent
home = Path(os.environ['LILLYMOL_HOME'])
queries = home / 'data/queries/fragment_descriptors/queries.smt'
result = subprocess.run([str(exe), '-g', 'all', '-u', '-M', 'nokekule', '-a',
                         '-q', 'S:' + str(queries), str(case_dir / 'in/probes.smi')],
                        capture_output=True, text=True, timeout=60)
assert result.returncode == 0, result.stderr
lines = [line.split() for line in result.stdout.splitlines()]
header = lines[0]
assert len(header) == 86, header
rows = {row[0]: dict(zip(header[1:], map(int, row[1:]))) for row in lines[1:]}
assert len(rows) == 34, rows
assert "fr_junctionbond" in header and "fr_bicyclic" not in header
nitroso = {'nitrosobenzene', 'dimethylnitrosamine', 'nitrosopiperidine', 'nitroxyl'}
azide = {'methyl_azide_charged1', 'methyl_azide_charged2', 'methyl_azide_neutral'}
for name, row in rows.items():
    assert row['fr_nitroso'] == int(name in nitroso), (name, row['fr_nitroso'])
    assert row['fr_azide'] == int(name in azide), (name, row['fr_azide'])
for name in ('nitrobenzene_neutral', 'nitrobenzene_charged'):
    assert rows[name]['fr_nitro'] == 1
for name, query in [('methyl_isocyanate', 'fr_isocyan'),
                    ('methyl_isothiocyanate', 'fr_isothiocyan'),
                    ('methyl_thiocyanate', 'fr_thiocyan'),
                    ('methyl_diazonium', 'fr_diazo')]:
    assert rows[name][query] == 1, (name, query)
# -g all converts nitrosomethane to its oxime form.
assert rows['nitrosomethane']['fr_oxime'] == 1
# Counts refer to bonds between junction atoms, not bicyclic systems.
for name, expected in [('benzene', 0), ('naphthalene', 1), ('decalin', 1),
                       ('spiro', 0), ('norbornane', 0), ('adamantane', 0),
                       ('cubane', 12), ('double_fusion', 1), ('linked_junctions', 1)]:
    assert rows[name]['fr_junctionbond'] == expected, (name, rows[name]['fr_junctionbond'])
assert rows['bridged_lactone']['fr_lactone'] == 1
assert rows['bridged_N_methyl']['fr_Ndealkylation2'] == 1
assert rows['bridged_aminoalcohol']['fr_HOCCN'] == 1
assert rows['benzodiazepine']['fr_benzodiazepine'] == 1
# Exercise the wrapper against the executable under test, including paths with
# spaces and LILLYMOL_HOME inference, rather than depending on an installed build.
with tempfile.TemporaryDirectory(prefix='lillymol fragment descriptors ') as tmp:
    install_home = Path(tmp)
    bindir = install_home / 'bin' / platform.system()
    bindir.mkdir(parents=True)
    (bindir / 'tsubstructure').symlink_to(exe)
    data_dir = install_home / 'data/queries'
    data_dir.mkdir(parents=True)
    (data_dir / 'fragment_descriptors').symlink_to(queries.parent, target_is_directory=True)
    scripts = install_home / 'contrib/bin'
    scripts.mkdir(parents=True)
    wrapper = scripts / 'fragment_descriptors.sh'
    shutil.copy2(home / 'contrib/bin/fragment_descriptors.sh', wrapper)
    input_file = install_home / 'input molecules.smi'
    input_file.write_text((case_dir / 'in/probes.smi').read_text())
    for infer_home in (False, True):
        env = os.environ.copy()
        if infer_home:
            env.pop('LILLYMOL_HOME', None)
        else:
            env['LILLYMOL_HOME'] = str(install_home)
        wrapped = subprocess.run(['sh', str(wrapper), str(input_file)], env=env,
                                 capture_output=True, text=True, timeout=60)
        assert wrapped.returncode == 0, wrapped.stderr
        assert wrapped.stdout == result.stdout

    env = os.environ.copy()
    env['LILLYMOL_HOME'] = str(install_home)
    stdin_result = subprocess.run(['sh', str(wrapper), '-'], input=input_file.read_text(),
                                  env=env, capture_output=True, text=True, timeout=60)
    assert stdin_result.returncode == 0, stdin_result.stderr
    assert stdin_result.stdout == result.stdout

    salt_file = install_home / 'two fragments.smi'
    salt_file.write_text('c1ccccc1.c1ccccc1 two_fragments\n')
    for options, expected in (([], 2), (['-l'], 1)):
        wrapped = subprocess.run(['sh', str(wrapper)] + options + [str(salt_file)],
                                 env=env, capture_output=True, text=True, timeout=60)
        assert wrapped.returncode == 0, wrapped.stderr
        columns, values = [line.split() for line in wrapped.stdout.splitlines()]
        assert int(values[columns.index('fr_benzene')]) == expected

    missing = str(install_home / 'missing.smi')
    failed = subprocess.run(['sh', str(wrapper), missing], env=env,
                            capture_output=True, text=True, timeout=60)
    direct = subprocess.run([str(exe), '-g', 'all', '-u', '-M', 'nokekule', '-a',
                             '-q', 'S:' + str(queries), missing],
                            capture_output=True, text=True, timeout=60)
    assert failed.returncode == direct.returncode != 0
    help_result = subprocess.run(['sh', str(wrapper), '--help'], env=env,
                                 capture_output=True, text=True, timeout=60)
    assert help_result.returncode == 0 and '-g all' in help_result.stdout

print('Standardized fragment descriptor queries passed')
