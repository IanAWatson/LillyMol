#!/usr/bin/env python3
"""Compare original/reordered alerts and complete QED on representative inputs."""
import os
from pathlib import Path
import subprocess
import sys

exe = Path(sys.argv[1]).resolve()
indir = Path(sys.argv[2])
home = Path(os.environ.get('LILLYMOL_HOME', Path(__file__).resolve().parents[4]))
data = home / 'data/queries/QED'
tsubstructure = exe.with_name('tsubstructure')
old = indir / 'original_alerts.smt'
new = data / 'unwanted-groups.smt'
inputs = indir / 'molecules.smi'


def run(command):
    result = subprocess.run(list(map(str, command)), capture_output=True, timeout=60)
    assert result.returncode == 0, (command, result.returncode, result.stderr.decode())
    return result.stdout


for flags in [[], ['-g', 'all']]:
    matches, scores = [], []
    for queries in [old, new]:
        matches.append(run([tsubstructure, '-a', '-M', 'maxe=1', '-q', f'S:{queries}',
                            *flags, inputs]))
        command = [exe, '-a', '-f', *flags, '-Q', f'QUERY=S:{queries}']
        for flag, filename in [('ACC', 'acceptor.smt'), ('DON', 'donor.smt'), ('ROTB', 'rotb.smt')]:
            command += ['-Q', f'{flag}=S:{data / filename}']
        scores.append(run([*command, inputs]))
    assert matches[0] == matches[1], ('Per-query match differences', flags)
    assert scores[0] == scores[1], ('QED descriptor differences', flags)
print('QED query reordering preserves matches and scores')
