#!/usr/bin/env python3
"""Shared -i option discards only recognised extended stereo specifications."""
from pathlib import Path
import subprocess
import sys

exe = str(Path(sys.argv[1]).resolve())
source = Path('extended.smi')
source.write_text('F[Pt@SP2](Cl)(Br)I square\nF[P@TB5](Cl)(Br)(I)N bipyramid\n'
                  '[13P@TB3H+:17](F)(Cl)(Br)N[C@H](C)O mixed\n')
plain = Path('plain.smi')
plain.write_text(source.read_text().replace('@SP2', '').replace('@TB5', '').replace('@TB3', ''))

def run(path, options=()):
    return subprocess.run([exe, *options, '-o', 'usmi', '-S', '-', str(path)],
                          capture_output=True, text=True, timeout=60)

result = run(source)
assert result.returncode != 0, result.stdout
assert '-i ignore_extended_chiral' in result.stderr, result.stderr
result = run(source, ['-i', 'ignore_extended_chiral'])
expected = run(plain)
assert result.returncode == 0, result.stderr
assert expected.returncode == 0, expected.stderr
assert result.stdout == expected.stdout, (result.stdout, expected.stdout)
assert '@' in result.stdout, result.stdout
print('Extended chirality input tests passed')
