#!/usr/bin/env python3
"""A single -R F:list pools libraries; repeated -R options create stages."""
from pathlib import Path
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
with tempfile.TemporaryDirectory(prefix='pooled ring libraries ') as temp:
    root = Path(temp)
    libraries = []
    for name in ('first', 'second'):
        library = root / (name + '.textproto')
        library.write_text('smi: "[1CH]1=CC=[1CH]C=C1" '
                           'smt: "[ax2r6D3]1:[ax2r6D2]:[ax2r6D2]:[ax2r6D3]:[ax2r6D2]:[ax2r6D2]:1" '
                           f'id: "{name}" n: 100 conn: true usmi: "[1cH]1cc[1cH]cc1"\n')
        libraries.append(library)
    listing = root / 'rings.list'
    listing.write_text('# ring libraries\n\n' + ''.join(p.name + '\n' for p in libraries))
    source = root / 'input.smi'
    source.write_text('Nc1ccc(C)cc1 parent\n')

    def run(arguments):
        result = subprocess.run([str(exe), *map(str, arguments), '-n', '10', '-I', '.', str(source)],
                                capture_output=True, text=True, timeout=15)
        assert result.returncode == 0, result.stderr
        return result.stdout.splitlines()

    pooled = run(['-R', f'F:{listing}'])
    assert len(pooled) == 2 and all(row.count(' %% ') == 1 for row in pooled), pooled
    sequential = run(['-R', libraries[0], '-R', libraries[1]])
    assert len(sequential) == 3 and any(row.count(' %% ') == 2 for row in sequential), sequential
print('Ring library lists pool replacements without sequential combinations')
