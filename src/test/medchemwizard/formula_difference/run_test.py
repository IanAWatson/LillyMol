#!/usr/bin/env python3
"""Exercise formula limits, recursion, and command-line validation."""
from pathlib import Path
import subprocess
import sys
import tempfile

exe = str(Path(sys.argv[1]).resolve())
with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    (root / 'reaction.textproto').write_text('''name: "oxygen_to_sulphur"
scaffold {
  smarts: "[OH]"
  change_element { atom: 0 element: "S" }
}
''')
    (root / 'REACTIONS').write_text('PROTO:reaction.textproto\n')
    (root / 'input.smi').write_text('OCCO diol\n')
    def run(*options):
        return subprocess.run([exe, '-R', str(root / 'REACTIONS'), '-U', 'each',
                               *options, str(root / 'input.smi')],
                              text=True, capture_output=True)
    for limit, expected in [('0', 0), ('1', 0), ('2', 1), ('4', 2)]:
        result = run('-f', limit, '-D', '1')
        assert result.returncode == 0, result.stderr
        rows = result.stdout.splitlines()
        assert len(rows) == expected, (limit, result.stdout, result.stderr)
        if limit == '2':
            assert all(row.split()[0].count('S') == 1 for row in rows), rows
    result = run('-D', '1')
    assert result.returncode == 0 and len(result.stdout.splitlines()) == 2, result.stderr
    for limit in ('-1', 'bad', '1.5'):
        result = run('-f', limit)
        assert result.returncode != 0, limit

print("Formula difference checks passed")
