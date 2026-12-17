#!/usr/bin/env python3
"""Reaction-list paths are relative to the list, or explicitly absolute."""
from pathlib import Path
import subprocess
import sys
import tempfile

exe = str(Path(sys.argv[1]).resolve())
with tempfile.TemporaryDirectory(prefix='medchemwizard paths ') as tmp:
    root = Path(tmp)
    lists = root / 'lists'
    lists.mkdir()
    reactions = root / 'reaction files'
    reactions.mkdir()
    (reactions / 'delete oxygen.textproto').write_text('''name: "delete_oxygen"
scaffold {
  smarts: "[OH]"
  remove_atom: 0
}
''')
    (reactions / 'delete oxygen.rxn').write_text('''(0 Reaction
  (0 Scaffold
    (A C smarts "[OH]")
    (A I remove_atom 0)
  )
)
''')
    (root / 'input.smi').write_text('CO methanol\n')
    for extension, prefix in [('textproto', 'PROTO:'), ('rxn', '')]:
        reaction = reactions / ('delete oxygen.' + extension)
        for absolute in (False, True):
            entry = str(reaction) if absolute else '../reaction files/' + reaction.name
            (lists / 'REACTIONS').write_text(prefix + entry + '\n')
            for absolute_list in (False, True):
                listing = str(lists / 'REACTIONS') if absolute_list else 'lists/REACTIONS'
                result = subprocess.run([exe, '-R', listing, str(root / 'input.smi')],
                                        cwd=root, capture_output=True, text=True, timeout=30)
                assert result.returncode == 0, (extension, absolute, absolute_list, result.stderr)
                assert result.stdout.splitlines() == ['C methanol'], result.stdout

print('Reaction path checks passed')
