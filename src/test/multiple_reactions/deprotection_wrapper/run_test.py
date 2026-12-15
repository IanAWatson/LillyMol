#!/usr/bin/env python3
"""Exercise wrapper discovery, exclusions, passthrough, and the default fast path."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
repo = Path(__file__).resolve().parents[4]
wrapper = repo / 'contrib/bin/deprotect.sh'
with tempfile.TemporaryDirectory(prefix='deprotection wrapper ') as temp:
    root = Path(temp)
    home = root / 'installation with spaces'
    bindir = home / 'bin' / os.uname().sysname
    bindir.mkdir(parents=True)
    backend = bindir / 'multiple_reactions'
    # A recorder proves that the default path does not read the catalogue.
    backend.write_text('#!/usr/bin/env python3\nimport json, sys\nprint(json.dumps(sys.argv[1:]))\n')
    backend.chmod(0o755)
    env = dict(os.environ, LILLYMOL_HOME=str(home))

    def run(args, success=True):
        result = subprocess.run([str(wrapper), *map(str, args)], env=env,
                                capture_output=True, text=True, timeout=30)
        assert (result.returncode == 0) == success, (args, result.stderr)
        return result

    arguments = json.loads(run(['-J', 'appchanged= --help', 'input file.smi']).stdout)
    assert arguments[:2] == ['-R', f'F:{home}/data/deprotection/REACTIONS']
    assert arguments[-3:] == ['-J', 'appchanged= --help', 'input file.smi']
    assert arguments.count('-S') == 1
    arguments = json.loads(run(['-S', 'output stem', 'input.smi']).stdout)
    assert arguments.count('-S') == 1 and arguments[-3:] == ['-S', 'output stem', 'input.smi']

    shutil.copytree(repo / 'data/deprotection', home / 'data/deprotection')
    help_text = run(['--help']).stdout
    identifiers = ['boc', 'fmoc', 'cbz', 'tert_butyl_ester', 'benzyl_ester',
                   'benzyl_ether', 'silyl_ether']
    assert all(identifier in help_text for identifier in identifiers)
    assert 'remove Boc' in help_text
    assert 'Usage:' not in run(['--list']).stdout
    arguments = json.loads(run(['--disable', 'cbz,benzyl_ether', '--disable=fmoc', 'input.smi']).stdout)
    reactions = [arguments[i + 1] for i, arg in enumerate(arguments) if arg == '-R']
    assert [Path(filename).stem for filename in reactions] == [
        'boc', 'tert_butyl_ester', 'benzyl_ester', 'silyl_ether']
    assert 'available:' in run(['--disable', 'wrong'], False).stderr
    run(['--disable'], False)
    run(['--disable='], False)
    run(['--disable', ','.join(identifiers)], False)

    # Help discovers additions from the catalogue rather than a hard-coded list.
    extra = home / 'data/deprotection/extra.rxn'
    extra.write_text('comment: "extra description"\n')
    listing = home / 'data/deprotection/REACTIONS'
    with listing.open('a') as output:
        output.write('\n# added entry\nextra.rxn\n')
    assert 'extra description' in run(['--help']).stdout
    extra.unlink()
    listing.write_text((repo / 'data/deprotection/REACTIONS').read_text())

    backend.unlink()
    backend.symlink_to(exe)
    source = root / 'input molecules.smi'
    source.write_text('CNC(=O)OC(C)(C)C boc\nCOCc1ccccc1 benzyl\nCC unchanged\n')
    rows = run(['-J', 'appchanged= CHANGED', source]).stdout.splitlines()
    assert len(rows) == 3 and sum(row.endswith(' CHANGED') for row in rows) == 2
    rows = run(['--disable', 'benzyl_ether', '-J', 'appchanged= CHANGED', source]).stdout.splitlines()
    assert len(rows) == 3 and sum(row.endswith(' CHANGED') for row in rows) == 1
    stem = root / 'output molecules'
    assert not run(['-S', stem, source]).stdout
    assert len(stem.with_suffix('.smi').read_text().splitlines()) == 3
print('Deprotection wrapper discovery, exclusions and execution pass')
