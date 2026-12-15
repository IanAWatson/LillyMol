#!/usr/bin/env python3
"""Exercise reaction loading, cumulative/repeated processing and failure paths."""
from pathlib import Path
import json
import os
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
indir = (Path(sys.argv[2]) if len(sys.argv) > 2 else Path(__file__).with_name('in')).resolve()
with tempfile.TemporaryDirectory(prefix='multiple reactions ') as temp:
    root = Path(temp)
    library = root / 'reaction library'
    library.mkdir()
    work = root / 'work'
    work.mkdir()

    def write(path, text):
        path.write_text(text)
        return path

    def reaction(name, scaffold):
        return write(library / f'{name}.rxn', f'name: "{name}"\nscaffold {{ {scaffold} }}\n')

    remove = reaction('remove_f', 'smarts: "[#6]-F" remove_atom: 1')
    noop = reaction('noop', 'smarts: "[#6]"')
    invalid = reaction('invalid', 'smarts: "[CD4]" change_element { atom: 0 element: "F" }')
    f_to_cl = reaction('f_to_cl', 'smarts: "F" change_element { atom: 0 element: "Cl" }')
    cl_to_br = reaction('cl_to_br', 'smarts: "Cl" change_element { atom: 0 element: "Br" }')
    source = write(work / 'input.smi', 'FCF two_sites\nCC no_sites\n')
    sequence = 0

    def run(args, data=source, success=True, env=None):
        global sequence
        sequence += 1
        stem = work / f'out_{sequence}'
        result = subprocess.run([str(exe), *map(str, args), '-S', str(stem), str(data)],
                                cwd=work, env=env, capture_output=True, text=True, timeout=15)
        assert (result.returncode == 0) == success, (args, result.returncode, result.stderr)
        output = stem.with_suffix('.smi')
        rows = [line.split(maxsplit=1) for line in output.read_text().splitlines()] if output.exists() else []
        return result, rows

    _, rows = run(['-R', remove, '-z', 'w', '-o', 'usmi'])
    assert len(rows) == 2 and any(row[1] == 'no_sites' for row in rows)
    assert any(row[0] in ('FC', 'CF') for row in rows)
    for flags in [['-b'], ['-x', 'rmat'], ['-x', '.']]:
        _, rows = run(['-R', remove, '-z', 'w', *flags])
        assert sorted(row[0] for row in rows) == ['C', 'CC'], (flags, rows)
    _, rows = run(['-R', remove, '-p', '-z', 'w'])
    assert sum(row[1] == 'no_sites' for row in rows) == 1
    run(['-R', remove], success=False)
    run(['-R', noop, '-x', 'rmat'], success=False)
    run(['-R', noop, '-b'], success=False)

    # Mark changed outputs once, leaving parents and unmatched molecules untouched.
    for flags in [[], ['-b'], ['-x', '.'], ['-r', '1']]:
        _, rows = run(['-R', remove, '-z', 'w', '-p', '-J', 'appchanged= CHANGED', *flags])
        for smiles, name in rows:
            changed = smiles not in ('FCF', 'CC')
            assert name.endswith(' CHANGED') == changed, (flags, rows)
            assert name.count(' CHANGED') <= 1, (flags, rows)
    _, rows = run(['-R', noop, '-z', 'w', '-J', 'appchanged= CHANGED'])
    assert all('CHANGED' not in name for _, name in rows)

    # Every cumulative input keeps its own record, even if products coincide.
    repeated = write(work / 'repeated.smi', 'FCF first\nFCF second\n')
    _, rows = run(['-R', remove, '-x', '.', '-a'], repeated)
    assert len(rows) == 2 and all(row[0] == 'C' and 'remove_f' in row[1] for row in rows)

    tert = write(work / 'tert.smi', 'CC(C)(C)C quaternary\n')
    for flags in [[], ['-x', '.'], ['-x', 'rmat']]:
        _, rows = run(['-R', invalid, '-V', 'drop', *flags], tert)
        assert not rows, (flags, rows)
    bad = work / 'bad.smi'
    _, rows = run(['-R', invalid, '-x', '.', '-V', bad], tert)
    assert not rows and 'quaternary' in bad.read_text()

    # The outer list and each nested query reference have their own directory.
    write(library / 'query.textproto', 'query { smarts: "[#6]-F" }\n')
    nested = reaction('nested', 'query_file: "query.textproto" remove_atom: 1')
    listing = write(library / 'reactions', '\n  # comment\n  nested.rxn  \n${RXN_SECOND}\n')
    env = dict(os.environ, RXN_SECOND=str(f_to_cl), RXN_LIBRARY=str(library))
    _, rows = run(['-R', f'F:{listing}', '-z', 'w'], env=env)
    assert rows
    _, rows = run(['-R', '${RXN_LIBRARY}/nested.rxn', '-z', 'w'], env=env)
    assert len(rows) == 2
    listing.write_text(str(nested) + '\n')
    _, rows = run(['-R', f'F:{listing}', '-z', 'w'], env=env)
    assert len(rows) == 2
    literal_dollar = write(library / 'literal$UNDEFINED_DOLLAR.rxn', remove.read_text())
    env['RXN_DOLLAR'] = str(literal_dollar)
    env.pop('UNDEFINED_DOLLAR', None)
    listing.write_text('${RXN_DOLLAR}\n')
    _, rows = run(['-R', f'F:{listing}', '-z', 'w'], env=env)
    assert len(rows) == 2  # Variable contents must not be expanded a second time.
    listing.write_text('${UNDEFINED_MULTIPLE_REACTIONS_VARIABLE}/bad.rxn\n')
    env.pop('UNDEFINED_MULTIPLE_REACTIONS_VARIABLE', None)
    run(['-R', f'F:{listing}'], success=False, env=env)
    listing.write_text('# no reactions\n\n')
    run(['-R', f'F:{listing}'], success=False)

    # Config reactions must receive the same setup as -R reactions; an iterator
    # reaction must also coexist with a reaction having no sidechains.
    join = write(library / 'join.rxn', '''name: "join"
scaffold { smarts: "[C]" }
sidechain { id: 1 smarts: "[N,O]" reagent: "N" reagent: "O"
  join { a1: 0 a2: 0 btype: SS_SINGLE_BOND } }
''')
    config = write(library / 'config.textproto', 'rxn { proto_reaction_file: "join.rxn" }\n')
    json_config = write(library / 'config.json', json.dumps({
        'rxn': [{'protoReactionFile': 'nested.rxn'}],
        'applyAllReactionsToReagent': True}))
    _, rows = run(['-C', json_config, '-z', 'w', '-q'])
    assert sorted(row[0] for row in rows) == ['C', 'CC']
    fluoromethane = write(work / 'small.smi', 'CF small\n')
    _, rows = run(['-R', remove, '-C', config, '-a', '-V', 'drop'], fluoromethane)
    assert len(rows) == 3, rows
    assert any(row[0] == 'C' for row in rows)
    assert any('N' in row[0] and 'join' in row[1] for row in rows)
    assert any('O' in row[0] and 'join' in row[1] for row in rows)
    run(['-C', config, '-x', '.'], fluoromethane, success=False)
    run(['-C', config, '-b'], fluoromethane, success=False)
    invalid_iterator = write(library / 'invalid_iterator.rxn',
                             join.read_text().replace('smarts: "[C]"', 'smarts: "[CD4]"'))
    config.write_text('rxn { proto_reaction_file: "invalid_iterator.rxn" }\n')
    _, rows = run(['-C', config, '-r', '1', '-V', 'drop'], tert)
    assert not rows

    missing = write(library / 'two.rxn', '''name: "two"
scaffold { smarts: "[C]" }
sidechain { id: 1 smarts: "N" join { a1: 0 a2: 0 } }
sidechain { id: 2 smarts: "O" join { a1: 0 a2: 0 } }
''')
    write(library / 'nitrogen.smi', 'N reagent\n')
    config.write_text('rxn { proto_reaction_file: "two.rxn" sidechain_file: "nitrogen.smi" }\n')
    result, _ = run(['-C', config], fluoromethane, success=False)
    assert 'Too few sidechain files' in result.stderr
    write(library / 'oxygen.smi', 'O reagent\n')
    config.write_text('rxn { proto_reaction_file: "two.rxn" sidechain_file: "nitrogen.smi" '
                      'sidechain_file: "oxygen.smi" }\n')
    _, rows = run(['-C', config], fluoromethane)
    assert len(rows) == 1 and 'N' in rows[0][0] and 'O' in rows[0][0]

    mixed = write(library / 'mixed.rxn', join.read_text() +
                  'sidechain { id: 2 smarts: "Cl" join { a1: 0 a2: 0 } }\n')
    write(library / 'chlorine.smi', 'Cl chloride\n')
    config.write_text('rxn { proto_reaction_file: "mixed.rxn" sidechain_file: "chlorine.smi" }\n')
    _, rows = run(['-C', config, '-V', 'drop'], fluoromethane)
    assert len(rows) == 2 and all('Cl' in row[0] for row in rows)

    result, rows = run(['-R', f_to_cl, '-R', cl_to_br, '-r', '2', '-v'], fluoromethane)
    assert '1 molecules generated 2 products' in result.stderr
    assert len(rows) == 2 and any('Cl' in row[0] for row in rows) and any('Br' in row[0] for row in rows)
    child_noop = reaction('child_noop', 'smarts: "[CD1H3]"')
    two_carbons = write(work / 'two_carbons.smi', 'FCCF recursive\n')
    result, _ = run(['-R', remove, '-R', child_noop, '-b', '-r', '1'], two_carbons, success=False)
    assert 'made no progress' in result.stderr
    run(['-R', remove, '-x', '.', '-r', '1'], success=False)
    run(['-R', remove, '-J', 'unknown'], success=False)
    unknown_suffix = write(work / 'molecules.data', 'FCF typed\n')
    _, rows = run(['-R', remove, '-i', 'smi', '-b'], unknown_suffix)
    assert len(rows) == 1 and rows[0][0] == 'C'
    malformed = write(work / 'broken.smi', 'FCF valid\nC1 broken\n')
    run(['-R', remove], malformed, success=False)
    record = indir / 'reaction.tfrecord'
    _, rows = run(['-R', f'TFDATA:{record}', '-z', 'w'])
    assert len(rows) == 2
    truncated = work / 'broken.tfrecord'
    truncated.write_bytes(record.read_bytes() + b'bad')
    run(['-R', remove, '-R', f'TFDATA:{truncated}'], success=False)

    # Rejection streams must not truncate an input or collide with normal output.
    original = source.read_bytes()
    run(['-R', remove, '-V', source], success=False)
    assert source.read_bytes() == original
    alias = work / 'alias.smi'
    alias.symlink_to(source)
    run(['-R', remove, '-V', alias], success=False)
    assert source.read_bytes() == original
    stem = work / 'collision'
    result = subprocess.run([str(exe), '-R', str(remove), '-S', str(stem), '-V', str(stem),
                             str(source)], cwd=work, capture_output=True, timeout=15)
    assert result.returncode != 0
    if Path('/dev/full').exists():
        full = work / 'full.smi'
        full.symlink_to('/dev/full')
        result = subprocess.run([str(exe), '-R', str(remove), '-S', str(full.with_suffix('')),
                                 '-z', 'w', str(source)], capture_output=True, timeout=15)
        assert result.returncode != 0
        result, _ = run(['-R', invalid, '-x', '.', '-V', full], tert, success=False)

    # A rule that keeps extending a chain must hit the explicit bound.
    grow = write(library / 'grow.rxn', '''name: "grow"
scaffold { smarts: "[CD1H3]" }
sidechain { id: 1 smarts: "C" reagent: "C" join { a1: 0 a2: 0 } }
''')
    ethane = write(work / 'ethane.smi', 'CC ethane\n')
    result, _ = run(['-R', grow, '-x', 'rmat'], ethane, success=False)
    assert 'exceeded 100 transformations' in result.stderr

print('Multiple reactions correctness checks passed')
