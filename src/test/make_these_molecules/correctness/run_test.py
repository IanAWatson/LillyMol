#!/usr/bin/env python3
"""Exercise reagent ownership, source mapping, preprocessing and failure paths."""
from pathlib import Path
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
case = Path(__file__).resolve().parent
amide = case.parent / 'case_1/in/amideFormation.rxn'

with tempfile.TemporaryDirectory(prefix='make these molecules ') as tmp:
    work = Path(tmp)

    def write(name, contents):
        path = work / name
        path.write_text(contents)
        return path

    amines = write('amines.smi', 'CCN amine\n')
    acids = write('acids.smi', 'CC(=O)O acid\n')
    products = write('products.txt', 'amine acid\n')

    def run(reactions=(amide,), files=None, options=(), records='amine acid\n', success=True):
        products.write_text(records)
        if files is None:
            files = (amines, acids)
        args = [str(exe)]
        for rxn in reactions:
            args.extend(['-R', str(rxn)])
        args.extend(['-M', str(products), *options, *map(str, files)])
        result = subprocess.run(args, cwd=work, capture_output=True, text=True, timeout=60)
        if success:
            assert result.returncode == 0, (args, result.returncode, result.stderr)
        else:
            assert result.returncode > 0, (args, result.returncode, result.stderr)
        return result

    baseline = run().stdout
    assert baseline == 'CCNC(C)=O amine + acid\n', baseline
    # Failure after a successful product used to double-delete borrowed reagents.
    for records in ('amine acid\nmissing acid\n', 'amine acid\namine missing\n',
                    'amine acid\namine\n'):
        result = run(records=records, success=False)
        assert result.stdout == baseline, result.stdout

    # Empty and indented comment records are harmless.
    assert run(records='\n  # comment\n \t\n  amine\tacid  \n').stdout == baseline

    # Identifier collisions include names that differ only after the first word.
    for contents in ('CCN same\nCCCN same\n',
                     'CCN same first\nCCCN same second\n'):
        amines.write_text(contents)
        result = run(records='same acid\n', success=False)
        assert 'duplicate identifier' in result.stderr
    amines.write_text('CCN\n')
    assert 'missing identifier' in run(success=False).stderr
    amines.write_text('CCN amine\nnot_a_smiles broken\n')
    assert 'error reading' in run(success=False).stderr

    # Nonmatching reagents are skipped without disturbing later requests.
    amines.write_text('CCN amine\nCC invalid\n')
    acids.write_text('CC(=O)O acid\nCC invalid\n')
    result = run(options=['-z', 's'], records='invalid acid\namine invalid\namine acid\namine acid\n')
    assert result.stdout == baseline * 2, result.stdout
    # Even an entirely nonmatching set is permitted with -z s.
    acids.write_text('CC invalid\n')
    assert run(options=['-z', 's'], records='amine invalid\n').stdout == ''
    amines.write_text('CCN amine\n')
    acids.write_text('CC(=O)O acid\n')

    # Reagent reduction must happen before its reaction query is searched.
    amines.write_text('CCN.CN amine\n')
    run(success=False)
    assert run(options=['-l']).stdout == baseline
    amines.write_text('CCN.[Na+] amine\n')
    assert '.' in run().stdout.split()[0]
    assert run(options=['-L']).stdout == baseline
    # -l must not silently enable product reduction: this modifier adds a salt.
    salt = write('salt.rxn', '''(0 Reaction
 (A C Comment "salt")
 (0 Scaffold
  (A C smarts "N")
 )
 (1 Sidechain
  (A C smiles "[Na+] sodium")
  (A C smarts "[Na+]")
 )
)
''')
    amines.write_text('CCN amine\n')
    assert '.' in run([salt], [amines], ['-l'], 'amine\n').stdout.split()[0]

    # Standardization must also precede reagent matching.
    amines.write_text('CC[NH3+] amine\n')
    acids.write_text('CC(=O)[O-] acid\n')
    run(success=False)
    assert run(options=['-g', 'all']).stdout == baseline
    amines.write_text('CCN amine\n')
    acids.write_text('CC(=O)O acid\n')
    assert run(options=['-o', 'usmi']).stdout.strip().endswith('amine + acid')

    result = run(options=['-Y', 'proto'], records='reagent: "amine" reagent: "acid" name_stem: "series"\n')
    assert result.stdout == baseline.replace('amine + acid', 'series + amine + acid')
    run(options=['-Y', 'proto'], records='invalid proto\n', success=False)
    run(options=['-Y', 'unknown'], success=False)
    result = subprocess.run([str(exe), '-Y', 'help'], capture_output=True, text=True, timeout=60)
    assert result.returncode == 0 and '-Y proto' in result.stderr, result.stderr
    result = subprocess.run([str(exe), '-R', str(amide), '-M', str(products)],
                            capture_output=True, text=True, timeout=60)
    assert result.returncode > 0 and 'scaffold reagent file' in result.stderr

    # Textproto reactions and zero-sidechain modifiers work in a sequence.
    first_modifier = write('first.textproto',
                           'name: "first" scaffold { smarts: "N" isotope { atom: 0 isotope: 7 } }\n')
    second_modifier = write('second.textproto',
                            'name: "second" scaffold { smarts: "N" isotope { atom: 0 isotope: 8 } }\n')
    result = run([first_modifier, second_modifier], [amines], ['-p'], 'amine\n')
    assert '[8NH2]' in result.stdout and result.stdout.strip().endswith('amine + first + second'), result.stdout
    result = run([first_modifier, second_modifier], [amines], ['-p', '-I'], 'amine\n')
    assert '[8' not in result.stdout, result.stdout
    # A later reaction can match but fail to perform. Impossible CIP assignment
    # on this one-connected nitrogen must fail without a crash or a product.
    bad_cip = write('bad_cip.textproto',
                    'scaffold { smarts: "N" } '
                    'cip_stereo { atom { component: 0 atom: 0 } rs: CIP_R }\n')
    result = run([first_modifier, bad_cip], [amines], ['-p'], 'amine\n', success=False)
    assert 'Reaction 1 failed' in result.stderr and result.stdout == '', result.stderr
    result = run([first_modifier, bad_cip], [amines], ['-p', '-z', 'i'], 'amine\n' * 2)
    assert result.stdout == '' and result.stderr.count('Reaction 1 failed') == 2

    multiple_embedded = write('multiple.textproto',
                             'scaffold { smarts: "N" } sidechain { id: 1 smarts: "C" '
                             'reagent: "C first" reagent: "C second" }\n')
    result = run([multiple_embedded], [amines], ['-p'], 'amine\n', success=False)
    assert 'at most one embedded reagent' in result.stderr, result.stderr

    def join_reaction(filename, element, embedded=True, scaffold='N'):
        smiles = '(A C smiles "{} {}")'.format(element, element) if embedded else ''
        return write(filename, '''(0 Reaction
 (A C Comment "join")
 (0 Scaffold
  (A C smarts "{scaffold}")
 )
 (1 Sidechain
  {smiles}
  (A C smarts "{element}")
  (A I join (0 0))
 )
)
'''.format(scaffold=scaffold, smiles=smiles, element=element))

    carbon = join_reaction('carbon.rxn', 'C')
    oxygen = join_reaction('oxygen.rxn', 'O')
    # Both embedded-only reaction steps must run (formerly only the first ran).
    result = run([carbon, oxygen], [amines], records='amine\namine\n')
    rows = result.stdout.splitlines()
    assert len(rows) == 2 and rows[0] == rows[1]
    assert rows[0].endswith('amine + C + O'), rows
    assert 'O' in rows[0].split()[0], rows
    # External and embedded sources in both orders, with repeated requests.
    methyl = write('methyl.smi', 'C methyl\n')
    hydroxyl = write('hydroxyl.smi', 'O hydroxyl\n')
    carbon_external = join_reaction('carbon_external.rxn', 'C', False)
    oxygen_external = join_reaction('oxygen_external.rxn', 'O', False)
    for reactions, files, records, expected in [
            ([carbon_external, oxygen], [amines, methyl], 'amine methyl\n', 'amine + methyl + O'),
            ([carbon, oxygen_external], [amines, hydroxyl], 'amine hydroxyl\n', 'amine + C + hydroxyl')]:
        result = run(reactions, files, records=records * 2)
        rows = result.stdout.splitlines()
        assert len(rows) == 2 and rows[0] == rows[1] and rows[0].endswith(expected), rows
        assert 'O' in rows[0].split()[0], rows

    # Later query failures must clean up borrowed reagents as well.
    needs_sulfur = join_reaction('needs_sulfur.rxn', 'O', False, 'S')
    result = run([carbon_external, needs_sulfur], [amines, methyl, hydroxyl],
                 records='amine methyl hydroxyl\n', success=False)
    assert '0 hits to reaction 1' in result.stderr, result.stderr
    result = run([carbon_external, needs_sulfur], [amines, methyl, hydroxyl],
                 options=['-z', 'i'], records='amine methyl hydroxyl\n' * 2)
    assert result.stdout == ''

    # One multi-sidechain reaction: embedded reagents must not consume an ID.
    for first_embedded in (False, True):
        c = '(A C smiles "C fixed_C")' if first_embedded else ''
        o = '' if first_embedded else '(A C smiles "O fixed_O")'
        multi = write('multi.rxn', '''(0 Reaction
 (A C Comment "multi")
 (0 Scaffold
  (A C smarts "N")
 )
 (1 Sidechain
  {c}
  (A C smarts "C")
  (A I join (0 0))
 )
 (2 Sidechain
  {o}
  (A C smarts "O")
  (A I join (0 0))
 )
)
'''.format(c=c, o=o))
        external = hydroxyl if first_embedded else methyl
        rid = 'hydroxyl' if first_embedded else 'methyl'
        expected = 'amine + fixed_C + hydroxyl' if first_embedded else 'amine + methyl + fixed_O'
        result = run([multi], [amines, external], ['-s'], 'amine ' + rid + '\n')
        assert result.stdout.strip().endswith(expected), result.stdout
        assert 'O' in result.stdout.split()[0], result.stdout
        run([multi], [amines, external], records='amine ' + rid + '\n', success=False)

print('Reagent bookkeeping and generation correctness tests passed')
