#!/usr/bin/env python3
"""Fixed-radius activity analysis, identity policies and independent evidence."""
import csv
import io
from pathlib import Path
import subprocess
import sys

exe = Path(sys.argv[1]).resolve()
builder = exe.with_name('substituent_identification')


def run(args, success=True, tool=exe):
    result = subprocess.run([str(tool), *map(str, args)], text=True, capture_output=True, timeout=60)
    assert result.returncode >= 0, result.stderr
    assert (result.returncode == 0) == success, (args, result.stdout, result.stderr)
    return result


def replace(args, flag, value):
    args = list(args)
    args[args.index(flag) + 1] = value
    return args


def write(fname, text):
    Path(fname).write_text(text)


write('m.smi', 'CCC propane\nCCO ethanol\nCCN ethylamine\nCC ethane\n')
write('activity', 'Id activity\npropane 1\nethanol 3\nethylamine 5\nethane 0\n')
run(['-B', '-d', 'subs.bdb', '-R', 2, '-w', 1, '-M', 2,
     '-Y', 'dbproto', '-Y', 'bit2smt=context.bdb', 'm.smi'], tool=builder)
base = ['-c', '-d', 'subs.bdb', '-R', 1, '-X', 'activity',
        '-Y', 'bit2smt=context.bdb', '-S', '-', '-O', 'obs.tsv']
result = run([*base, 'm.smi'])
summary = list(csv.DictReader(io.StringIO(result.stdout), delimiter='\t'))
observations = list(csv.DictReader(Path('obs.tsv').open(), delimiter='\t'))
assert len(observations) == len(summary) == 6, (summary, observations)
assert {row['radius'] for row in summary} == {'1'}
assert all(row['npairs'] == '1' and row['nmolecules'] == '2' and row['sd'] == 'NA'
           and row['context_smarts'] for row in summary), summary
pairs = {frozenset((row['from_id'], row['to_id'])) for row in observations}
assert len(pairs) == 6, observations  # symmetry and reverse discovery do not inflate support.
for row in observations:
    assert float(row['delta']) == float(row['to_activity']) - float(row['from_activity'])
assert len([r for r in observations if r['from_fragment'] == 'H']) == 3
assert {abs(float(row['delta'])) for row in observations} == {1, 2, 3, 4, 5}
# Results are independent of input order, including donor self-exclusion.
write('reversed.smi', ''.join(reversed(Path('m.smi').read_text().splitlines(keepends=True))))
assert run([*base, 'reversed.smi']).stdout == result.stdout
# Repeated database sources do not inflate evidence either.
assert run([*base, '-d', 'subs.bdb', 'm.smi']).stdout == result.stdout
assert 'cap hits' in result.stderr
cap = run([*base, '-Y', 'maxgen=1', 'm.smi'])
assert 'Generation cap reached' in cap.stderr
run([*replace(base, '-R', 3), 'm.smi'], success=False)
# No fallback to radius 1 when radius 2 is requested.
r2 = run([*replace(base, '-R', 2), 'm.smi'])
assert all(r['radius'] == '2' for r in csv.DictReader(io.StringIO(r2.stdout), delimiter='\t'))
assert r2.stdout != result.stdout
# Same structure and same activity collapses; conflicting values are an error.
write('duplicate.smi', Path('m.smi').read_text() + 'OCC duplicate\n')
write('same.activity', Path('activity').read_text() + 'duplicate 3\n')
assert run([*replace(base, '-X', 'same.activity'), 'duplicate.smi']).stdout == result.stdout
write('conflict.activity', Path('activity').read_text() + 'duplicate 99\n')
assert 'Conflicting activities' in run([*replace(base, '-X', 'conflict.activity'), 'duplicate.smi'],
                                     success=False).stderr
# Output aliases must not clobber structures, activities, or databases.
original = Path('m.smi').read_bytes()
run([*replace(base, '-S', 'm.smi'), 'm.smi'], success=False)
assert Path('m.smi').read_bytes() == original
run([*replace(base, '-O', '-'), 'm.smi'], success=False)
write('isotope.smi', '[13CH3]CC labelled\nCC ethane\n')
run([*base, 'isotope.smi'], success=False)
write('bad.activity', 'Id value\npropane nan\n')
run([*replace(base, '-X', 'bad.activity'), 'm.smi'], success=False)
# -c is optional: enantiomers remain distinct by default; collapse with -c.
write('stereo.smi', 'N[C@@H](C)O left\nN[C@H](C)O right\nCC ethane\n')
write('stereo.activity', 'Id value\nleft 1\nright 2\nethane 0\n')
nostereo = [a for a in base if a != '-c']
run([*replace(nostereo, '-X', 'stereo.activity'), 'stereo.smi'])
assert 'Conflicting activities' in run([*replace(base, '-X', 'stereo.activity'), 'stereo.smi'],
                                     success=False).stderr
# Independent pairs sharing a local context: remote chemistry must not merge sites.
write('series.smi', 'CCCCl a\nCCCBr b\nFCCCl c\nFCCBr d\n')
write('series.activity', 'Id value\na 1\nb 3\nc 2\nd 8\n')
run(['-B', '-d', 'series.bdb', '-R', 2, '-w', 1, '-M', 2,
     '-Y', 'dbproto', '-Y', 'bit2smt=series_context.bdb', 'series.smi'], tool=builder)
series = run(['-c', '-d', 'series.bdb', '-R', 1, '-X', 'series.activity',
              '-Y', 'bit2smt=series_context.bdb', '-S', '-', '-O', 'series.obs', 'series.smi'])
rows = list(csv.DictReader(io.StringIO(series.stdout), delimiter='\t'))
row = next(r for r in rows if r['from_fragment'] == '[1BrH]' and r['to_fragment'] == '[1ClH]')
assert row['npairs'] == '2' and row['nmolecules'] == '4', row
assert float(row['mean']) == float(row['median']) == -4, row
assert row['sd'] == '2.828', row
assert float(row['q25']) == -5 and float(row['q75']) == -3, row
assert row['fraction_positive'] == '0', row
# The same pair can have distinct valid explanations (one- vs two-atom loss).
obs = list(csv.DictReader(Path('series.obs').open(), delimiter='\t'))
assert sum({r['from_id'], r['to_id']} == {'a', 'b'} for r in obs) == 2, obs
# Context entries are required for retained evidence, and output protection
# covers the read-only databases as well as molecule inputs.
assert 'Missing context SMARTS' in run(
    [*replace(base, '-Y', 'bit2smt=subs.bdb'), 'm.smi'], success=False).stderr
before = Path('subs.bdb').read_bytes()
run([*replace(base, '-S', 'subs.bdb'), 'm.smi'], success=False)
assert Path('subs.bdb').read_bytes() == before
run([*base, '-R', 2, 'm.smi'], success=False)
run(['-Y', 'help'])
# Output precision is separate from calculation precision. All floating fields
# use three decimal places at most, with no trailing zeros or negative zero.
write('precise.activity', 'Id activity\npropane 1.234567\nethanol 3.456789\n'
      'ethylamine 5.678912\nethane -0.000001\n')
precise = run([*replace(base, '-X', 'precise.activity'), 'm.smi'])
precise_obs = list(csv.DictReader(Path('obs.tsv').open(), delimiter='\t'))
row = next(r for r in precise_obs if r['from_id'] == 'ethane' and r['to_id'] == 'propane')
assert (row['from_activity'], row['to_activity'], row['delta']) == ('0', '1.235', '1.235'), row
row = next(r for r in precise_obs if r['from_id'] == 'ethylamine' and r['to_id'] == 'ethanol')
assert row['delta'] == '-2.222', row
for row in csv.DictReader(io.StringIO(precise.stdout), delimiter='\t'):
    for field in ['mean', 'median', 'sd', 'q25', 'q75', 'min', 'max', 'fraction_positive']:
        value = row[field]
        assert value != '-0', row
        if '.' in value:
            assert len(value.split('.')[1]) <= 3 and not value.endswith('0'), row
print('substituent_activity correctness checks passed')
