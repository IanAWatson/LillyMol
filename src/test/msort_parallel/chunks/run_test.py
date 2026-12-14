#!/usr/bin/env python3
"""Partition equivalence classes without losing records or splitting classes."""
from collections import Counter
from pathlib import Path
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
with tempfile.TemporaryDirectory() as temp:
    directory = Path(temp)
    for case, lines in enumerate([['CC same'] * 1000,
                                   ['C methane', 'CC ethane', 'CCO ethanol', 'COC ether'],
                                   ['C single']]):
        source = directory / 'input.smi'
        source.write_text('\n'.join(lines) + '\n')
        stem = directory / f'part{case}_'
        result = subprocess.run([str(exe), '-h', '2', '-p', '-D', str(stem), '-M', 'nc=4',
                                 '-k', 'formula', str(source)], capture_output=True, text=True)
        assert result.returncode == 0, result.stderr
        groups = [(directory / f'part{case}_{i}.smi').read_text().splitlines() for i in range(4)]
        assert Counter(x for group in groups for x in group) == Counter(lines)
        if case == 0:
            assert sum(bool(group) for group in groups) == 1
        if case == 1:
            assert any('CCO ethanol' in group and 'COC ether' in group for group in groups)
    # Opening a chunk output must affect the programme's return code.
    result = subprocess.run([str(exe), '-h', '2', '-p', '-D', str(directory / 'missing/part'),
                             '-M', 'nc=4', '-k', 'formula', str(source)], capture_output=True)
    assert result.returncode != 0
print('Formula chunks preserve groups, allow empty partitions and report write failures')
