#!/usr/bin/env python3
"""Strict CSV counting/translation, without changing tolerant text modes."""
from pathlib import Path
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
with tempfile.TemporaryDirectory() as temp:
    root = Path(temp)
    source = root / 'input.csv'

    def run(text, *flags, success=True, stdin=False):
        source.write_text(text)
        result = subprocess.run([str(exe), *map(str, flags), '-' if stdin else str(source)],
                                input=text if stdin else None, cwd=root,
                                capture_output=True, text=True, timeout=15)
        assert (result.returncode == 0) == success, (flags, result.stderr)
        return result

    counts = root / 'counts'
    run(',"a,b","c""d",\n1,2,3,\n', '-Q', '-C', counts)
    assert counts.read_text().splitlines()[1:] == ['1 4', '2 4']
    run('a\t"b\tc"\t\n', '-Q', '-d', 'tab', '-C', counts, stdin=True)
    assert counts.read_text().splitlines()[1:] == ['1 3']
    run('a,b\r\nc,d\r\n', '-Q', '-C', counts)
    assert counts.read_text().splitlines()[1:] == ['1 2', '2 2']
    run('\ufeff"a",b\n', '-Q', '-C', counts)
    assert counts.read_text().splitlines()[1:] == ['1 2']
    run('a,b\n', '-Q', '-o', '"', success=False)
    for text in ['a,"unfinished\n', 'a,"b"extra,c\n', 'a,b"c\n']:
        result = run(text, '-Q', success=False)
        assert 'CSV error' in result.stderr
    run('a,b\n', '-Q', '-k', success=False)
    # Tolerant quoted mode deliberately warns and continues.
    assert 'unmatched quote' in run('a,"unfinished\n', '-d', 'comma', '-q').stderr
    run('a\\,b,c\n', '-d', 'comma', '-k', '-C', counts)
    assert counts.read_text().splitlines()[1:] == ['1 2']
    # Output delimiters inside data must be quoted after translation.
    stem = root / 'split'
    run('a\tb,"c,d"\n', '-Q', '-t', '2', '-T', stem, '-o', 'tab')
    candidates = [p for p in root.glob('split*') if p.is_file()]
    assert len(candidates) == 1, candidates
    assert candidates[0].read_text() == '"a\tb"\tc,d\n', candidates[0].read_text()
print('Strict CSV counting and translation preserve legacy text modes')
