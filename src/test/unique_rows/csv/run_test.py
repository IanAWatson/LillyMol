#!/usr/bin/env python3
"""Decoded CSV keys retain original records and unambiguous field boundaries."""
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
                                input=text if stdin else None,
                                capture_output=True, text=True, timeout=15)
        assert (result.returncode == 0) == success, (flags, result.stderr)
        return result.stdout

    assert run('\ufeff"alpha"\nalpha\n', '-csv', '-c', 'all') == '"alpha"\n'
    text = '1,"alpha"\n2,alpha\n3,"a""b"\n4,"a""b"\n5,\n6,""\n'
    expected = '1,"alpha"\n3,"a""b"\n5,\n'
    for flags in [('-c', '2'), ('-c', '-1'), ('-column', '2,n=1')]:
        assert run(text, '-csv', *flags) == expected
    assert run(text, '-csv', '-c', '2', stdin=True) == expected
    assert run('x,alpha\nx,"alpha"\n', '-csv', '-c', 'all') == 'x,alpha\n'
    # Composite keys must not conflate field contents with field boundaries.
    text = '"a b",c\na,"b c"\n"a b",c\n'
    assert run(text, '-csv', '-c', '1,2') == '"a b",c\na,"b c"\n'
    text = 'ID,"val""ue"\nx,alpha\ny,"alpha"\n'
    assert run(text, '-csv', '-d', 'val"ue') == 'ID,"val""ue"\nx,alpha\n'
    text = '1,"a,b",X\n2,"a,b",Y\n3,"a,b",Z\n'
    assert run(text, '-csv', '-column', '2,n=2') == ''.join(text.splitlines(True)[:2])
    for text in ['x,"unfinished\n', 'x,"a"extra\n']:
        run(text, '-csv', '-c', '2', success=False)
    assert run('x a\ny a\n', '-c', '2') == 'x a\n'
print('CSV uniqueness compares decoded fields while preserving original records')
