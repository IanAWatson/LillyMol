#!/usr/bin/env python3
"""CSV extraction, headings, regex selection, decoding and output escaping."""
import csv
import io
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

    assert run('\ufeff"ID",value\nx,7\n', '-Q', '-f', '1') == 'ID\nx\n'
    run('x,y\n', '-Q', '-o', '"', '-f', '1', success=False)
    text = 'ID,"quoted,name",last\nx,"a""b",\n'
    assert run(text, '-Q', '-f', '2,1,3') == '"quoted,name",ID,last\n"a""b",x,\n'
    assert run(text, '-i', 'comma', '-q', 'rm', '-f', '2') == 'quoted,name\na"b\n'
    assert run(text, '-i', 'comma', '-q', 'k', '-f', '2') == '"quoted,name"\n"a""b"\n'
    assert run('x,"a b"\n', '-i', 'comma', '-q', 'k', '-g', '_', '-f', '2') == '"a_b"\n'
    assert run(text, '-Q', '-R', 'a"b') == '\n"a""b"\n'
    assert run(text, '-Q', '-f', '2', '-x') == 'ID,last\nx,\n'
    assert run(text, '-Q', '-f', '-1') == 'last\n\n'
    assert run('x,\n', '-Q', '-f', '1,2', '-E', '2') == ''
    assert run('x\n', '-Q', '-f', '1,3', '-z', 'a,b') == 'x,"a,b"\n'
    assert run('x\t"a\tb"\t\n', '-Q', '-i', 'tab', '-f', '2,3', stdin=True) == 'a\tb,\n'
    # A descriptor file can name a column containing a comma.
    descriptors = root / 'names'
    descriptors.write_text('"quoted,name"\n')
    assert run(text, '-Q', '-b', '-D', descriptors) == '"quoted,name"\n"a""b"\n'
    assert run('ID,"a""b"\nx,7\n', '-Q', '-b', '-d', 'a"b') == '"a""b"\n7\n'
    # Re-escape for the output delimiter, not merely the input delimiter.
    output = run('ID;"a,b"\nx;"c;d"\n', '-Q', '-i', ';', '-f', '2')
    assert list(csv.reader(io.StringIO(output))) == [['a,b'], ['c;d']]
    for text in ['x,"unfinished\n', 'x,"a"extra\n', 'x,a"b\n']:
        run(text, '-Q', '-f', '2', success=False)
    run('x,y\n', '-Q', '-q', 'rm', '-f', '2', success=False)
    assert run('a b c\n', '-f', '3,1') == 'c a\n'
print('CSV column extraction handles quoting, selection and output escaping')
