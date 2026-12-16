#!/usr/bin/env python3
"""Consistent CSV headers, numeric values, prevalence and delimiter selection."""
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

    assert 'ave 2' in run('\ufeff"ID",value\nx,1\ny,3\n', '-Q', '-j', '-c', '2')
    text = '"ID",unquoted,"last"\nx,"1",2\ny,3,"4"\n'
    for flags in [('-Q',), ('-i', 'comma'), ('-y', 'comma')]:
        output = run(text, *flags, '-j', '-c', '2,3')
        assert 'unquoted 2 values' in output and 'ave 2' in output
        assert 'last 2 values' in output and 'ave 3' in output
    assert 'last 2 values' in run(text, '-Q', '-d', 'last')
    output = run('ID,"value,one"\nx,1\ny,3\n', '-Q', '-d', 'value,one')
    assert 'value,one 2 values' in output and 'ave 2' in output
    output = run('ID,"a""b"\nx,1\ny,3\n', '-Q', '-d', 'a"b')
    assert 'a"b 2 values' in output
    output = run('ID,value,"count"\nx,"1","1"\ny,"9","3"\n',
                 '-Q', '-j', '-c', '2', '-h', 'count')
    assert '4 values' in output and 'ave 7' in output
    output = run('ID\tvalue\nx\t1\ny\t3\n', '-t', '-j', '-c', '2', stdin=True)
    assert 'ave 2' in output
    output = run('ID;value\nx;"1"\ny;"3"\n', '-Q', '-i', ';', '-j', '-c', '2')
    assert 'ave 2' in output
    # Skip an unrelated quoted text column without shifting the numeric column.
    assert 'ave 2' in run('ID,note,value\nx,"a,b",1\ny,"c,d",3\n', '-Q', '-j', '-c', '3')
    for text in ['ID,value\nx,"unfinished\n', 'ID,value\nx,"1"extra\n']:
        run(text, '-Q', '-j', '-c', '2', success=False)
    assert 'ave 2' in run('ID value\nx 1\ny 3\n', '-j', '-c', '2')
print('CSV statistics use consistent header, data and prevalence parsing')
