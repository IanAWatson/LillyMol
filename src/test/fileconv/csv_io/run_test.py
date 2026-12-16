#!/usr/bin/env python3
"""Exercise shared CSV decoding and CXSMILES preservation through fileconv."""
import csv
import io
from pathlib import Path
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
with tempfile.TemporaryDirectory(prefix='csv input ') as temp:
    root = Path(temp)

    def run(files, *options, success=True, stdin=None):
        result = subprocess.run([str(exe), *options, '-o', 'smi', '-S', '-', *map(str, files)],
                                input=stdin, capture_output=True, text=True, timeout=30)
        assert (result.returncode == 0) == success, (result.returncode, result.stderr)
        return result

    source = root / 'quoted.csv'
    buffer = io.StringIO(newline='')
    writer = csv.writer(buffer)
    writer.writerow(['ID', 'SMILES', 'other'])
    writer.writerow(['id,"quoted"', 'CC |&1:0,1|', 'extra,field'])
    writer.writerow(['second', 'CO', ''])
    source.write_bytes(b'\xef\xbb\xbf' + buffer.getvalue().encode())
    result = run([source], '-i', 'csvsminam=SMILES', '-i', 'csvidnam=ID')
    assert result.stdout.splitlines() == ['CC id,"quoted"', 'CO second'], result.stdout
    result = run(['-'], '-i', 'csv', '-i', 'csvsminam=SMILES', '-i', 'csvidnam=ID',
                 stdin=source.read_text())
    assert result.stdout.splitlines() == ['CC id,"quoted"', 'CO second']

    for header in ['SMILES,OTHER', 'OTHER,ID', 'SMILES,SMILES,ID', 'SMILES,ID,ID']:
        broken = root / 'header.csv'
        broken.write_text(header + '\nCC,id\n')
        run([broken], '-i', 'csvsminam=SMILES', '-i', 'csvidnam=ID', success=False)

    # A second file must resolve the names afresh, rather than silently reuse
    # column numbers from the preceding file.
    second = root / 'second.csv'
    second.write_text('SMILES,ID\nCN,third\n')
    result = run([source, second], '-i', 'csvsminam=SMILES', '-i', 'csvidnam=ID')
    assert result.stdout.splitlines()[-1] == 'CN third'
    second.write_text('OTHER,ID\nCN,third\n')
    run([source, second], '-i', 'csvsminam=SMILES', '-i', 'csvidnam=ID', success=False)

    # The writer must protect commas and quotes in the identifier.
    stem = root / 'roundtrip'
    result = subprocess.run([str(exe), '-i', 'csvsminam=SMILES', '-i', 'csvidnam=ID',
                             '-o', 'csv', '-S', str(stem), str(source)],
                            capture_output=True, text=True, timeout=30)
    assert result.returncode == 0, result.stderr
    with stem.with_suffix('.csv').open(newline='') as stream:
        assert list(csv.reader(stream)) == [
            ['SMILES', 'ID'], ['CC', 'id,"quoted"'], ['CO', 'second']]

    broken = root / 'data.csv'
    for text in ['SMILES,ID\n"CC"extra,id\n', 'SMILES,ID\n"CC\ncontinued",id\n',
                 'SMILES,ID\nCC\n']:
        broken.write_text(text)
        run([broken], '-i', 'csvidcol=2', success=False)

    # Only the inspected prefix is validated for selective column input.
    broken.write_text('SMILES,ID,unused\nCC,id,"unfinished\n')
    assert run([broken]).stdout == 'CC id\n'
    run([broken], '-i', 'csvallcol', success=False)

print('CSV quoting, identifiers, CXSMILES, stdin and error handling pass')
