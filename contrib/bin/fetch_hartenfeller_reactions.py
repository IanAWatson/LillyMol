#!/usr/bin/env python3
"""Acquire the original 58 Hartenfeller reactions and optionally audit with trxn.

The upstream supporting information is labelled CC BY-NC 4.0. Downloaded
reaction definitions are kept outside the LillyMol distribution by default.
"""
import argparse
from collections import Counter
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
from urllib.error import URLError
from urllib.request import Request, urlopen

SOURCE_API = 'https://api.figshare.com/v2/articles/2568199'
SOURCE_PAGE = 'https://acs.figshare.com/articles/dataset/2568199'
SPREADSHEET = 'ci200379p_si_003.xls'
PDF_API = 'https://api.figshare.com/v2/articles/2568208'
COLUMNS = ['name', 'smirks', 'educt1_smiles', 'educt2_smiles']
TRXN_OPTIONS = shlex.split('-J rmsmkele -m each -M all -z i -V . -o usmi -S -')


def download(url):
    request = Request(url, headers={'User-Agent': 'LillyMol Hartenfeller acquisition'})
    with urlopen(request, timeout=60) as response:
        return response.read()


def read_spreadsheet(path):
    try:
        import xlrd
    except ImportError as exc:
        raise ValueError('Reading the original .xls requires xlrd: uv pip install xlrd '
                         '(or python -m pip install xlrd)') from exc
    sheet = xlrd.open_workbook(str(path)).sheet_by_index(0)
    if sheet.row_values(0) != COLUMNS:
        raise ValueError('Unexpected spreadsheet columns; expected ' + repr(COLUMNS))
    rows = []
    for index in range(1, sheet.nrows):
        values = sheet.row_values(index)
        if not any(values):
            continue
        if len(values) != 4 or not all(isinstance(v, str) for v in values):
            raise ValueError(f'Invalid spreadsheet row {index + 1}')
        row = dict(zip(COLUMNS, values))
        if not all(row[k] for k in ('name', 'smirks', 'educt1_smiles')):
            raise ValueError(f'Missing reaction or example in row {index + 1}')
        if row['smirks'].count('>>') != 1:
            raise ValueError(f'Invalid reaction arrow in row {index + 1}')
        row['id'] = len(rows) + 1
        rows.append(row)
    if len(rows) != 58:
        raise ValueError(f'Expected 58 reactions, found {len(rows)}')
    return rows


def reaction_directory(row):
    name = re.sub(r'[^A-Za-z0-9]+', '_', row['name']).strip('_').lower()
    return f"{row['id']:02d}_{name}"


def example_command(executable, row, native_file=None):
    reaction = ['-P', str(native_file)] if native_file else ['-K', 'F:reaction.smirks']
    command = [str(executable), *reaction, *TRXN_OPTIONS, 'scaffold.smi']
    if row['educt2_smiles']:
        command.append('sidechain.smi')
    return command


def write_collection(root, rows):
    (root / 'reactions.json').write_text(json.dumps(rows, indent=2) + '\n')
    with (root / 'reactions.tsv').open('w', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(['id', *COLUMNS])
        for row in rows:
            writer.writerow([row['id'], *(row[c] for c in COLUMNS)])
    for row in rows:
        directory = root / reaction_directory(row)
        directory.mkdir()
        (directory / 'reaction.smirks').write_text(row['smirks'] + '\n')
        (directory / 'scaffold.smi').write_text(row['educt1_smiles'] + ' scaffold\n')
        if row['educt2_smiles']:
            (directory / 'sidechain.smi').write_text(row['educt2_smiles'] + ' sidechain\n')
        # TRXN may be an absolute executable path; all reaction and example paths
        # are resolved beside this script, including paths containing spaces.
        arguments = shlex.join(example_command('TRXN_PLACEHOLDER', row)[1:])
        script = directory / 'example.sh'
        script.write_text('#!/usr/bin/env bash\nset -euo pipefail\n'
                          'cd -- "$(dirname -- "$0")"\n'
                          'exec "${TRXN:-trxn}" ' + arguments + '\n')
        script.chmod(0o755)


def validate(root, rows, executable, timeout, native_directory=None):
    executable = shutil.which(str(executable))
    if executable is None:
        raise ValueError('Cannot find trxn; use --trxn /path/to/trxn')
    executable = str(Path(executable).resolve())
    if native_directory is not None:
        native_directory = Path(native_directory).resolve()
        if not native_directory.is_dir():
            raise ValueError('Native reaction directory not found: ' + str(native_directory))
    results = []
    for row in rows:
        native_file = None
        if native_directory is not None:
            matches = list(native_directory.glob(f"{row['id']:02d}_*.textproto"))
            if len(matches) > 1:
                raise ValueError(f"Multiple native reactions for ID {row['id']}")
            if matches:
                native_file = matches[0]
        directory = root / reaction_directory(row)
        with (directory / 'products.smi').open('w') as out, \
             (directory / 'stderr.log').open('w') as err:
            try:
                run = subprocess.run(example_command(executable, row, native_file), cwd=directory,
                                     stdout=out, stderr=err, timeout=timeout)
                rc = run.returncode
            except subprocess.TimeoutExpired:
                rc = 'timeout'
        with (directory / 'products.smi').open() as stream:
            count = sum(bool(line.strip()) for line in stream)
        status = ('timeout' if rc == 'timeout' else 'failed' if rc != 0 else
                  'produced_products' if count else 'no_products')
        reaction_file = native_file or directory / 'reaction.smirks'
        results.append(dict(id=row['id'], name=row['name'], status=status,
                            returncode=rc, products=count,
                            format='textproto' if native_file else 'smirks',
                            reaction_file=str(reaction_file),
                            reaction_sha256=hashlib.sha256(reaction_file.read_bytes()).hexdigest()))
    with (root / 'compatibility.tsv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(results[0]),
                                delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(results)
    (root / 'validation.json').write_text(json.dumps(dict(
        trxn=executable, trxn_sha256=hashlib.sha256(Path(executable).read_bytes()).hexdigest(),
        results=results), indent=2) + '\n')
    return Counter(row['status'] for row in results)


def acquire(output, spreadsheet=None, include_pdf=False):
    output = Path(output).resolve()
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        raise ValueError('Output directory must be new or empty: ' + str(output))
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.hartenfeller-', dir=output.parent) as staging:
        root = Path(staging) / 'collection'
        root.mkdir()
        if spreadsheet:
            shutil.copyfile(spreadsheet, root / SPREADSHEET)
            provenance = dict(source=SOURCE_PAGE, resource_doi='10.1021/ci200379p',
                              local_spreadsheet=str(Path(spreadsheet).resolve()),
                              note='Local spreadsheet; source identity and license not revalidated online.')
        else:
            provenance = json.loads(download(SOURCE_API))
            files = [f for f in provenance['files'] if f['name'] == SPREADSHEET]
            if len(files) != 1:
                raise ValueError('Original spreadsheet not found in publisher metadata')
            data = download(files[0]['download_url'])
            if hashlib.md5(data).hexdigest() != files[0]['computed_md5']:
                raise ValueError('Downloaded spreadsheet checksum mismatch')
            (root / SPREADSHEET).write_bytes(data)
        provenance['downloaded_sha256'] = hashlib.sha256((root / SPREADSHEET).read_bytes()).hexdigest()
        (root / 'SOURCE.json').write_text(json.dumps(provenance, indent=2) + '\n')
        if include_pdf:
            metadata = json.loads(download(PDF_API))
            for item in metadata['files']:
                if item['name'].endswith('.pdf'):
                    (root / Path(item['name']).name).write_bytes(download(item['download_url']))
            (root / 'PDF_SOURCE.json').write_text(json.dumps(metadata, indent=2) + '\n')
        rows = read_spreadsheet(root / SPREADSHEET)
        write_collection(root, rows)
        (root / 'README.txt').write_text(
            'Hartenfeller et al., JCIM 2011, 51, 3093-3098. DOI: 10.1021/ci200379p\n'
            '58 original reaction templates, names and example reactants, without adaptations.\n'
            'Publisher metadata labels the supporting information CC BY-NC 4.0.\n'
            'https://creativecommons.org/licenses/by-nc/4.0/\n'
            'See SOURCE.json for provenance. Local spreadsheets are not authenticated online.\n'
            'example.sh uses trxn from PATH or the TRXN environment variable.\n'
            'A product from an example is a smoke test, not general chemical validation.\n')
        os.replace(root, output)
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True, help='New or empty collection directory')
    parser.add_argument('--spreadsheet', type=Path, help='Use a local original .xls instead of downloading')
    parser.add_argument('--include-pdf', action='store_true', help='Also download the explanatory supporting PDF')
    parser.add_argument('--validate', action='store_true', help='Run all examples and write a compatibility report; nonzero exit if any fail or yield no products')
    parser.add_argument('--native-dir', type=Path, help='With --validate, use NN_*.textproto from this directory when available; otherwise original SMIRKS')
    parser.add_argument('--trxn', default='trxn', help='trxn executable for --validate (default: PATH)')
    parser.add_argument('--timeout', type=int, default=30, help='Seconds allowed per example (default: 30)')
    args = parser.parse_args(argv)
    if args.native_dir is not None and not args.validate:
        parser.error('--native-dir requires --validate')
    if args.timeout < 1:
        parser.error('--timeout must be positive')
    rows = acquire(args.output, args.spreadsheet, args.include_pdf)
    print(f'Prepared {len(rows)} original reactions in {args.output.resolve()}')
    if args.validate:
        counts = validate(args.output.resolve(), rows, args.trxn, args.timeout, args.native_dir)
        print('Example results: ' + ', '.join(f'{name}={count}' for name, count in sorted(counts.items())))
        return int(counts['produced_products'] != len(rows))
    return 0


if __name__ == '__main__':
    try:
        sys.exit(main())
    except (OSError, ValueError, URLError) as exc:
        print(f'fetch_hartenfeller_reactions: {exc}', file=sys.stderr)
        sys.exit(1)
