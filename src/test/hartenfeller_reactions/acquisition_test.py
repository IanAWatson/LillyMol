#!/usr/bin/env python3
"""Acquisition bookkeeping tests; no upstream templates or network needed."""
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

HOME = Path(__file__).resolve().parents[3]
SCRIPT = HOME / 'contrib/bin/fetch_hartenfeller_reactions.py'
spec = importlib.util.spec_from_file_location('fetch_hartenfeller_reactions', SCRIPT)
fetch = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fetch)


def row(index=1, sidechain='CN'):
    return dict(id=index, name='{Example / reaction}',
                smirks='[C:1].[N:2]>>[C:1][N:2]',
                educt1_smiles='C', educt2_smiles=sidechain)


class AcquisitionTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='hartenfeller tests ')
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)

    def test_spreadsheet_validation_and_original_strings(self):
        values = [[row(i)[name] for name in fetch.COLUMNS] for i in range(1, 59)]
        table = [fetch.COLUMNS, *values]
        sheet = SimpleNamespace(nrows=len(table), row_values=lambda i: table[i])
        book = SimpleNamespace(sheet_by_index=lambda i: sheet)
        xlrd = SimpleNamespace(open_workbook=lambda path: book)
        with patch.dict(sys.modules, xlrd=xlrd):
            result = fetch.read_spreadsheet(self.root / 'input.xls')
            self.assertEqual(len(result), 58)
            self.assertEqual(result[0], row())
            self.assertEqual(result[-1]['id'], 58)
            table[0] = ['wrong']
            with self.assertRaisesRegex(ValueError, 'columns'):
                fetch.read_spreadsheet(self.root / 'input.xls')
            table[0] = fetch.COLUMNS
            sheet.nrows = 58
            with self.assertRaisesRegex(ValueError, 'Expected 58'):
                fetch.read_spreadsheet(self.root / 'input.xls')

    def test_collection_and_quoted_example(self):
        fetch.write_collection(self.root, [row(), row(2, sidechain='')])
        self.assertEqual(json.loads((self.root / 'reactions.json').read_text())[0], row())
        directory = self.root / fetch.reaction_directory(row())
        executable = self.root / 'fake trxn'
        executable.write_text('#!/usr/bin/env python3\nimport json,sys\nprint(json.dumps(sys.argv[1:]))\n')
        executable.chmod(0o755)
        result = subprocess.run([str(directory / 'example.sh')], env=dict(os.environ, TRXN=str(executable)),
                                capture_output=True, text=True, check=True)
        args = json.loads(result.stdout)
        self.assertEqual(args[:2], ['-K', 'F:reaction.smirks'])
        self.assertEqual(args[-2:], ['scaffold.smi', 'sidechain.smi'])
        directory = self.root / fetch.reaction_directory(row(2))
        self.assertFalse((directory / 'sidechain.smi').exists())
        self.assertNotIn('sidechain.smi', fetch.example_command('trxn', row(2, sidechain='')))

    def test_offline_acquisition_and_refuse_overwrite(self):
        source = self.root / 'original.xls'
        source.write_bytes(b'original spreadsheet bytes')
        out = self.root / 'collection'
        out.mkdir()
        with patch.object(fetch, 'read_spreadsheet', return_value=[row()]), \
             patch.object(fetch, 'download', side_effect=AssertionError('offline')):
            fetch.acquire(out, source)
        self.assertEqual((out / fetch.SPREADSHEET).read_bytes(), source.read_bytes())
        self.assertIn('not revalidated', json.loads((out / 'SOURCE.json').read_text())['note'])
        with self.assertRaisesRegex(ValueError, 'new or empty'):
            fetch.acquire(out, source)

    def test_failed_extraction_does_not_publish_partial_collection(self):
        source = self.root / 'bad.xls'
        source.write_bytes(b'bad')
        out = self.root / 'collection'
        with patch.object(fetch, 'read_spreadsheet', side_effect=ValueError('bad sheet')):
            with self.assertRaisesRegex(ValueError, 'bad sheet'):
                fetch.acquire(out, source)
        self.assertFalse(out.exists())

    def test_download_checksum_and_metadata(self):
        data = b'original bytes'
        metadata = dict(license={'name': 'CC BY-NC 4.0'}, files=[dict(
            name=fetch.SPREADSHEET, download_url='https://example.test/data',
            computed_md5=hashlib.md5(data).hexdigest())])
        out = self.root / 'collection'
        with patch.object(fetch, 'download', side_effect=[json.dumps(metadata).encode(), data]), \
             patch.object(fetch, 'read_spreadsheet', return_value=[row()]):
            fetch.acquire(out)
        provenance = json.loads((out / 'SOURCE.json').read_text())
        self.assertEqual(provenance['license']['name'], 'CC BY-NC 4.0')
        self.assertEqual(provenance['downloaded_sha256'], hashlib.sha256(data).hexdigest())
        metadata['files'][0]['computed_md5'] = 'bad'
        with patch.object(fetch, 'download', side_effect=[json.dumps(metadata).encode(), data]):
            with self.assertRaisesRegex(ValueError, 'checksum'):
                fetch.acquire(self.root / 'failed')
        self.assertFalse((self.root / 'failed').exists())

    def test_native_audit_override(self):
        rows = [row(1), row(2)]
        fetch.write_collection(self.root, rows)
        native = self.root / 'native'
        native.mkdir()
        proto = native / '01_example.textproto'
        proto.write_text('native reaction fixture')
        executable = self.root / 'trxn'
        executable.write_text('fake executable')
        executable.chmod(0o755)
        commands = []
        def run(command, cwd, stdout, stderr, timeout):
            commands.append(command)
            stdout.write('CN example\n')
            return SimpleNamespace(returncode=0)
        with patch.object(fetch.subprocess, 'run', side_effect=run):
            counts = fetch.validate(self.root, rows, executable, 1, native)
        self.assertEqual(counts['produced_products'], 2)
        self.assertEqual(commands[0][1:3], ['-P', str(proto)])
        self.assertEqual(commands[1][1:3], ['-K', 'F:reaction.smirks'])
        report = json.loads((self.root / 'validation.json').read_text())['results']
        self.assertEqual([r['format'] for r in report], ['textproto', 'smirks'])
        self.assertEqual(report[0]['reaction_sha256'], hashlib.sha256(proto.read_bytes()).hexdigest())
        (native / '01_duplicate.textproto').write_text('duplicate')
        with self.assertRaisesRegex(ValueError, 'Multiple native'):
            fetch.validate(self.root, rows, executable, 1, native)
        with self.assertRaisesRegex(ValueError, 'not found'):
            fetch.validate(self.root, rows, executable, 1, self.root / 'missing')

    def test_validation_records_failure_empty_and_timeout(self):
        rows = [row(i) for i in range(1, 5)]
        fetch.write_collection(self.root, rows)
        executable = self.root / 'trxn'
        executable.write_text('fake executable')
        executable.chmod(0o755)
        def run(command, cwd, stdout, stderr, timeout):
            index = int(cwd.name[:2])
            if index == 4:
                raise subprocess.TimeoutExpired(command, timeout)
            if index in (1, 3):
                stdout.write('CN example\n')
            return SimpleNamespace(returncode=-6 if index == 3 else 0)
        with patch.object(fetch.subprocess, 'run', side_effect=run):
            counts = fetch.validate(self.root, rows, executable, 1)
        self.assertEqual(dict(counts), dict(produced_products=1, no_products=1, failed=1, timeout=1))
        report = json.loads((self.root / 'validation.json').read_text())
        self.assertEqual(report['results'][2]['returncode'], -6)
        self.assertTrue((self.root / 'compatibility.tsv').exists())


if __name__ == '__main__':
    unittest.main()
