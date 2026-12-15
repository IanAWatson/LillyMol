#!/usr/bin/env python3
"""Standard-library tests for the generator driver's execution and collection."""
import base64
import contextlib
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

HOME = Path(__file__).resolve().parents[3]
SCRIPT = HOME / 'contrib/bin/generate_molecules.py'
spec = importlib.util.spec_from_file_location('generate_molecules', SCRIPT)
driver = importlib.util.module_from_spec(spec)
spec.loader.exec_module(driver)


class DriverTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='generator tests ')
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        (self.root / 'prepared_start.smi').write_text('C LMSTART000000001\n')
        driver.save(self.root / 'parents.json', {'LMSTART000000001': 'parent with spaces'})
        self.manifest = dict(checksum_algorithm=driver.CHECKSUM_ALGORITHM, home=str(HOME), bindir=str(HOME / 'bin/Linux'), python=sys.executable,
                             resources={}, jobs={}, filters=[], tools={}, provenance='methods',
                             include_start=False, prefix='TEST', dedup_threads=1,
                             parallel_min_records=1000,
                             prepared_checksum=driver.checksum(self.root / 'prepared_start.smi'))

    def save_manifest(self):
        driver.save(self.root / 'manifest.json', self.manifest)

    def fake_completed_job(self, name, all_records, accepted_records):
        self.manifest['jobs'][name] = {}
        directory = self.root / name
        directory.mkdir()
        label = driver.token([name, 'LMSTART000000001', False])
        for file, rows in [('products.smi', all_records), ('accepted.smi', accepted_records)]:
            (directory / file).write_text(''.join(f'{smi} {label}\n' for smi in rows))
        return directory

    def finish_markers(self):
        self.save_manifest()
        for name in self.manifest['jobs']:
            directory = self.root / name
            driver.save(directory / 'complete.json',
                        dict(checksum_algorithm=driver.CHECKSUM_ALGORITHM, manifest_checksum=driver.checksum(self.root / 'manifest.json'),
                             outputs={x: driver.checksum(directory / x)
                                      for x in ('products.smi', 'accepted.smi')}))

    @staticmethod
    def exact_string_group(manifest, directory, source, output):
        # Only bookkeeping is under test here; real executable tests exercise
        # structural equivalence. This fake groups identical SMILES strings.
        groups = {}
        for smi, name in driver.records(directory / source):
            groups.setdefault(smi, []).append(name)
        (directory / output).write_text(''.join(f'{smi} {"|".join(names)}\n'
                                                for smi, names in groups.items()))

    def test_ring_exemption_retains_other_discoveries_and_excludes_start(self):
        self.fake_completed_job('minor_changes', ['C', 'CC', 'CCC'], [])
        self.fake_completed_job('ring_replacement', ['C', 'CC'], ['C', 'CC'])
        self.finish_markers()
        with patch.object(driver, 'group', self.exact_string_group), contextlib.redirect_stdout(io.StringIO()):
            driver.collect(self.root)
        rows = list(driver.records(self.root / 'final/molecules.smi'))
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0], ('CC', 'TEST000000001 minor_changes,ring_replacement'))
        provenance = json.loads((self.root / 'final/provenance.jsonl').read_text())
        self.assertEqual({x['method'] for x in provenance['origins']},
                         {'minor_changes', 'ring_replacement'})
        for origin in provenance['origins']:
            self.assertEqual(origin['parent_id'], 'LMSTART000000001')
            self.assertEqual(origin['parent'], 'parent with spaces')
        # Completion is idempotent and detects later corruption.
        with contextlib.redirect_stdout(io.StringIO()):
            driver.collect(self.root)
        (self.root / 'final/molecules.smi').write_text('corrupted\n')
        with self.assertRaisesRegex(RuntimeError, 'changed since completion'):
            driver.collect(self.root)

    def test_unknown_parents_are_omitted_from_compact_json(self):
        directory = self.fake_completed_job('minor_changes', ['CC'], ['CC'])
        label = driver.token(['minor_changes', '', False])
        for filename in ('products.smi', 'accepted.smi'):
            (directory / filename).write_text(f'CC {label}\n')
        self.finish_markers()
        with patch.object(driver, 'group', self.exact_string_group), contextlib.redirect_stdout(io.StringIO()):
            driver.collect(self.root)
        line = (self.root / 'final/provenance.jsonl').read_text()
        self.assertEqual(json.loads(line), {'id': 'TEST000000001',
                                           'origins': [{'method': 'minor_changes'}]})
        self.assertNotIn(': ', line)
        self.assertNotIn('null', line)

    def test_collect_refuses_missing_and_changed_jobs(self):
        directory = self.fake_completed_job('minor_changes', ['CC'], ['CC'])
        self.save_manifest()
        with self.assertRaisesRegex(RuntimeError, 'Incomplete jobs'):
            driver.collect(self.root)
        self.finish_markers()
        (directory / 'accepted.smi').write_text('CCC altered\n')
        with self.assertRaisesRegex(RuntimeError, 'changed since completion'):
            driver.collect(self.root)

    def test_upstream_pipeline_failure_is_not_hidden(self):
        with self.assertRaisesRegex(RuntimeError, 'Pipeline failed'):
            driver.pipeline([[sys.executable, '-c', 'print("CC x"); raise SystemExit(7)'],
                             [sys.executable, '-c', 'import sys; print(sys.stdin.read())']],
                            self.root, 'partial.smi', self.manifest)

    def test_empty_pipeline_is_successful(self):
        driver.pipeline([[sys.executable, '-c', 'pass']], self.root, 'empty.smi', self.manifest)
        self.assertEqual((self.root / 'empty.smi').read_bytes(), b'')

    def test_parent_extraction_is_restricted_to_supported_adapters(self):
        self.manifest['provenance'] = 'parents'
        self.save_manifest()
        for method, expected in [('minor_changes', 'LMSTART000000001'),
                                 ('medchem_wizard', 'LMSTART000000001'),
                                 ('safe_generate', '')]:
            out = io.StringIO()
            with patch('sys.stdin', io.StringIO('CC LMSTART000000001.5\n')), contextlib.redirect_stdout(out):
                driver.tag_stream(self.root, method)
            _, label = out.getvalue().split()
            self.assertEqual(driver.untoken(label), [method, expected, False])

    def test_provenance_tokens_are_short_lossless_and_distinct(self):
        values = [(method, parent, accepted) for method in driver.METHOD_CODES
                  for parent in ['', 'LMSTART000000001', 'LMSTART000000042', 'LMSTART999999999']
                  for accepted in [False, True]]
        encoded = [driver.token(value) for value in values]
        self.assertEqual(len(encoded), len(set(encoded)))
        for value, compact in zip(values, encoded):
            self.assertEqual(driver.untoken(compact), list(value))
        self.assertEqual(driver.token(['minor_changes', '', False]), 'mc:0:0')
        self.assertEqual(driver.token(['minor_changes', 'LMSTART000000042', True]), 'mc:42:1')
        legacy = base64.urlsafe_b64encode(b'["minor_changes","LMSTART000000042",true]').decode()
        self.assertEqual(driver.untoken(legacy), ['minor_changes', 'LMSTART000000042', True])

    def test_checksums_are_64_bits_and_detect_file_changes(self):
        path = self.root / 'checksum.txt'
        path.write_text('before')
        before = driver.checksum(path)
        self.assertRegex(before, r'^[0-9a-f]{16}$')
        self.assertEqual(before, hashlib.blake2b(b'before', digest_size=8).hexdigest())
        path.write_text('after')
        self.assertNotEqual(before, driver.checksum(path))

    def test_legacy_sha256_manifest_and_completion_are_readable(self):
        prepared = self.root / 'prepared_start.smi'
        manifest = dict(prepared_sha256=hashlib.sha256(prepared.read_bytes()).hexdigest(), resources={})
        driver.verify(manifest, self.root)
        driver.save(self.root / 'complete.json', dict(manifest_sha256='legacy-signature',
                    outputs={'prepared_start.smi': manifest['prepared_sha256']}))
        self.assertTrue(driver.complete(self.root, 'legacy-signature'))
        prepared.write_text('CC changed\n')
        with self.assertRaisesRegex(RuntimeError, 'changed since completion'):
            driver.complete(self.root, 'legacy-signature')

    def test_prepare_allows_existing_directory_with_config_input_and_notes(self):
        root = self.root / 'existing work'
        root.mkdir()
        originals = {'config.json': '{}\n', 'start.smi': 'CC input\n', 'notes.txt': 'keep me\n'}
        for name, text in originals.items():
            (root / name).write_text(text)
        warning = io.StringIO()
        with contextlib.redirect_stderr(warning), driver.prepare_directory(root):
            self.assertTrue((root / '.prepare.lock').is_file())
        self.assertIn('warning: using existing run directory', warning.getvalue())
        self.assertFalse((root / '.prepare.lock').exists())
        self.assertEqual({x.name: x.read_text() for x in root.iterdir()}, originals)

    def test_prepare_creates_a_new_directory_and_cleans_lock_after_failure(self):
        root = self.root / 'new parent' / 'new run'
        warning = io.StringIO()
        with self.assertRaisesRegex(RuntimeError, 'interrupted'):
            with contextlib.redirect_stderr(warning), driver.prepare_directory(root):
                raise RuntimeError('interrupted')
        self.assertTrue(root.is_dir())
        self.assertFalse((root / '.prepare.lock').exists())
        self.assertEqual(warning.getvalue(), '')

    def test_prepare_refuses_prior_or_partial_run_without_changing_files(self):
        for name in ['manifest.json', 'driver.py', 'prepare.log', 'clean_start.smi',
                     'prepared_start.smi', 'parents.json.tmp', 'reference_3.gfp',
                     'minor_changes', 'ring_replacement', 'final']:
            with self.subTest(name=name):
                root = self.root / name.replace('.', '_')
                root.mkdir()
                path = root / name
                if name in driver.GENERATORS or name == 'final':
                    path.mkdir()
                else:
                    path.write_text('original content')
                with self.assertRaisesRegex(ValueError, 'previous or incomplete run') as error:
                    with driver.prepare_directory(root):
                        self.fail('Prior runs must not be accepted')
                self.assertIn(name, str(error.exception))
                self.assertEqual([x.name for x in root.iterdir()], [name])
                if path.is_file():
                    self.assertEqual(path.read_text(), 'original content')

    def test_prepare_refuses_concurrent_preparation_and_non_directory(self):
        root = self.root / 'concurrent'
        with driver.prepare_directory(root):
            with self.assertRaisesRegex(ValueError, 'preparation is already running'):
                with driver.prepare_directory(root):
                    self.fail('Concurrent preparation must not be accepted')
            self.assertTrue((root / '.prepare.lock').exists())
        path = self.root / 'a_file'
        path.write_text('retain')
        with self.assertRaisesRegex(ValueError, 'not a directory'):
            with driver.prepare_directory(path):
                self.fail('File must not be treated as a directory')
        self.assertEqual(path.read_text(), 'retain')

    def test_help_contains_a_valid_all_generator_configuration(self):
        result = subprocess.run([sys.executable, str(SCRIPT), '--help'],
                                capture_output=True, text=True, timeout=10)
        self.assertEqual(result.returncode, 0, result.stderr)
        example = result.stdout.split('Example configuration enabling all generators', 1)[1]
        config, _ = json.JSONDecoder().raw_decode(example[example.index('{'):])
        self.assertEqual(config['generators'], list(driver.GENERATORS))
        self.assertEqual(driver.validate_generators(config['generators']), list(driver.GENERATORS))
        self.assertIn('--config all_generators.json --input start.smi --run-dir generated', result.stdout)
        self.assertIn('one is built from the starting set', result.stdout)

    def test_generator_errors_identify_unknown_and_duplicate_names(self):
        with self.assertRaises(ValueError) as error:
            driver.validate_generators(['medchemwizard', 'minor_changes', 'minor_changes'])
        message = str(error.exception)
        self.assertIn("unknown generator name: 'medchemwizard'", message)
        self.assertIn("did you mean 'medchem_wizard'?", message)
        self.assertIn("duplicate generator name: 'minor_changes'", message)
        self.assertIn('Example: "generators": ["minor_changes", "medchem_wizard"]', message)
        for name in driver.GENERATORS:
            self.assertIn(name, message)

    def test_generator_errors_handle_empty_wrong_type_and_nonstring_entries(self):
        for value, expected in [([], 'array is empty'),
                                ('minor_changes', 'expected a JSON array'),
                                (None, 'expected a JSON array'),
                                (['minor_changes', 42], 'generators[1] must be a string'),
                                ([{'name': 'minor_changes'}], 'generators[0] must be a string')]:
            with self.subTest(value=value):
                with self.assertRaisesRegex(ValueError, expected.replace('[', r'\[').replace(']', r'\]')):
                    driver.validate_generators(value)
        self.assertEqual(driver.validate_generators(list(driver.GENERATORS)), list(driver.GENERATORS))

    def test_option_strings_preserve_smarts_quoted_paths_and_literal_shell_text(self):
        value = "-s '[#6;H>0]' -C '/data/project files/config.textproto' -Y '$HOME'"
        self.assertEqual(driver.option_arguments(value, 'options.minor_changes'),
                         ['-s', '[#6;H>0]', '-C', '/data/project files/config.textproto', '-Y', '$HOME'])
        self.assertEqual(driver.option_arguments('-EC3 -MK', 'filters[0].make'), ['-EC3', '-MK'])
        self.assertEqual(driver.option_arguments('-F "tag=one with spaces"',
                                                'filters[0].distance_options'),
                         ['-F', 'tag=one with spaces'])
        self.assertEqual(driver.option_arguments('', 'options.minor_changes'), [])

    def test_option_arrays_are_not_split_again(self):
        value = ['-C', '/data/project files/config.textproto', '-s', '[#6]']
        self.assertEqual(driver.option_arguments(value, 'options.minor_changes'), value)
        self.assertIsNot(driver.option_arguments(value, 'options.minor_changes'), value)

    def test_invalid_option_values_have_field_context(self):
        for value in [7, None, ['-M', 100], {'-M': '100'}, "-s '[#6]"]:
            with self.subTest(value=value):
                with self.assertRaisesRegex(ValueError, r'options\.minor_changes'):
                    driver.option_arguments(value, 'options.minor_changes')

    def test_substituent_database_fallback_matches_lookup_profile(self):
        filename, stages = driver.substituent_database('/bin/substituent_identification', None,
                                                      ['-s', '[R]-*', '-P', 'UST:AY', '-f'])
        self.assertEqual(filename, 'start.bdb')
        self.assertEqual(len(stages), 1)
        argv = stages[0]['argv']
        self.assertEqual(argv[argv.index('-R') + 1], '5')
        self.assertEqual(argv[argv.index('-w') + 1], '1')
        self.assertEqual(argv[argv.index('-M') + 1], '12')
        self.assertEqual(argv[argv.index('-P') + 1], 'UST:AY')
        self.assertIn('-f', argv)
        self.assertIn('dbproto', argv)
        self.assertEqual(argv[-1], '../prepared_start.smi')
        self.assertEqual(stages[0]['outputs'], ['start.bdb'])

    def test_supplied_substituent_database_is_never_built(self):
        filename, stages = driver.substituent_database('/bin/substituent_identification',
                                                     '/db/library with spaces.bdb', [])
        self.assertEqual(filename, '/db/library with spaces.bdb')
        self.assertEqual(stages, [])

    def test_failed_job_cannot_publish_completion_and_can_retry(self):
        shutil.copyfile(SCRIPT, self.root / 'driver.py')
        passthrough = self.root / 'passthrough'
        passthrough.write_text(f'#!{sys.executable}\nimport sys\nsys.stdout.write(sys.stdin.read())\n')
        passthrough.chmod(0o755)
        self.manifest['tools'] = {'fileconv': str(passthrough), 'unique_molecules': str(passthrough)}
        build = [sys.executable, '-c',
                 'from pathlib import Path; p=Path("start.bdb"); '
                 'assert not p.exists(); p.write_text("fresh database")']
        self.manifest['jobs'] = {'minor_changes': dict(preparation=[dict(
                  argv=build, stdout='build.stdout', outputs=['start.bdb'])],
                  argv=[sys.executable, '-c', 'print("CC LMSTART000000001.0"); raise SystemExit(4)'])}
        (self.root / 'minor_changes').mkdir()
        self.save_manifest()
        with self.assertRaisesRegex(RuntimeError, 'Pipeline failed'):
            driver.job(self.root, 'minor_changes')
        self.assertFalse((self.root / 'minor_changes/complete.json').exists())
        self.assertFalse((self.root / 'minor_changes/running.lock').exists())
        self.assertTrue((self.root / 'minor_changes/start.bdb').exists())
        self.manifest['jobs']['minor_changes']['argv'] = [sys.executable, '-c', 'pass']
        self.save_manifest()
        driver.job(self.root, 'minor_changes')
        self.assertTrue((self.root / 'minor_changes/complete.json').exists())
        status = json.loads((self.root / 'minor_changes/complete.json').read_text())
        self.assertIn('start.bdb', status['outputs'])
        self.assertEqual((self.root / 'minor_changes/accepted.smi').stat().st_size, 0)


if __name__ == '__main__':
    unittest.main()
