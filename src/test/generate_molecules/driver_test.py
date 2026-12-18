#!/usr/bin/env python3
"""Standard-library tests for the generator driver's execution and collection."""
import base64
import contextlib
import csv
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
    def test_formula_limit_native_options(self):
        for name in driver.FORMULA_LIMIT_GENERATORS:
            for maximum in (0, 1, 4, 4294967295):
                with self.subTest(generator=name, maximum=maximum):
                    original = ['-v', '-f', '8', '-f9']
                    expected = ['-v', '-f', str(maximum)]
                    if name == 'substituent_identification':
                        original = ['-v', '-f', '-Y', 'maxgen=20', '-Y', 'maxfdiff=8', '-Ymaxfdiff=9']
                        expected = ['-v', '-f', '-Y', 'maxgen=20', '-Y', f'maxfdiff={maximum}']
                    self.assertEqual(driver.formula_limit_options(name, original, maximum), expected)
                    self.assertEqual(driver.formula_limit_options(name, original, None), original)
        for name in ('random_molecular_permutations', 'ring_replacement_inexact'):
            original = ['-f', '17']
            self.assertEqual(driver.formula_limit_options(name, original, 4), original)
        self.assertEqual(driver.formula_limit_options('minor_changes', ['-v', '--'], 4),
                         ['-v', '-f', '4', '--'])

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

    def test_provenance_statistics(self):
        stats = driver.ProvenanceStatistics(['minor_changes', 'ring_replacement', 'safe_generate'])
        stats.add(['minor_changes', 'minor_changes'])
        stats.add(['minor_changes', 'ring_replacement'])
        stats.add(['minor_changes', 'ring_replacement', 'starting_set'])
        stats.add(['starting_set'])
        stats.write(self.root)
        def rows(name):
            with (self.root / name).open() as stream:
                return list(csv.DictReader(stream, delimiter='\t'))
        summary = {r['method']: r for r in rows(driver.REPORT_FILES[0])}
        self.assertEqual(summary['minor_changes']['products'], '3')
        self.assertEqual(summary['minor_changes']['exclusive'], '1')
        self.assertEqual(summary['minor_changes']['shared'], '2')
        self.assertEqual(summary['minor_changes']['percent_final'], '75.000')
        self.assertEqual(summary['safe_generate']['products'], '0')
        pairs = rows(driver.REPORT_FILES[1])
        self.assertEqual(len(pairs), 3)
        pair = pairs[0]
        self.assertEqual(pair['intersection'], '2')
        self.assertEqual(pair['percent_a'], '66.667')
        self.assertEqual(pair['percent_b'], '100.000')
        self.assertEqual(pair['jaccard'], '0.666667')
        self.assertEqual(sum(int(r['products']) for r in rows(driver.REPORT_FILES[2])), 4)
        with self.assertRaises(ValueError):
            stats.add(['unknown'])
        empty = driver.ProvenanceStatistics(['minor_changes'])
        empty.write(self.root)
        self.assertEqual(rows(driver.REPORT_FILES[0])[0]['percent_final'], '0.000')

    def test_report_existing_collection(self):
        self.fake_completed_job('minor_changes', ['CC', 'CCC'], ['CC', 'CCC'])
        self.finish_markers()
        with patch.object(driver, 'group', self.exact_string_group), contextlib.redirect_stdout(io.StringIO()):
            driver.collect(self.root)
        directory = self.root / 'final'
        expected = {name: (directory / name).read_bytes() for name in driver.REPORT_FILES}
        # Simulate an older completed run that has provenance but no reports.
        marker = json.loads((directory / 'complete.json').read_text())
        for name in driver.REPORT_FILES:
            marker['outputs'].pop(name)
            (directory / name).unlink()
        driver.save(directory / 'complete.json', marker)
        driver.report_provenance(self.root)
        self.assertEqual(expected, {name: (directory / name).read_bytes() for name in driver.REPORT_FILES})
        self.assertTrue(driver.complete(directory, driver.checksum(self.root / 'manifest.json')))
        self.assertFalse((self.root / 'collect.lock').exists())

    def test_report_without_provenance(self):
        self.manifest['provenance'] = 'none'
        self.save_manifest()
        with self.assertRaisesRegex(ValueError, 'unavailable'):
            driver.report_provenance(self.root)
        self.assertFalse((self.root / 'collect.lock').exists())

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

    def test_serial_and_parallel_grouping_ignore_structure_errors(self):
        for provenance in ('none', 'methods'):
            for parallel in (False, True):
                with self.subTest(provenance=provenance, parallel=parallel):
                    directory = self.root / f'group_{provenance}_{parallel}'
                    directory.mkdir()
                    (directory / 'combined.smi').write_text('CC record\n' * 4)
                    manifest = dict(self.manifest, provenance=provenance,
                                    dedup_threads=2 if parallel else 1,
                                    parallel_min_records=1)
                    manifest['tools'] = {name: '/bin/true' for name in
                                         ('unique_molecules', 'common_names',
                                          'unique_molecules_parallel.sh')}
                    captured = []

                    def pipeline(commands, cwd, output, manifest):
                        captured.extend(commands)
                        (cwd / ('grouped.smi' if parallel else output)).write_text('CC record\n')

                    with patch.object(driver, 'pipeline', side_effect=pipeline):
                        driver.group(manifest, directory, 'combined.smi', 'grouped.tmp.smi')
                    self.assertEqual(len(captured), 1)
                    command = captured[0]
                    self.assertIn(('-i', 'ICTE'), list(zip(command, command[1:])))
                    if parallel:
                        first = command.index('-msort')
                        second = command.index('-msort', first + 1)
                        self.assertEqual(command[first + 1:second], ['-i', 'ICTE'])
                        self.assertIn(('-i', 'ICTE'), list(zip(command[second + 1:], command[second + 2:])))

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


class RingListPreparationTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='ring library preparation ')
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.home = self.root / 'installation with spaces'
        self.bindir = self.home / 'bin'
        self.bindir.mkdir(parents=True)
        for name in ('fileconv', 'unique_molecules', 'common_names',
                     'unique_molecules_parallel.sh', 'msort_parallel',
                     'ring_replacement', 'ring_replacement_inexact', 'medchemwizard',
                     'minor_changes', 'sidechain_switcheroo', 'safe_generate',
                     'mol2SAFE', 'substituent_identification'):
            tool = self.bindir / name
            tool.write_text('#!/bin/sh\nexit 0\n')
            tool.chmod(0o755)
        for relative in ('contrib/bin/unique_molecules_parallel.rb',
                         'contrib/bin/lib/iwcmdline_v2.rb',
                         'contrib/bin/lib/parallel_support.rb'):
            path = self.home / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text('# test resource\n')
        for relative in ('data/MedchemWizard/REACTIONS',
                         'data/minor_changes/fragments.textproto',
                         'data/minor_changes/minor_changes.textproto'):
            path = self.home / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text('# test resource\n')
        folder = self.home / 'data/ring_replacement'
        folder.mkdir(parents=True)
        self.rings = [folder / 'rings_5a.smi', folder / 'rings_6a.smi']
        for path in self.rings:
            path.write_text('test ring data\n')
        self.source = self.root / 'input.smi'
        self.source.write_text('CC parent\n')

    def prepare(self, config, label, remove_chirality=None, native=False, max_formula_difference=None):
        from argparse import Namespace
        filename = self.root / (label + '.json')
        filename.write_text(json.dumps(config))
        args = Namespace(config=filename, home=self.home, bindir=self.bindir,
                         input=self.source, run_dir=self.root / label,
                         remove_chirality=remove_chirality, substituent_database=None,
                         max_formula_difference=max_formula_difference)

        self.preparation_commands = []

        def clean(commands, directory, output, manifest, **kwargs):
            self.preparation_commands.extend(commands)
            for command in commands:
                self.assertIn(('-i', 'ICTE'), list(zip(command, command[1:])))
            (directory / output).write_text(self.source.read_text())

        if native:
            with contextlib.redirect_stdout(io.StringIO()):
                return driver.prepare(args)
        with patch.object(driver, 'pipeline', side_effect=clean), contextlib.redirect_stdout(io.StringIO()):
            return driver.prepare(args)

    def test_formula_limit_applies_to_supported_jobs_and_is_saved(self):
        enabled = [n for n in driver.GENERATORS if n in driver.FORMULA_LIMIT_GENERATORS]
        enabled.append('ring_replacement_inexact')
        for index, (configured, override, expected) in enumerate(
                [(None, None, None), (4, None, 4), (8, 0, 0)]):
            config = {'generators': enabled}
            if configured is not None:
                config['max_formula_difference'] = configured
            root = self.prepare(config, f'formula_{index}', max_formula_difference=override)
            manifest = json.loads((root / 'manifest.json').read_text())
            self.assertEqual(manifest['max_formula_difference'], expected)
            for name, job in manifest['jobs'].items():
                argv = job['argv']
                if name == 'substituent_identification':
                    self.assertEqual(f'maxfdiff={expected}' in argv, expected is not None)
                    self.assertNotIn('-f', argv)
                    self.assertFalse(any(x.startswith('maxfdiff=')
                                         for x in job['preparation'][0]['argv']))
                else:
                    self.assertEqual('-f' in argv,
                                     expected is not None and name in driver.FORMULA_LIMIT_GENERATORS)
                    if '-f' in argv:
                        self.assertEqual(argv[argv.index('-f') + 1], str(expected))
                self.assertEqual(argv[-1], 'start.safe.smi' if name == 'safe_generate'
                                 else '../prepared_start.smi')

    def test_formula_config_validation_and_cutoff_one(self):
        for value in (-1, 1.5, True, '4', 4294967296):
            with self.subTest(value=value), self.assertRaisesRegex(ValueError, 'max_formula_difference'):
                self.prepare({'generators': ['minor_changes'], 'max_formula_difference': value},
                             'invalid_formula')
        for name in ('ring_replacement', 'minor_changes'):
            root = self.prepare({'generators': [name], 'max_formula_difference': 1}, name + '_one')
            argv = json.loads((root / 'manifest.json').read_text())['jobs'][name]['argv']
            self.assertEqual(argv[argv.index('-f') + 1], '1')

    def test_common_formula_limit_replaces_native_cutoffs_without_changing_database_mode(self):
        enabled = [n for n in driver.GENERATORS if n in driver.FORMULA_LIMIT_GENERATORS]
        options = {name: [*driver.DEFAULTS[name], '-f', '20'] for name in enabled}
        options['substituent_identification'] = [
            *driver.DEFAULTS['substituent_identification'], '-f', '-Y', 'maxfdiff=20']
        root = self.prepare({'generators': enabled, 'options': options,
                             'max_formula_difference': 4}, 'replace_formula')
        jobs = json.loads((root / 'manifest.json').read_text())['jobs']
        for name, job in jobs.items():
            argv = job['argv']
            self.assertEqual(argv.count('-f'), 1)
            if name == 'substituent_identification':
                self.assertIn('maxfdiff=4', argv)
                self.assertNotIn('maxfdiff=20', argv)
                build = job['preparation'][0]['argv']
                self.assertIn('-f', build)
                self.assertFalse(any(x.startswith('maxfdiff=') for x in build))
            else:
                self.assertEqual(argv[argv.index('-f') + 1], '4')

    def test_formula_command_line_switch(self):
        argv = [str(SCRIPT), 'prepare', '--input', str(self.source),
                '--run-dir', str(self.root / 'cli'), '--max-formula-difference', '4']
        captured = []
        with patch.object(sys, 'argv', argv), patch.object(driver, 'prepare',
                side_effect=lambda args: captured.append(args.max_formula_difference)):
            driver.main()
        self.assertEqual(captured, [4])
        for value in ('-1', '1.5', 'bad', '4294967296'):
            with self.subTest(value=value), patch.object(sys, 'argv', argv[:-1] + [value]), \
                    contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                driver.main()
        with patch.object(sys, 'argv', [str(SCRIPT), 'execute', '--run-dir', str(self.root),
                                       '--max-formula-difference', '4']), \
                contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            driver.main()

    def test_chirality_defaults_and_cli_overrides(self):
        for index, (configured, override, expected) in enumerate([
                (None, None, False), (True, None, True), (False, None, False),
                (True, False, False), (False, True, True)]):
            with self.subTest(configured=configured, override=override):
                config = {'generators': ['ring_replacement']}
                if configured is not None:
                    config['remove_chirality'] = configured
                root = self.prepare(config, f'chirality_{index}', remove_chirality=override)
                manifest = json.loads((root / 'manifest.json').read_text())
                self.assertIs(manifest['remove_chirality'], expected)
                pairs = list(zip(self.preparation_commands[0], self.preparation_commands[0][1:]))
                self.assertEqual(('-s', 'remove') in pairs, expected)
                self.assertNotIn('-s', driver.CLEAN)

    def test_chirality_config_requires_a_boolean(self):
        for value in ('true', 1, None, []):
            with self.subTest(value=value), self.assertRaisesRegex(ValueError, 'remove_chirality must be a boolean'):
                self.prepare({'generators': ['ring_replacement'], 'remove_chirality': value}, 'invalid')

    def test_chirality_command_line_switches(self):
        for flag, expected in [('--remove-chirality', True), ('--keep-chirality', False)]:
            captured = []
            argv = [str(SCRIPT), 'prepare', '--input', str(self.source),
                    '--run-dir', str(self.root / 'cli'), flag]
            with patch.object(sys, 'argv', argv), patch.object(driver, 'prepare',
                    side_effect=lambda args: captured.append(args.remove_chirality)):
                driver.main()
            self.assertEqual(captured, [expected])
        argv = [str(SCRIPT), 'execute', '--run-dir', str(self.root / 'cli'), '--remove-chirality']
        with patch.object(sys, 'argv', argv), contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            driver.main()

    def test_removing_chirality_collapses_starting_enantiomers(self):
        if not all((NATIVE_BIN / name).is_file() for name in ('fileconv', 'unique_molecules')):
            self.skipTest('Native input tools are unavailable')
        for name in ('fileconv', 'unique_molecules'):
            tool = self.bindir / name
            tool.unlink()
            tool.symlink_to(NATIVE_BIN / name)
        self.source.write_text('N[C@H](C)C(=O)O first\nN[C@@H](C)C(=O)O second\n')
        for remove in (False, True):
            root = self.prepare({'generators': ['ring_replacement'], 'remove_chirality': remove},
                                f'native_{remove}', native=True)
            rows = list(driver.records(root / 'prepared_start.smi'))
            self.assertEqual(len(rows), 1 if remove else 2)
            self.assertEqual('@' in (root / 'prepared_start.smi').read_text(), not remove)
            if remove:
                self.assertEqual(list(json.loads((root / 'parents.json').read_text()).values()), ['first'])

    def test_default_and_explicit_ring_files_use_one_pooled_stage(self):
        for explicit in (False, True):
            with self.subTest(explicit=explicit):
                config = {'generators': ['ring_replacement', 'ring_replacement_inexact']}
                expected = self.rings
                if explicit:
                    expected = list(reversed(self.rings))
                    config['ring_files'] = [str(path.relative_to(self.root)) for path in expected]
                root = self.prepare(config, 'explicit' if explicit else 'default')
                listing = root / 'ring_files.list'
                self.assertEqual(listing.read_text().splitlines(), list(map(str, expected)))
                manifest = json.loads((root / 'manifest.json').read_text())
                for name, spec in manifest['jobs'].items():
                    self.assertEqual(spec['argv'].count('-R'), 1)
                    self.assertEqual(spec['argv'][spec['argv'].index('-R') + 1], 'F:../ring_files.list')
                    self.assertEqual(spec['argv'][spec['argv'].index('-n') + 1], '10')
                    self.assertEqual(json.loads((root / name / 'command.json').read_text()), spec)
                self.assertIn('ring_files.list', manifest['run_resources'])
                self.assertTrue(all(str(path) in manifest['resources'] for path in expected))
                driver.verify(manifest, root)
                listing.write_text(listing.read_text() + '# changed\n')
                with self.assertRaisesRegex(RuntimeError, 'Run resource changed: ring_files.list'):
                    driver.verify(manifest, root)

    def test_extra_ring_options_cannot_restore_sequential_stages(self):
        for name in ('ring_replacement', 'ring_replacement_inexact'):
            with self.assertRaisesRegex(ValueError, 'use ring_files instead of -R'):
                self.prepare({'generators': [name], 'options': {name: '-R other.smi'}}, name)

    def test_ring_files_must_be_filename_array(self):
        for value in ('rings.smi', [7], [''], []):
            with self.subTest(value=value), self.assertRaises(ValueError):
                self.prepare({'generators': ['ring_replacement'], 'ring_files': value}, 'invalid')

    def test_existing_ring_list_is_not_overwritten(self):
        root = self.root / 'existing'
        root.mkdir()
        listing = root / 'ring_files.list'
        listing.write_text('my existing data\n')
        with self.assertRaisesRegex(ValueError, 'ring_files.list'), driver.prepare_directory(root):
            self.fail('existing run resource must not be overwritten')
        self.assertEqual(listing.read_text(), 'my existing data\n')


NATIVE_BIN = HOME / 'src/bazel-bin/Molecule_Tools'


@unittest.skipUnless(all((NATIVE_BIN / tool).is_file() for tool in
                         ('fileconv', 'unique_molecules', 'common_names')),
                     'Native molecule tools needed for malformed-input integration tests')
class NativeInputErrorsTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='generator input errors ')
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        (self.root / 'prepared_start.smi').write_text('C LMSTART000000001\n')
        driver.save(self.root / 'parents.json', {'LMSTART000000001': 'parent'})
        shutil.copyfile(SCRIPT, self.root / 'driver.py')
        self.manifest = dict(checksum_algorithm=driver.CHECKSUM_ALGORITHM, home=str(HOME),
                             bindir=str(NATIVE_BIN), python=sys.executable,
                             resources={}, jobs={}, filters=[], provenance='none',
                             include_start=True, dedup_threads=1, parallel_min_records=1000,
                             tools={name: str(NATIVE_BIN / name) for name in
                                    ('fileconv', 'unique_molecules', 'common_names')},
                             prepared_checksum=driver.checksum(self.root / 'prepared_start.smi'))

    def test_generator_errors_are_skipped_and_exact_ring_products_are_not_deduplicated(self):
        for provenance in ('none', 'methods'):
            for name in ('minor_changes', 'ring_replacement', 'ring_replacement_inexact'):
                with self.subTest(name=name, provenance=provenance):
                    directory = self.root / name
                    directory.mkdir(exist_ok=True)
                    for filename in ('complete.json', 'products.smi', 'accepted.smi'):
                        (directory / filename).unlink(missing_ok=True)
                    manifest = dict(self.manifest, provenance=provenance)
                    manifest['jobs'] = {name: dict(preparation=[], argv=[sys.executable, '-c',
                        'print("CC first\\nC1CC broken\\nCC duplicate\\nCO second")'])}
                    driver.save(self.root / 'manifest.json', manifest)
                    driver.job(self.root, name)
                    rows = list(driver.records(directory / 'products.smi'))
                    self.assertEqual(len(rows), 3 if name == 'ring_replacement' else 2)
                    self.assertEqual({smi for smi, _ in rows}, {'CC', 'CO'})
                    log = (directory / 'stderr.log').read_text()
                    self.assertIn('ICTE', log)
                    self.assertNotIn('Pipeline failed', log)
                    status = json.loads((directory / 'complete.json').read_text())
                    self.assertEqual(status['counts']['clean_products'], len(rows))
                    self.assertEqual('clean_unique' in status['counts'], name != 'ring_replacement')
                    if name == 'ring_replacement':
                        # This job's native pipeline contains only cleanup and
                        # optional tagging, with no unique_molecules process.
                        last_command = log.split('\n\n')[-1]
                        self.assertNotIn(str(NATIVE_BIN / 'unique_molecules'), last_command)

    def test_serial_final_grouping_skips_bad_structures(self):
        for provenance in ('none', 'methods'):
            directory = self.root / ('final_' + provenance)
            directory.mkdir()
            (directory / 'combined.smi').write_text('CC first\nC1CC broken\nCC duplicate\nCO second\n')
            driver.group(dict(self.manifest, provenance=provenance), directory,
                         'combined.smi', 'grouped.smi')
            self.assertEqual(len(list(driver.records(directory / 'grouped.smi'))), 2)


if __name__ == '__main__':
    unittest.main()
