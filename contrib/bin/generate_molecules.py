#!/usr/bin/env python3
"""Run LillyMol molecule generators locally, or prepare jobs for a cluster.

Chemistry is performed by LillyMol executables; Python handles files, execution
and provenance. See docs/Workflows/generate_molecules.md for the JSON configuration.
"""
from __future__ import annotations

import argparse
import base64
from collections import Counter
import csv
from itertools import combinations
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
import difflib
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import re
import shlex
import shutil
import subprocess
import sys
import time

GENERATORS = ('medchem_wizard', 'minor_changes', 'random_molecular_permutations',
              'sidechain_switcheroo', 'safe_generate', 'substituent_identification',
              'ring_replacement', 'ring_replacement_inexact')
# Keep fixed options readable as command lines, but pass argv lists to subprocess.
DEFAULTS = {
    'medchem_wizard': shlex.split('-m 10 -M 60 -V . -y -l'),
    'minor_changes': shlex.split('-l -x -M 1000'),
    'random_molecular_permutations': shlex.split(
        '-r 5 -R 7 -c 10 -C 60 -y 1 -Y 6 -G +1 -G -1'),
    'sidechain_switcheroo': shlex.split("-s '[R]!@-*' -z i -x 1 -X 100 -I -V"),
    'safe_generate': shlex.split('-j 1 -n 100 -b 100'),
    'substituent_identification': shlex.split("-s '[r]-!@*' -k -I -Y maxgen=100"),
    'ring_replacement': shlex.split("-n 10 -s '[R]' -z i -d -I ."),
    'ring_replacement_inexact': shlex.split("-n 10 -s '[R]' -z i -I . -x 100"),
}
RING = {'ring_replacement', 'ring_replacement_inexact'}
PARENT = {'minor_changes', 'medchem_wizard'}
FORMULA_LIMIT_GENERATORS = {'medchem_wizard', 'minor_changes', 'sidechain_switcheroo',
                            'substituent_identification', 'ring_replacement', 'safe_generate'}
CLEAN = shlex.split('-V -g all -I change -f lod -i ICTE')
READ_SMILES = shlex.split('-i smi -i ICTE')
CHECKSUM_ALGORITHM = 'blake2b-64'
# Stable codes, not hashes: provenance tokens cannot collide. Keep these codes
# unchanged if the generator ordering or names change in a future version.
METHOD_CODES = {
    'medchem_wizard': 'mw', 'minor_changes': 'mc',
    'random_molecular_permutations': 'rp', 'sidechain_switcheroo': 'ss',
    'safe_generate': 'sg', 'substituent_identification': 'si',
    'ring_replacement': 'rr', 'ring_replacement_inexact': 'ri', 'starting_set': 'st',
}
CODE_METHODS = {code: name for name, code in METHOD_CODES.items()}


def validate_generators(value):
    """Report the actual bad names/types, with usable spellings and an example."""
    problems = []
    if not isinstance(value, list):
        problems.append(f'expected a JSON array of names, got {type(value).__name__}: {value!r}')
    elif not value:
        problems.append('the array is empty; select at least one generator')
    else:
        seen = set()
        for index, name in enumerate(value):
            if not isinstance(name, str):
                problems.append(f'generators[{index}] must be a string, got {name!r}')
                continue
            if name in seen:
                problems.append(f'duplicate generator name: {name!r}')
            elif name not in GENERATORS:
                message = f'unknown generator name: {name!r}'
                closest = difflib.get_close_matches(name, GENERATORS, n=1)
                if closest:
                    message += f'; did you mean {closest[0]!r}?'
                problems.append(message)
            seen.add(name)
    if problems:
        raise ValueError("Invalid 'generators' configuration:\n  " +
                         '\n  '.join(problems) + '\nSupported generator names:\n  ' +
                         '\n  '.join(GENERATORS) +
                         '\nExample: "generators": ["minor_changes", "medchem_wizard"]')
    return list(value)


def option_arguments(value, field):
    """Tokenise readable config strings once; workers consume argv lists."""
    if isinstance(value, str):
        try:
            return shlex.split(value)
        except ValueError as exc:
            raise ValueError(f'{field}: {exc}') from exc
    if isinstance(value, list) and all(isinstance(x, str) for x in value):
        return list(value)
    raise ValueError(f'{field} must be an option string or an array of strings')


def validate_formula_difference(value):
    if value is not None and (type(value) is not int or not 0 <= value <= 4294967295):
        raise ValueError('max_formula_difference must be null or an integer from 0 to 4294967295')
    return value


def formula_difference_argument(value):
    try:
        return validate_formula_difference(int(value))
    except ValueError as exc:
        raise argparse.ArgumentTypeError(
            'maximum formula difference must be an integer from 0 to 4294967295') from exc


def formula_limit_options(name, arguments, maximum):
    """Apply one common cutoff, replacing only this generator's native cutoff."""
    arguments = list(arguments)
    if maximum is None or name not in FORMULA_LIMIT_GENERATORS:
        return arguments
    end = arguments.index('--') if '--' in arguments else len(arguments)
    before, after = arguments[:end], arguments[end:]
    result = []
    index = 0
    while index < len(before):
        argument = before[index]
        if name == 'substituent_identification':
            if argument == '-Y' and index + 1 < len(before) and before[index + 1].startswith('maxfdiff='):
                index += 2
                continue
            if argument.startswith('-Ymaxfdiff='):
                index += 1
                continue
        else:
            if argument == '-f':
                if index + 1 == len(before):
                    raise ValueError(f'options.{name}: -f requires a value')
                try:
                    int(before[index + 1])
                except ValueError as exc:
                    raise ValueError(f'options.{name}: -f requires an integer value') from exc
                index += 2
                continue
            if argument.startswith('-f'):
                index += 1
                continue
        result.append(argument)
        index += 1
    cutoff = ['-Y', f'maxfdiff={maximum}'] if name == 'substituent_identification' else ['-f', str(maximum)]
    return result + cutoff + after


def checksum(path, algorithm=CHECKSUM_ALGORITHM):
    # File-change checks, not structural identity. Eight bytes are sufficient
    # for the small number of files compared within a run. SHA-256 support is
    # retained so existing prepared runs can dispatch to their saved driver.
    if algorithm == CHECKSUM_ALGORITHM:
        h = hashlib.blake2b(digest_size=8)
    elif algorithm == 'sha256':
        h = hashlib.sha256()
    else:
        raise ValueError(f'Unknown checksum algorithm: {algorithm}')
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def save(path, value):
    path = Path(path)
    temp = path.with_name(path.name + '.tmp')
    temp.write_text(json.dumps(value, indent=2) + '\n')
    temp.replace(path)


def records(path):
    with Path(path).open() as stream:
        for line in stream:
            if line.strip():
                fields = line.rstrip('\n').split(maxsplit=1)
                yield fields[0], fields[1] if len(fields) > 1 else ''


def token(value):
    method, parent, accepted = value
    number = 0
    if parent:
        if not parent.startswith('LMSTART') or not parent[7:].isdigit():
            raise ValueError(f'Invalid internal parent ID: {parent}')
        number = int(parent[7:])
        if number < 1:
            raise ValueError(f'Invalid internal parent ID: {parent}')
    return f'{METHOD_CODES[method]}:{number}:{int(accepted)}'


def untoken(value):
    if ':' not in value:
        # Accept provenance tokens from earlier runs/intermediate files.
        return json.loads(base64.urlsafe_b64decode(value))
    code, number, accepted = value.split(':')
    if code not in CODE_METHODS or not number.isdigit() or accepted not in ('0', '1'):
        raise ValueError(f'Invalid provenance token: {value}')
    parent = f'LMSTART{int(number):09d}' if int(number) else ''
    return [CODE_METHODS[code], parent, accepted == '1']


def tags(name):
    return {tuple(untoken(item)) for item in name.split('|')}


def environment(manifest):
    env = dict(os.environ, LILLYMOL_HOME=manifest['home'])
    env['PATH'] = os.pathsep.join([manifest['bindir'], str(Path(manifest['home']) / 'contrib/bin'),
                                  env.get('PATH', '')])
    return env


def pipeline(commands, cwd, output, manifest, log='stderr.log', source=None):
    """Run an argv pipeline, checking every process, including upstream ones."""
    cwd = Path(cwd)
    start = time.monotonic()
    with (cwd / log).open('ab') as err, (cwd / output).open('wb') as out:
        err.write(('\n' + ' | '.join(shlex.join(c) for c in commands) + '\n').encode())
        err.flush()
        processes = []
        incoming = open(cwd / source, 'rb') if source else None
        try:
            for index, command in enumerate(commands):
                process = subprocess.Popen(command, cwd=cwd, env=environment(manifest),
                    stdin=incoming if incoming else subprocess.DEVNULL,
                    stdout=out if index == len(commands)-1 else subprocess.PIPE, stderr=err)
                processes.append(process)
                if incoming:
                    incoming.close()
                incoming = process.stdout
            codes = [p.wait() for p in processes]
            if any(codes):
                raise RuntimeError(f'Pipeline failed {codes}; see {cwd / log}')
        finally:
            if incoming:
                incoming.close()
            for process in processes:
                if process.poll() is None:
                    process.terminate()
            for process in processes:
                process.wait()
    return time.monotonic() - start


def tool(manifest, name):
    return manifest['tools'][name]


def driver(manifest):
    return [manifest['python'], '../driver.py']


def verify(manifest, root):
    algorithm = manifest.get('checksum_algorithm', 'sha256')
    expected = manifest.get('prepared_checksum', manifest.get('prepared_sha256'))
    if checksum(root / 'prepared_start.smi', algorithm) != expected:
        raise RuntimeError('Prepared starting molecules changed')
    for path, digest in manifest.get('run_resources', {}).items():
        if checksum(root / path, algorithm) != digest:
            raise RuntimeError(f'Run resource changed: {path}')
    for path, digest in manifest['resources'].items():
        if checksum(path, algorithm) != digest:
            raise RuntimeError(f'Resource changed: {path}; prepare a new run')


def complete(directory, signature):
    marker = directory / 'complete.json'
    if not marker.exists():
        return False
    status = json.loads(marker.read_text())
    if status.get('manifest_checksum', status.get('manifest_sha256')) != signature:
        raise RuntimeError(f'{directory}: manifest changed; prepare a new run')
    for name, digest in status['outputs'].items():
        if checksum(directory / name, status.get('checksum_algorithm', 'sha256')) != digest:
            raise RuntimeError(f'{directory / name} changed since completion')
    return True


def job(root, name):
    root = Path(root).resolve()
    manifest = json.loads((root / 'manifest.json').read_text())
    signature = checksum(root / 'manifest.json', manifest.get('checksum_algorithm', 'sha256'))
    if name not in manifest['jobs']:
        raise ValueError(f'Unknown job {name}')
    verify(manifest, root)
    directory = root / name
    if complete(directory, signature):
        return
    lock = directory / 'running.lock'
    fd = os.open(lock, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    os.close(fd)
    start = time.monotonic()
    try:
        spec = manifest['jobs'][name]
        for stage in spec['preparation']:
            # A failed build must not be appended to when this job is retried.
            for output in stage.get('outputs', []):
                (directory / output).unlink(missing_ok=True)
            pipeline([stage['argv']], directory, stage['stdout'], manifest)
        # Fileconv performs the shared chemistry cleanup. Exact ring replacement
        # bypasses per-job uniqueness; final cross-generator grouping still
        # removes duplicates. Other generators overlap cleanup and uniqueness.
        commands = [spec['argv'], [tool(manifest, 'fileconv'), *CLEAN, '-i', 'smi', '-S', '-', '-']]
        tagger = [*driver(manifest), '_tag', '--run-dir', '..', '--generator', name]
        if manifest['provenance'] == 'parents' and name in PARENT:
            commands += [tagger, [tool(manifest, 'common_names'), '-f', '-D', '|', *READ_SMILES, '-']]
        else:
            if name != 'ring_replacement':
                commands.append([tool(manifest, 'unique_molecules'), *READ_SMILES, '-S', '-', '-'])
            if manifest['provenance'] != 'none':
                commands.append(tagger)
        pipeline(commands, directory, 'products.tmp.smi', manifest)
        (directory / 'failed.json').unlink(missing_ok=True)
        (directory / 'products.tmp.smi').replace(directory / 'products.smi')
        counts = {'clean_products': sum(1 for _ in records(directory / 'products.smi'))}
        if name != 'ring_replacement':
            counts['clean_unique'] = counts['clean_products']
        current = 'products.smi'
        if name not in RING:
            for index, filt in enumerate(manifest['filters']):
                output = f'filter_{index}.smi'
                if counts.get('filter_' + str(index-1), counts['clean_products']) == 0:
                    (directory / output).touch()
                else:
                    pipeline([[tool(manifest, 'gfp_make.sh'), *filt['make'], current],
                              [tool(manifest, 'gfp_distance_filter'), *filt['distance_options'],
                               '-p', f'../reference_{index}.gfp', '-T', str(filt['threshold']),
                               '-N', '1', '-f', '-']], directory, output, manifest)
                counts['filter_' + str(index)] = sum(1 for _ in records(directory / output))
                current = output
        shutil.copyfile(directory / current, directory / 'accepted.tmp.smi')
        (directory / 'accepted.tmp.smi').replace(directory / 'accepted.smi')
        save(directory / 'complete.json', dict(checksum_algorithm=CHECKSUM_ALGORITHM, manifest_checksum=signature,
             seconds=time.monotonic()-start, counts=counts, bypass_distance=name in RING,
             outputs={x: checksum(directory / x) for x in ['products.smi', 'accepted.smi',
                      *(out for stage in spec['preparation'] for out in stage.get('outputs', []))]}))
    except BaseException as exc:
        save(directory / 'failed.json', {'error': str(exc), 'seconds': time.monotonic()-start})
        raise
    finally:
        lock.unlink()


def tag_stream(root, name):
    manifest = json.loads((Path(root) / 'manifest.json').read_text())
    for line in sys.stdin:
        fields = line.rstrip('\n').split(maxsplit=1)
        if not fields:
            continue
        parent = ''
        if manifest['provenance'] == 'parents' and name in PARENT and len(fields) > 1:
            match = re.match(r'^(LMSTART\d{9})(?!\d)', fields[1])
            if match:
                parent = match[1]
        print(fields[0], token([name, parent, False]))


def group(manifest, directory, source, output):
    """Partition large sets with the existing parallel wrapper; no molecule Python."""
    nrecords = sum(1 for _ in records(directory / source))
    if not nrecords:
        (directory / output).touch()
        return
    worker = 'unique_molecules' if manifest['provenance'] == 'none' else 'common_names'
    args = [*READ_SMILES] if worker == 'unique_molecules' else ['-f', '-D', '|', *READ_SMILES]
    if worker == 'unique_molecules' and not manifest['include_start']:
        args += ['-p', '../prepared_start.smi']
    # A relative executable symlink also keeps paths containing spaces out of
    # older downstream command assemblers.
    link = directory / 'dedup_worker'
    if not link.exists():
        link.symlink_to(tool(manifest, worker))
    if (nrecords >= max(manifest['parallel_min_records'], 2 * manifest['dedup_threads'])
            and manifest['dedup_threads'] > 1):
        command = [tool(manifest, 'unique_molecules_parallel.sh'), '-thr',
                   str(manifest['dedup_threads']), '-exe', './dedup_worker', '-tmpdir',
                   'sort_tmp', '-S', 'grouped', '-msort', '-i', 'ICTE', '-msort', *args, source]
        pipeline([command], directory, 'dedup_stdout.log', manifest)
        (directory / 'grouped.smi').replace(directory / output)
    else:
        pipeline([[tool(manifest, worker), *args, '-S', '-', source]],
                 directory, output, manifest)


REPORT_FILES = ('provenance_summary.tsv', 'provenance_overlap.tsv',
                'provenance_combinations.tsv')


class ProvenanceStatistics:
    """Bounded counters: one entry per distinct combination, never per molecule."""

    def __init__(self, methods=()):
        self.methods = set(methods)
        self.counts = Counter()
        self.total = 0

    def add(self, methods):
        methods = frozenset(methods)
        if not methods or methods - set(GENERATORS) - {'starting_set'}:
            raise ValueError('Invalid or missing provenance methods: ' + repr(sorted(methods)))
        self.methods.update(methods - {'starting_set'})
        self.counts[methods] += 1
        self.total += 1

    def write(self, directory):
        methods = sorted(self.methods)
        if any('starting_set' in group for group in self.counts):
            methods.append('starting_set')
        counts = {m: sum(n for group, n in self.counts.items() if m in group)
                  for m in methods}

        def percent(n, denominator):
            return f'{100 * n / denominator:.3f}' if denominator else '0.000'

        def write_table(filename, header, rows):
            temporary = directory / (filename + '.tmp')
            with temporary.open('w', newline='') as stream:
                writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
                writer.writerow(header)
                writer.writerows(rows)
            temporary.replace(directory / filename)

        write_table(REPORT_FILES[0],
                    ['method', 'products', 'exclusive', 'shared', 'percent_final'],
                    ((m, counts[m], self.counts[frozenset([m])],
                      counts[m] - self.counts[frozenset([m])], percent(counts[m], self.total))
                     for m in methods))
        pairs = []
        # Starting-set membership is reported separately, never as a generator pair.
        for a, b in combinations(sorted(self.methods), 2):
            overlap = sum(n for group, n in self.counts.items() if a in group and b in group)
            union = counts[a] + counts[b] - overlap
            pairs.append((a, b, overlap, percent(overlap, counts[a]),
                          percent(overlap, counts[b]),
                          f'{overlap / union:.6f}' if union else '0.000000'))
        write_table(REPORT_FILES[1],
                    ['method_a', 'method_b', 'intersection', 'percent_a', 'percent_b', 'jaccard'], pairs)
        write_table(REPORT_FILES[2], ['methods', 'products', 'percent_final'],
                    ((','.join(sorted(group)), n, percent(n, self.total))
                     for group, n in sorted(self.counts.items(),
                                            key=lambda item: (-item[1], sorted(item[0])))))


def report_provenance(root):
    """Stream an existing completed run without loading chemistry or old drivers."""
    root = Path(root).resolve()
    lock = root / 'collect.lock'
    fd = os.open(lock, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    os.close(fd)
    try:
        manifest = json.loads((root / 'manifest.json').read_text())
        if manifest['provenance'] == 'none':
            raise ValueError('Provenance reports unavailable: this run used provenance=none')
        directory = root / 'final'
        signature = checksum(root / 'manifest.json', manifest.get('checksum_algorithm', 'sha256'))
        if not complete(directory, signature):
            raise RuntimeError('A completed final collection is required for reporting')
        statistics = ProvenanceStatistics(manifest['jobs'])
        with (directory / 'provenance.jsonl').open() as stream:
            for line_number, line in enumerate(stream, 1):
                try:
                    row = json.loads(line)
                    statistics.add(origin['method'] for origin in row['origins'])
                except (ValueError, KeyError, TypeError) as exc:
                    raise ValueError(f'Invalid provenance record {line_number}: {exc}') from exc
        marker = json.loads((directory / 'complete.json').read_text())
        if statistics.total != marker['molecules']:
            raise ValueError('Provenance record count does not match final molecule count')
        statistics.write(directory)
        algorithm = marker.get('checksum_algorithm', 'sha256')
        marker['outputs'].update({name: checksum(directory / name, algorithm) for name in REPORT_FILES})
        save(directory / 'complete.json', marker)
    finally:
        lock.unlink()


def collect_unlocked(root):
    root = Path(root).resolve()
    manifest = json.loads((root / 'manifest.json').read_text())
    verify(manifest, root)
    signature = checksum(root / 'manifest.json', manifest.get('checksum_algorithm', 'sha256'))
    missing = [name for name in manifest['jobs'] if not complete(root / name, signature)]
    if missing:
        raise RuntimeError('Incomplete jobs: ' + ', '.join(missing))
    directory = root / 'final'
    directory.mkdir(exist_ok=True)
    if complete(directory, signature):
        return
    # Do not lose a rejected discovery when the same structure survives through
    # another method (notably the ring-replacement distance-filter exemption).
    with (directory / 'combined.smi').open('w') as stream:
        if manifest['provenance'] != 'none' or manifest['include_start']:
            for smi, parent in records(root / 'prepared_start.smi'):
                print(smi, token(['starting_set', parent, manifest['include_start']]), file=stream)
        for name in manifest['jobs']:
            sources = [('accepted.smi', True)]
            if manifest['provenance'] != 'none' and name not in RING:
                sources.insert(0, ('products.smi', False))
            for filename, accepted in sources:
                for smi, label in records(root / name / filename):
                    if manifest['provenance'] == 'none':
                        print(smi, 'generated', file=stream)
                    else:
                        origins = sorted({(method, parent, accepted) for method, parent, _ in tags(label)})
                        print(smi, '|'.join(token(x) for x in origins), file=stream)
    group(manifest, directory, 'combined.smi', 'grouped.tmp.smi')
    parents = json.loads((root / 'parents.json').read_text())
    count = 0
    statistics = ProvenanceStatistics(manifest['jobs'])
    with (directory / 'molecules.tmp.smi').open('w') as out, \
         (directory / 'provenance.tmp.jsonl').open('w') as provenance:
        for smi, label in records(directory / 'grouped.tmp.smi'):
            origins = tags(label) if manifest['provenance'] != 'none' else set()
            if origins:
                if not manifest['include_start'] and any(m == 'starting_set' for m, _, _ in origins):
                    continue
                if not any(accepted for _, _, accepted in origins):
                    continue
            count += 1
            identifier = f"{manifest['prefix']}{count:09d}"
            methods = sorted({method for method, _, _ in origins})
            annotation = ','.join(methods)
            print(smi, identifier + (' ' + annotation if annotation else ''), file=out)
            if origins:
                statistics.add(methods)
                details = []
                for method, parent in sorted({(m,p) for m,p,_ in origins}):
                    entry = {'method': method}
                    if parent:
                        entry['parent_id'] = parent
                        if parent in parents:
                            entry['parent'] = parents[parent]
                    details.append(entry)
                print(json.dumps(dict(id=identifier, origins=details), separators=(',', ':')),
                      file=provenance)
    for name in ('molecules', 'provenance'):
        suffix = 'smi' if name == 'molecules' else 'jsonl'
        (directory / f'{name}.tmp.{suffix}').replace(directory / f'{name}.{suffix}')
    outputs = ['molecules.smi', 'provenance.jsonl']
    if manifest['provenance'] != 'none':
        statistics.write(directory)
        outputs.extend(REPORT_FILES)
    save(directory / 'complete.json', dict(checksum_algorithm=CHECKSUM_ALGORITHM, manifest_checksum=signature, molecules=count,
         outputs={x: checksum(directory / x) for x in outputs}))
    print(f'{count} molecules written to {directory / "molecules.smi"}')


def collect(root):
    root = Path(root).resolve()
    lock = root / 'collect.lock'
    fd = os.open(lock, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    os.close(fd)
    try:
        collect_unlocked(root)
    finally:
        lock.unlink()


def substituent_database(executable, database, lookup_options):
    """Choose an existing database or a private, reproducible build stage."""
    if database:
        return database, []
    # Small starting sets need -w 1; the usual -w 10 library recipe would
    # exclude many of their fragments. Keep native default atom typing unless
    # the lookup explicitly requests another specification.
    build = shlex.split('-B -R 5 -w 1 -M 12 -Y dbproto')
    for index, argument in enumerate(lookup_options):
        if argument == '-P':
            if index + 1 == len(lookup_options):
                raise ValueError('substituent_identification: -P requires an atom type')
            build += ['-P', lookup_options[index + 1]]
        elif argument == '-f':
            build.append('-f')
    filename = 'start.bdb'
    return filename, [dict(argv=[executable, *build, '-d', filename, '../prepared_start.smi'],
                           stdout='database_build.stdout', outputs=[filename])]


@contextmanager
def prepare_directory(root):
    """Allow an existing working directory, but never overwrite a prior run."""
    root = Path(root)
    existed = root.exists()
    if existed and not root.is_dir():
        raise ValueError(f'Run directory is not a directory: {root}')
    root.mkdir(parents=True, exist_ok=True)
    lock = root / '.prepare.lock'
    try:
        fd = os.open(lock, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    except FileExistsError as exc:
        raise ValueError(f'{root}: preparation is already running, or a stale {lock.name} remains; '
                         'verify no preparation is active before removing a stale lock') from exc
    os.close(fd)
    try:
        reserved = ('manifest.json', 'manifest.json.tmp', 'driver.py', 'clean_start.smi',
                    'prepared_start.smi', 'parents.json', 'parents.json.tmp', 'prepare.log',
                    'collect.lock', 'ring_files.list', 'final', *GENERATORS)
        conflicts = {name for name in reserved
                     if (root / name).exists() or (root / name).is_symlink()}
        conflicts.update(path.name for path in root.glob('reference_*.gfp'))
        if conflicts:
            raise ValueError(f'{root}: cannot prepare here; it looks like a previous or incomplete run, '
                             'or contains reserved output names: ' + ', '.join(sorted(conflicts)) +
                             '. Use execute/collect for a prepared run, or choose another directory. '
                             'Existing files were not overwritten.')
        if existed:
            print(f'generate_molecules: warning: using existing run directory {root}; '
                  'existing files will be preserved', file=sys.stderr)
        yield
    finally:
        lock.unlink()


def prepare(args):
    config = json.loads(args.config.read_text()) if args.config else {}
    allowed = {'generators', 'options', 'filters', 'provenance', 'prefix', 'include_start',
               'dedup_threads', 'parallel_min_records', 'ring_files', 'substituent_database',
               'safe_libraries', 'remove_chirality', 'max_formula_difference'}
    if not isinstance(config, dict):
        raise ValueError('Configuration must be an object')
    if set(config) - allowed:
        raise ValueError('Unknown configuration keys: ' + ', '.join(set(config)-allowed))
    try:
        enabled = validate_generators(config.get('generators', list(GENERATORS[:3])))
    except ValueError as exc:
        raise ValueError(f'{args.config}: {exc}') from exc
    options = config.get('options', {})
    if not isinstance(options, dict):
        raise ValueError('options must map generator names to option strings')
    if set(options)-set(GENERATORS):
        raise ValueError('Unknown generator in options')
    options = {name: option_arguments(value, f'options.{name}')
               for name, value in options.items()}
    remove_chirality = config.get('remove_chirality', False)
    if type(remove_chirality) is not bool:
        raise ValueError('remove_chirality must be a boolean')
    if getattr(args, 'remove_chirality', None) is not None:
        remove_chirality = args.remove_chirality
    maximum = validate_formula_difference(config.get('max_formula_difference'))
    if getattr(args, 'max_formula_difference', None) is not None:
        maximum = validate_formula_difference(args.max_formula_difference)
    for name in enabled:
        options[name] = formula_limit_options(name, options.get(name, DEFAULTS[name]), maximum)
    home = args.home.resolve()
    bindir = (args.bindir or home / 'bin' / platform.system()).resolve()
    manifest = dict(checksum_algorithm=CHECKSUM_ALGORITHM, home=str(home), bindir=str(bindir), python=sys.executable,
                    python_version=sys.version, created_unix=time.time(),
                    provenance=config.get('provenance', 'methods'), prefix=config.get('prefix', 'GEN'),
                    include_start=config.get('include_start', False),
                    remove_chirality=remove_chirality, max_formula_difference=maximum,
                    dedup_threads=config.get('dedup_threads', 8),
                    parallel_min_records=config.get('parallel_min_records', 10000),
                    filters=config.get('filters', []), jobs={}, tools={}, resources={})
    if manifest['provenance'] not in ('none', 'methods', 'parents'):
        raise ValueError('provenance must be none, methods or parents')
    if not isinstance(manifest['prefix'], str) or not re.fullmatch(r'[A-Za-z0-9_.-]+', manifest['prefix']):
        raise ValueError('prefix must contain only letters, digits, _, . or -')
    for key in ('dedup_threads', 'parallel_min_records'):
        if type(manifest[key]) is not int or manifest[key] < 1:
            raise ValueError(f'{key} must be a positive integer')
    if type(manifest['include_start']) is not bool:
        raise ValueError('include_start must be a boolean')
    if not isinstance(manifest['filters'], list):
        raise ValueError('filters must be an array of filter objects')
    for index, filt in enumerate(manifest['filters']):
        if not isinstance(filt, dict):
            raise ValueError(f'filters[{index}] must be a filter object')
        if set(filt)-{'make', 'threshold', 'distance_options'} or 'threshold' not in filt:
            raise ValueError('Each filter requires threshold and optionally make/distance_options')
        t = filt['threshold']
        if type(t) not in (float,int) or not math.isfinite(t) or not 0 < t <= 1:
            raise ValueError('Distance thresholds must be finite and in (0,1]')
        for key in ('make', 'distance_options'):
            filt[key] = option_arguments(filt.get(key, ''), f'filters[{index}].{key}')
        # The driver owns acceptance semantics; distance_options select GFP
        # components/weights, not output or threshold controls.
        if any(x in {'-p','-T','-t','-N','-n','-f','-h','-z'} for x in filt['distance_options']):
            raise ValueError('Filter threshold/output options are controlled by the driver')
    def locate(name):
        for path in (bindir / name, home / 'contrib/bin' / name):
            if path.is_file() and os.access(path, os.X_OK):
                manifest['tools'][name] = str(path)
                return str(path)
        path = shutil.which(name)
        if path:
            manifest['tools'][name] = path
            return path
        raise ValueError(f'Missing executable: {name}')
    for name in ('fileconv', 'unique_molecules', 'common_names', 'unique_molecules_parallel.sh', 'msort_parallel'):
        locate(name)
    config_dir = args.config.resolve().parent if args.config else Path.cwd()
    def resource(value):
        path = Path(os.path.expandvars(value)).expanduser()
        if not path.is_absolute():
            path = config_dir / path
        path = path.resolve()
        if not path.is_file():
            raise ValueError(f'Missing resource: {path}')
        manifest['resources'][str(path)] = checksum(path)
        return str(path)
    ring_paths = []
    for name in enabled:
        argv = []
        pre = []
        executable = locate('medchemwizard' if name == 'medchem_wizard' else name)
        argv = [executable]
        if name == 'medchem_wizard':
            argv += ['-R', str(home / 'data/MedchemWizard/REACTIONS')]
        elif name == 'minor_changes':
            argv += ['-P', 'UST:AY', '-F', str(home / 'data/minor_changes/fragments.textproto'),
                     '-C', str(home / 'data/minor_changes/minor_changes.textproto')]
        elif name == 'random_molecular_permutations':
            folder = home / 'data/random_molecular_permutations.d'
            libraries = [('single', 'single_attachment_fragments.smi'),
                         ('double', 'double_attachment_fragments.smi'),
                         ('arom', 'aromatic_attachment_fragments.smi'),
                         ('aromR', 'aromatic_ring.smi'), ('fsarom', 'fuse_aromatic_ring.smi'),
                         ('aliphR', 'aliphatic_ring.smi'),
                         ('singleR', 'single_attachment_fragments_any_atom.smi'),
                         ('singleR', 'Fragments.rings_aliphatic.smi'),
                         ('singleR', 'Fragments.rings_aromatic.smi')]
            for kind, filename in libraries:
                argv += ['-L', f'{kind}={resource(str(folder / filename))}']
            argv += ['-P', resource(str(folder / 'random_molecular_transformations'))]
        if name == 'substituent_identification':
            database = config.get('substituent_database')
            if args.substituent_database is not None:
                # Command-line paths are relative to cwd, not the JSON file.
                database = str(args.substituent_database.expanduser().resolve())
            lookup_options = options.get(name, DEFAULTS[name])
            if '-d' in lookup_options or '-B' in lookup_options:
                raise ValueError('Use --substituent-database or substituent_database, not -d/-B in options')
            filename, pre = substituent_database(executable,
                       resource(database) if database else None, lookup_options)
            argv += ['-d', filename]
        if name in RING:
            if any(arg.startswith('-R') for arg in options.get(name, [])):
                raise ValueError(f'{name}: the driver owns ring-library selection; '
                                 'use ring_files instead of -R in options')
            if not ring_paths:
                files = config.get('ring_files')
                if files is None:
                    files = [str(p) for p in sorted((home / 'data/ring_replacement').glob('rings_*.smi'))]
                if not isinstance(files, list) or any(not isinstance(path, str) or not path for path in files):
                    raise ValueError('ring_files must be an array of nonempty filename strings or null')
                if not files:
                    raise ValueError('No installed ring files; install the ring collection or set ring_files')
                ring_paths = [resource(path) for path in files]
                if any('\n' in path or '\r' in path for path in ring_paths):
                    raise ValueError('Ring filenames cannot contain newlines in ring_files.list')
            # Repeated -R means sequential replacement stages in the exact tool.
            # A single file-list option pools all libraries into one stage.
            argv += ['-R', 'F:../ring_files.list']
        if name == 'safe_generate':
            pre = [dict(argv=[locate('mol2SAFE'), '-I', '1', '-z', '-S', 'start.lib.textproto',
                              '../prepared_start.smi'], stdout='start.safe.smi')]
            argv += ['-L', 'start.lib.textproto']
            for path in config.get('safe_libraries', []):
                argv += ['-L', resource(path)]
        argv += options.get(name, DEFAULTS[name])
        # Output redirection would bypass the common pipeline. Resource paths
        # inside custom argument arrays must be absolute (documented).
        if any(x in {'-S', '-o'} for x in options.get(name, [])):
            raise ValueError(f'{name}: the driver owns output; omit -S/-o')
        for argument in argv[1:]:
            if Path(argument).is_absolute() and Path(argument).is_file():
                resource(argument)
        argv.append('start.safe.smi' if name == 'safe_generate' else '../prepared_start.smi')
        manifest['jobs'][name] = dict(argv=argv, preparation=pre, bypass_distance=name in RING,
                                     parent_tracking=name in PARENT)
    if manifest['filters']:
        locate('gfp_make.sh')
        locate('gfp_distance_filter')
    # Packaged resources used by the convenience wrappers and Ruby driver.
    for name, folder in [('medchem_wizard', 'MedchemWizard'),
                         ('minor_changes', 'minor_changes'),
                         ('random_molecular_permutations', 'random_molecular_permutations.d')]:
        if name in enabled:
            directory = home / 'data' / folder
            if not directory.is_dir():
                raise ValueError(f'Missing installed resource directory: {directory}')
            for path in sorted(directory.rglob('*')):
                if path.is_file():
                    resource(str(path))
    for relative in ['contrib/bin/unique_molecules_parallel.rb',
                     'contrib/bin/lib/iwcmdline_v2.rb', 'contrib/bin/lib/parallel_support.rb']:
        resource(str(home / relative))
    # Check everything above before creating a run or doing expensive preparation.
    input_digest = checksum(args.input)
    root = args.run_dir.resolve()
    with prepare_directory(root):
        shutil.copyfile(Path(__file__), root / 'driver.py')
        if ring_paths:
            (root / 'ring_files.list').write_text(''.join(path + '\n' for path in ring_paths))
        manifest['input'] = dict(path=str(args.input.resolve()), checksum=input_digest)
        starting_cleanup = [*CLEAN]
        if remove_chirality:
            starting_cleanup += shlex.split('-s remove')
        pipeline([[tool(manifest, 'fileconv'), *starting_cleanup, '-S', '-', str(args.input.resolve())],
                  [tool(manifest, 'unique_molecules'), *READ_SMILES, '-S', '-', '-']],
                 root, 'clean_start.smi', manifest, log='prepare.log')
        parents = {}
        with (root / 'prepared_start.smi').open('w') as out:
            for index, (smi,name) in enumerate(records(root / 'clean_start.smi'), 1):
                identifier = f'LMSTART{index:09d}'
                parents[identifier] = name or identifier
                print(smi, identifier, file=out)
        if not parents:
            raise ValueError('No starting molecules survived cleanup')
        save(root / 'parents.json', parents)
        manifest['prepared_checksum'] = checksum(root / 'prepared_start.smi')
        for index, filt in enumerate(manifest['filters']):
            pipeline([[tool(manifest, 'gfp_make.sh'), *filt['make'], 'prepared_start.smi']],
                     root, f'reference_{index}.gfp', manifest, log='prepare.log')
            if (root / f'reference_{index}.gfp').stat().st_size == 0:
                raise ValueError('Fingerprint generation produced an empty reference')
        # Record executable and packaged-data identity once, not during hot loops.
        for path in manifest['tools'].values():
            manifest['resources'][path] = checksum(path)
        for path in [root / 'parents.json', root / 'driver.py',
                     *(root / f'reference_{i}.gfp' for i in range(len(manifest['filters'])))]:
            manifest['run_resources'] = manifest.get('run_resources', {})
            manifest['run_resources'][path.name] = checksum(path)
        if ring_paths:
            manifest['run_resources']['ring_files.list'] = checksum(root / 'ring_files.list')
        save(root / 'manifest.json', manifest)
        for name, spec in manifest['jobs'].items():
            directory = root / name
            directory.mkdir()
            save(directory / 'command.json', spec)
            script = directory / 'run.sh'
            script.write_text('#!/usr/bin/env bash\nset -euo pipefail\ncd -- "$(dirname -- "$0")"\nexec ' +
                              shlex.join([sys.executable, '../driver.py', '_job', '--run-dir', '..',
                                          '--generator', name]) + '\n')
            script.chmod(0o755)
        print(f'Prepared {len(parents)} starting molecules and {len(enabled)} jobs in {root}')
        return root


def main():
    example = json.dumps({'generators': list(GENERATORS)}, indent=2)
    epilog = ('Example configuration enabling all generators (save as all_generators.json):\n'
              + example +
              '\n\nRun with:\n'
              '  generate_molecules.sh --config all_generators.json --input start.smi --run-dir generated\n'
              '\nRequires installed fragment/ring libraries and BerkeleyDB-enabled tools.\n'
              'Without a supplied substituent database, one is built from the starting set.\n'
              'Use --substituent-database to supply a broader library, for example from ChEMBL.\n')
    parser = argparse.ArgumentParser(description=__doc__, epilog=epilog,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('mode', nargs='?', choices=['run','prepare','execute','collect','report','_job','_tag'], default='run')
    parser.add_argument('--input', type=Path, help='Starting molecule file (prepare/run)')
    parser.add_argument('--run-dir', type=Path, required=True, help='Run directory; may already contain config/input files, but must not contain a previous run for prepare')
    parser.add_argument('--config', type=Path, help='JSON configuration; paths relative to its directory')
    parser.add_argument('--home', type=Path, default=Path(os.environ.get('LILLYMOL_HOME', Path(__file__).resolve().parents[2])))
    parser.add_argument('--bindir', type=Path, help='Override installed binary directory')
    parser.add_argument('--substituent-database', type=Path,
                        help='Existing substituent database, overriding JSON; otherwise build from starting molecules')
    parser.add_argument('--max-formula-difference', type=formula_difference_argument, metavar='N',
                        help='Maximum native formula difference for supported generators (prepare/run); '
                             'overrides JSON and per-generator cutoffs; otherwise retain native settings')
    chirality = parser.add_mutually_exclusive_group()
    chirality.add_argument('--remove-chirality', dest='remove_chirality',
                           action='store_true', default=None,
                           help='Remove chirality from starting molecules before deduplication (prepare/run); overrides JSON')
    chirality.add_argument('--keep-chirality', dest='remove_chirality',
                           action='store_false', default=None,
                           help='Retain starting-molecule chirality, overriding JSON remove_chirality (prepare/run)')
    parser.add_argument('-parallel', '--parallel', type=int, default=1, help='Concurrent generator jobs (default 1)')
    parser.add_argument('--generator', choices=GENERATORS, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.remove_chirality is not None and args.mode not in ('run', 'prepare'):
        parser.error('chirality options apply only during prepare/run; prepare a new run to change this setting')
    if args.max_formula_difference is not None and args.mode not in ('run', 'prepare'):
        parser.error('--max-formula-difference applies only during prepare/run; '
                     'prepare a new run to change this setting')
    if args.parallel < 1:
        parser.error('parallel must be positive')
    if args.mode == '_tag':
        tag_stream(args.run_dir, args.generator)
        return
    if args.mode == '_job':
        job(args.run_dir, args.generator)
        return
    root = args.run_dir
    if args.mode == 'report':
        report_provenance(root)
        return
    if args.mode in ('execute', 'collect'):
        saved_driver = root.resolve() / 'driver.py'
        if saved_driver != Path(__file__).resolve():
            manifest = json.loads((root / 'manifest.json').read_text())
            verify(manifest, root)
            os.execv(manifest['python'], [manifest['python'], str(saved_driver), args.mode,
                     '--run-dir', str(root.resolve()), '--parallel', str(args.parallel)])
    if args.mode in ('run', 'prepare'):
        if not args.input:
            parser.error('--input is required for run/prepare')
        root = prepare(args)
        if args.mode == 'prepare':
            return
    if args.mode in ('run', 'execute'):
        manifest = json.loads((root / 'manifest.json').read_text())
        with ThreadPoolExecutor(max_workers=args.parallel) as pool:
            list(pool.map(lambda name: job(root, name), manifest['jobs']))
    collect(root)


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError, RuntimeError, KeyError) as exc:
        print(f'generate_molecules: {exc}', file=sys.stderr)
        sys.exit(1)
