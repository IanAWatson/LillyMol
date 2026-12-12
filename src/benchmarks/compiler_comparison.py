#!/usr/bin/env python3
"""Compare GCC/Clang executables on identical LillyMol workloads.

Uses the standard library only. Correctness runs hash stdout; timing runs send
stdout to /dev/null. Each workload is warmed up, then compiler order alternates.
Run after builds finish, with an otherwise idle machine. For leader benchmarks,
place gfp_leader_standard in each binary directory alongside the molecule tools.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import statistics
import subprocess
import tempfile
import time


def digest(path):
    result = hashlib.sha256()
    with open(path, 'rb') as source:
        for block in iter(lambda: source.read(1024*1024), b''):
            result.update(block)
    return result.hexdigest()


def workloads(args):
    return [
        ('fileconv_smiles', 'fileconv', ['-g', 'all', '-f', 'large', '-o', 'smi', '-S', '-', str(args.smiles)]),
        ('fileconv_unique_smiles', 'fileconv', ['-g', 'all', '-f', 'large', '-o', 'usmi', '-S', '-', str(args.smiles)]),
        ('tsubstructure_fragments', 'tsubstructure', ['-g', 'all', '-u', '-M', 'nokekule', '-a', '-q', f'S:{args.queries}', str(args.smiles)]),
        ('dicer_three_cuts', 'dicer', ['-k', '3', '-B', 'bCCD3', '-B', 'nbamide', '-B', 'brcb', '-c', '-g', 'all', '-M', '16', '-M', 'maxnr=9', str(args.dicer_smiles)]),
        ('leader_one_thread', 'gfp_leader_standard', ['-t', '0.35', '-h', '1', str(args.fingerprints)]),
        ('leader_parallel', 'gfp_leader_standard', ['-t', '0.35', '-h', str(args.threads), str(args.fingerprints)]),
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--gcc', type=Path, required=True, help='directory containing GCC executables')
    parser.add_argument('--clang', type=Path, required=True)
    parser.add_argument('--smiles', type=Path, required=True)
    parser.add_argument('--dicer-smiles', type=Path, required=True)
    parser.add_argument('--fingerprints', type=Path, required=True)
    parser.add_argument('--queries', type=Path, required=True)
    parser.add_argument('--threads', type=int, default=8)
    parser.add_argument('--repeats', type=int, default=5)
    parser.add_argument('--only', action='append',
                        choices=['fileconv_smiles', 'fileconv_unique_smiles',
                                 'tsubstructure_fragments', 'dicer_three_cuts',
                                 'leader_one_thread', 'leader_parallel'],
                        help='run only named workloads; repeat to select several')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.threads < 1 or args.repeats < 1:
        parser.error('threads and repeats must be positive')
    binaries = {'gcc': args.gcc.resolve(), 'clang': args.clang.resolve()}
    report = dict(platform=platform.platform(), machine=platform.machine(),
                  affinity=sorted(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else None,
                  repeats=args.repeats, threads=args.threads, inputs={}, workloads=[])
    for name in ('smiles', 'dicer_smiles', 'fingerprints', 'queries'):
        path = getattr(args, name).resolve()
        setattr(args, name, path)
        report['inputs'][name] = dict(path=str(path), bytes=path.stat().st_size, sha256=digest(path))
    report['binaries'] = {
        compiler: {name: {'path': str(directory/name), 'sha256': digest(directory/name)}
                   for name in ('fileconv', 'tsubstructure', 'dicer', 'gfp_leader_standard')}
        for compiler, directory in binaries.items()
    }
    env = dict(os.environ, OMP_DYNAMIC='FALSE', OMP_NUM_THREADS=str(args.threads))
    report['openmp_environment'] = {key: value for key, value in env.items()
                                     if key.startswith(('OMP_', 'GOMP_', 'KMP_'))}
    with tempfile.TemporaryDirectory(prefix='lillymol-compilers-') as tmpdir:
        tmp = Path(tmpdir)
        for name, exe, options in workloads(args):
            if args.only and name not in args.only:
                continue
            print(f'Checking {name}', flush=True)
            item = dict(name=name, executable=exe, arguments=options, correctness={}, seconds={'gcc': [], 'clang': []})
            # These output-comparison runs also warm input and executable caches.
            for compiler in binaries:
                command = [str(binaries[compiler]/exe), *options]
                output = tmp/f'{name}.{compiler}.out'
                with output.open('wb') as destination:
                    result = subprocess.run(command, stdout=destination, stderr=subprocess.PIPE, env=env, cwd=tmp, timeout=600)
                if result.returncode != 0:
                    raise RuntimeError(f'{command} failed: {result.stderr.decode(errors="replace")}')
                item['correctness'][compiler] = dict(bytes=output.stat().st_size, sha256=digest(output))
            item['outputs_identical'] = item['correctness']['gcc'] == item['correctness']['clang']
            if not item['outputs_identical']:
                # Retain differences for review, even after TemporaryDirectory cleanup.
                for compiler in binaries:
                    shutil.copyfile(tmp/f'{name}.{compiler}.out', args.output.parent/f'{name}.{compiler}.out')
                print(f'Output differs for {name}; saved beside report', flush=True)
            for trial in range(args.repeats):
                order = ('gcc', 'clang') if trial % 2 == 0 else ('clang', 'gcc')
                for compiler in order:
                    command = [str(binaries[compiler]/exe), *options]
                    with open(os.devnull, 'wb') as destination:
                        start = time.perf_counter()
                        result = subprocess.run(command, stdout=destination, stderr=subprocess.PIPE, env=env, cwd=tmp, timeout=600)
                        elapsed = time.perf_counter() - start
                    if result.returncode:
                        raise RuntimeError(result.stderr.decode(errors='replace'))
                    item['seconds'][compiler].append(elapsed)
                    print(f'{name} trial {trial+1} {compiler}: {elapsed:.3f}s', flush=True)
            item['median_seconds'] = {compiler: statistics.median(values) for compiler, values in item['seconds'].items()}
            item['clang_over_gcc'] = item['median_seconds']['clang']/item['median_seconds']['gcc']
            report['workloads'].append(item)
            args.output.write_text(json.dumps(report, indent=2)+'\n')
            # Large dicer output is no longer needed after its hash comparison.
            for compiler in binaries:
                (tmp/f'{name}.{compiler}.out').unlink()
    return 0 if all(item['outputs_identical'] for item in report['workloads']) else 1


if __name__ == '__main__':
    raise SystemExit(main())
