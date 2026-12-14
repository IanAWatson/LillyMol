#!/usr/bin/env python3
"""Validate and benchmark reordered QED alerts with LillyMol Python and the CLI.

Run with a compatible LillyMol Python installation or run_python.sh. Molecules
are slurped once; query comparisons use bulk C++ searches capped at one match.
Full QED runs alternate query-file order and compare complete descriptor output.
"""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import statistics
import subprocess
import tempfile
import time

import lillymol


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_queries(path):
    return [line.split(maxsplit=1) for line in path.read_text().splitlines()
            if line.strip() and not line.startswith('#')]


def query(smarts):
    q = lillymol.TSubstructure()
    q.set_max_matches_to_find(1)
    if not q.add_queries_from_smarts(smarts):
        raise ValueError('Cannot parse alerts')
    return q


def timed(call):
    start = time.perf_counter()
    result = call()
    return time.perf_counter() - start, result


def paired(before, after, repeats):
    a, b = [], []
    for repeat in range(repeats):
        order = [(before, a), (after, b)] if repeat % 2 == 0 else [(after, b), (before, a)]
        for call, samples in order:
            seconds, _ = timed(call)
            samples.append(seconds)
    return dict(before=a, after=b, before_median=statistics.median(a),
                after_median=statistics.median(b))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--before', required=True, type=Path)
    parser.add_argument('--after', required=True, type=Path)
    parser.add_argument('--smiles', required=True, type=Path)
    parser.add_argument('--standardised-smiles', required=True, type=Path)
    parser.add_argument('--qed', required=True, type=Path)
    parser.add_argument('--data-dir', required=True, type=Path)
    parser.add_argument('--repeats', type=int, default=5)
    parser.add_argument('--individual-repeats', type=int, default=3)
    parser.add_argument('--select-output', type=Path,
                        help='Retain reordered queries only if individual median improves >=3%%')
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    if args.repeats < 1 or args.individual_repeats < 1:
        parser.error('repeats must be positive')
    before, after = read_queries(args.before), read_queries(args.after)
    assert [row[1] for row in before] == [row[1] for row in after]
    report = dict(platform=platform.platform(), machine=platform.machine(),
                  python=platform.python_version(), inputs={}, individual=[], cases={})
    for label in ('before', 'after', 'smiles', 'standardised_smiles', 'qed'):
        path = getattr(args, label).resolve()
        setattr(args, label, path)
        report['inputs'][label] = dict(path=str(path), sha256=digest(path))
    raw = lillymol.slurp(str(args.smiles))
    assert raw
    for molecule in raw:
        molecule.compute_aromaticity_if_needed()
    final = list(after)
    # Per-query measurements are separate from the complete QED measurements.
    for index, ((old, name), (new, _)) in enumerate(zip(before, after)):
        if old == new:
            continue
        a, b = query([old]), query([new])
        expected = bytes(a.substructure_search(raw))
        assert bytes(b.substructure_search(raw)) == expected, name
        samples = paired(lambda: a.substructure_search(raw), lambda: b.substructure_search(raw),
                         args.individual_repeats)
        retained = (not args.select_output or
                    samples['after_median'] < samples['before_median'] * .97)
        if not retained:
            final[index] = before[index]
        report['individual'].append(dict(name=name, before=old, after=new, retained=retained,
                                         hits=sum(expected), samples=samples))
        print('individual', name, round(samples['before_median'], 4),
              round(samples['after_median'], 4), 'retain' if retained else 'revert', flush=True)
    if args.select_output:
        args.select_output.write_text(''.join(f'{smarts} {name}\n' for smarts, name in final))
        args.after = args.select_output.resolve()
        report['inputs']['after'] = dict(path=str(args.after), sha256=digest(args.after))
    old_queries, new_queries = query([q for q, _ in before]), query([q for q, _ in final])
    standardised = lillymol.slurp(str(args.standardised_smiles))
    assert standardised and len(raw) == len(standardised)
    for molecule in standardised:
        molecule.compute_aromaticity_if_needed()
    for label, molecules, path, extra in [('raw', raw, args.smiles, []),
                                          ('standardised', standardised, args.smiles, ['-g', 'all'])]:
        print('validating', label, flush=True)
        old_hits = old_queries.num_matches(molecules)
        new_hits = new_queries.num_matches(molecules)
        assert old_hits == new_hits, f'Per-query match differences in {label}'
        matrix = b''.join(bytes(row) for row in old_hits)
        hit_counts = [sum(row[i] for row in old_hits) for i in range(len(before))]
        del old_hits, new_hits
        print('timing bulk alerts', label, flush=True)
        alerts = paired(lambda: old_queries.num_matches(molecules),
                        lambda: new_queries.num_matches(molecules), args.repeats)
        common = [str(args.qed), '-a', *extra,
                  '-Q', f'ACC=S:{args.data_dir}/acceptor.smt',
                  '-Q', f'DON=S:{args.data_dir}/donor.smt',
                  '-Q', f'ROTB=S:{args.data_dir}/rotb.smt']
        def run(query_file, stdout):
            result = subprocess.run([*common, '-Q', f'QUERY=S:{query_file}', str(path)],
                                    stdout=stdout, stderr=subprocess.PIPE)
            if result.returncode:
                raise RuntimeError(result.stderr.decode())
        with tempfile.TemporaryDirectory() as directory:
            outputs = []
            for name, queries in [('before', args.before), ('after', args.after)]:
                output = Path(directory) / name
                with output.open('wb') as stream:
                    run(queries, stream)
                outputs.append(output)
            assert outputs[0].read_bytes() == outputs[1].read_bytes(), f'QED output differs: {label}'
            output_sha = digest(outputs[0])
            print('timing complete QED', label, flush=True)
            cli = paired(lambda: run(args.before, subprocess.DEVNULL),
                         lambda: run(args.after, subprocess.DEVNULL), args.repeats)
        report['cases'][label] = dict(nmolecules=len(molecules), nqueries=len(before),
            comparisons=len(molecules)*len(before), match_matrix_sha256=hashlib.sha256(matrix).hexdigest(),
            query_hits=dict(zip((name for _, name in before), hit_counts)),
            qed_stdout_sha256=output_sha, bulk_alerts=alerts, qed_cli=cli)
        args.output.write_text(json.dumps(report, indent=2) + '\n')
        print(label, 'bulk_alerts', alerts, 'qed_cli', cli, flush=True)
    args.output.write_text(json.dumps(report, indent=2) + '\n')


if __name__ == '__main__':
    main()
