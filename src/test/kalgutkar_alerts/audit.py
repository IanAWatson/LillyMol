#!/usr/bin/env python3
"""Compare Kalgutkar-derived alerts with active Lilly rules and QED alerts.

Requires optimised fileconv and tsubstructure executables; no Python chemistry
package is needed. Intermediate matrices and per-query logs are retained.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess

HOME = Path(__file__).resolve().parents[3]


def run(command, stdout, stderr):
    with stdout.open('w') as out, stderr.open('w') as err:
        subprocess.run([str(x) for x in command], stdout=out, stderr=err, check=True)


def read_matrix(path):
    with path.open() as inp:
        names = next(inp).split()[1:]
        matches = [set() for _ in names]
        identifiers = []
        for i, line in enumerate(inp):
            fields = line.split()
            if len(fields) != len(names) + 1:
                raise ValueError(f'{path}:{i + 2}: inconsistent column count')
            identifiers.append(fields[0])
            for j, value in enumerate(fields[1:]):
                if int(value) > 0:
                    matches[j].add(i)
    return names, matches, identifiers


def sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as inp:
        for block in iter(lambda: inp.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def audit(args):
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    alerts = HOME / 'data/queries/kalgutkar'
    mcr = HOME / 'data/queries/LillyMedchemRules'
    binary = args.bindir.resolve()
    entries = []
    for stage in ('reject1', 'reject2', 'demerits'):
        for line in (mcr / stage).read_text().splitlines():
            name = line.split('#', 1)[0].strip()
            if name:
                entries.append((stage, mcr / name))
    (out / 'mcr_queries').write_text(''.join(f'{p}\n' for _, p in entries))
    run([binary / 'fileconv', '-g', 'all', '-f', 'large', '-v', '-S',
         out / 'standardised', args.input.resolve()],
        out / 'fileconv.stdout', out / 'fileconv.log')
    target = out / 'standardised.smi'
    searches = {
        'kr': ['-q', f'S:{alerts / "queries.smt"}', '-M', 'imp2exp'],
        'noh': ['-q', f'S:{alerts / "queries.smt"}'],
        'mcr': ['-q', f'F:{out / "mcr_queries"}'],
        'qed': ['-q', f'S:{HOME / "data/queries/QED/unwanted-groups.smt"}'],
    }
    # Repeat with the published seven-membered alternative in alert 29.
    original = list(csv.DictReader((alerts / 'source_queries.tsv').open(), delimiter='\t'))
    lines = [line for line in (alerts / 'queries.smt').read_text().splitlines()
             if line.strip() and not line.lstrip().startswith('#')]
    name = lines[28].split()[-1]
    lines[28] = f'{original[28]["source_smarts"]} {name}'
    (out / 'source_compatible.smt').write_text('\n'.join(lines) + '\n')
    searches['source'] = ['-q', f'S:{out / "source_compatible.smt"}', '-M', 'imp2exp']
    for name, options in searches.items():
        run([binary / 'tsubstructure', *options, '-A', 'D', '-a', '-x', '1', '-v', target],
            out / f'{name}.matrix', out / f'{name}.log')
    matrices = {name: read_matrix(out / f'{name}.matrix') for name in searches}
    names, matches, identifiers = matrices['kr']
    if any(value[2] != identifiers for value in matrices.values()):
        raise ValueError('Searches did not process the same molecules in the same order')
    all_mcr = set().union(*matrices['mcr'][1])
    all_qed = set().union(*matrices['qed'][1])
    all_kr = set().union(*matches)
    rows = []
    for i, (name, found) in enumerate(zip(names, matches)):
        related = []
        for j, other in enumerate(matrices['mcr'][1]):
            common = len(found & other)
            union = len(found) + len(other) - common
            if common:
                related.append((common / union, common, j))
        related.sort(reverse=True)
        top = '; '.join(f'{entries[j][1].name}:{common}/{len(found)}'
                        for _, common, j in related[:5]) or '-'
        rows.append([i + 1, name, len(found), len(matrices['source'][1][i]),
                     len(matrices['noh'][1][i]), len(found & all_mcr),
                     len(found & all_qed), len(found - all_mcr - all_qed), top])
    with (out / 'coverage.tsv').open('w') as destination:
        writer = csv.writer(destination, delimiter='\t', lineterminator='\n')
        writer.writerow(['id', 'name', 'hits', 'source_compatible_hits',
                         'without_explicit_H', 'any_mcr_alert', 'any_qed_alert',
                         'no_mcr_or_qed_alert', 'top_mcr_cooccurrence_by_jaccard'])
        writer.writerows(rows)
    summary = {'molecules': len(identifiers), 'kr_any': len(all_kr),
               'mcr_any': len(all_mcr), 'qed_any': len(all_qed),
               'kr_without_mcr': len(all_kr - all_mcr),
               'kr_without_either': len(all_kr - all_mcr - all_qed)}
    # Record definitions as well as binaries: installed files may differ by host.
    resources = [args.input.resolve(), binary / 'fileconv', binary / 'tsubstructure',
                 alerts / 'queries.smt', alerts / 'source_queries.tsv',
                 HOME / 'data/queries/QED/unwanted-groups.smt']
    resources.extend(mcr / stage for stage in ('reject1', 'reject2', 'demerits'))
    resources.extend(p for _, p in entries)
    summary['sha256'] = {str(p): sha256(p) for p in resources}
    (out / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps({k: v for k, v in summary.items() if k != 'sha256'}, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path, help='new output directory')
    parser.add_argument('--bindir', required=True, type=Path)
    audit(parser.parse_args())
