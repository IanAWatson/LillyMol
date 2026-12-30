#!/usr/bin/env python3
"""Compare graph benchmark phases, with a separate slowest=1 baseline per phase."""
import argparse
import csv
import math
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('results', nargs='+', type=Path)
    parser.add_argument('--values', nargs='+', type=Path)
    args = parser.parse_args()
    rows = []
    seen = set()
    for path in args.results:
        with path.open() as source:
            for row in csv.DictReader(source, delimiter='\t'):
                key = row['backend'], row['workload'], row['phase']
                seconds = float(row['median_seconds'])
                if key in seen or not math.isfinite(seconds) or seconds <= 0:
                    parser.error(f'duplicate or invalid timing: {key}')
                seen.add(key)
                row['seconds'] = seconds
                rows.append(row)
    counts = {int(r['molecules']) for r in rows}
    if len(counts) != 1 or next(iter(counts)) <= 0:
        parser.error('molecule counts differ or are invalid')
    if args.values:
        reference = args.values[0].read_text().splitlines()
        if len(reference) != next(iter(counts)):
            parser.error('value count differs from timing count')
        for path in args.values[1:]:
            if reference != path.read_text().splitlines():
                parser.error(f'per-molecule values differ: {path}')
        print(f'All {len(reference):,} per-molecule result pairs agree.\n')
    for workload in ('graph', 'hetero_separation', 'paths5'):
        print(f'### {workload}\n')
        print('| Phase | Backend | Median seconds | Speed vs slowest in phase |')
        print('|---|---|---:|---:|')
        phases = ('extract',) if workload == 'graph' else ('direct', 'cached', 'total')
        for phase in phases:
            selected = [r for r in rows if r['workload'] == workload and r['phase'] == phase]
            if not selected:
                continue
            baseline = max(r['seconds'] for r in selected)
            for r in sorted(selected, key=lambda r: r['seconds']):
                print(f"| {phase} | {r['backend']} | {r['seconds']:.6f} | {baseline/r['seconds']:.2f}× |")
        print()


if __name__ == '__main__':
    main()
