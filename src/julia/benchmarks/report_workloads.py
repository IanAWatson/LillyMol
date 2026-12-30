#!/usr/bin/env python3
"""Report benchmark medians and speed relative to the slowest interface path.

Example:
  report_workloads.py julia.tsv python_lillymol.tsv python_rdkit.tsv \
      --values julia.values python_lillymol.values python_rdkit.values

Native whole-descriptor references are reported separately without a ratio.
Bulk-array paths are shown separately, relative to the same scalar/view baseline.
"""
import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path


def read_results(path):
    with path.open() as source:
        reader = csv.DictReader((line for line in source if not line.startswith("#")), delimiter="\t")
        required = {"backend", "molecules", "kernel", "median_seconds"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f"{path}: missing required benchmark columns")
        rows = []
        for row in reader:
            median = float(row["median_seconds"])
            count = int(row["molecules"])
            if not math.isfinite(median) or median <= 0 or count <= 0:
                raise ValueError(f"{path}: molecule count and median must be positive and finite")
            if row["kernel"] not in ("scalar", "views", "bulk", "native"):
                raise ValueError(f"{path}: unknown kernel {row['kernel']!r}")
            rows.append(dict(backend=row["backend"], workload=row.get("workload", "fraction_sp3"),
                             kernel=row["kernel"], median=median, molecules=count))
        if not rows:
            raise ValueError(f"{path}: no result rows")
        return rows


def render(rows):
    groups = defaultdict(list)
    seen = set()
    for row in rows:
        key = row["workload"], row["backend"], row["kernel"]
        if key in seen:
            raise ValueError(f"duplicate result for {key}")
        seen.add(key)
        groups[row["workload"]].append(row)
    for workload, entries in sorted(groups.items()):
        counts = {row["molecules"] for row in entries}
        if len(counts) != 1:
            raise ValueError(f"{workload}: results use different molecule counts")
        interface = [row for row in entries if row["kernel"] in ("scalar", "views")]
        if not interface:
            raise ValueError(f"{workload}: no scalar/view interface results")
        slowest = max(row["median"] for row in interface)
        print(f"\n### {workload}: {counts.pop():,} molecules\n")
        print("| Interface path | Median seconds | Speed vs slowest |")
        print("|---|---:|---:|")
        for row in sorted(interface, key=lambda item: item["median"]):
            print(f"| {row['backend']} {row['kernel']} | {row['median']:.6f} | {slowest/row['median']:.2f}× |")
        arrays = [row for row in entries if row["kernel"] == "bulk"]
        if arrays:
            print("\nArray paths, relative to the same slowest scalar/view baseline:\n")
            for row in arrays:
                print(f"- {row['backend']} bulk: {row['median']:.6f} s, {slowest/row['median']:.2f}×")
        native = [row for row in entries if row["kernel"] == "native"]
        if native:
            print("\nSeparate fully native references (excluded from interface ratios):\n")
            for row in native:
                print(f"- {row['backend']}: {row['median']:.6f} s")


def read_values(path):
    result = []
    for index, line in enumerate(path.read_text().splitlines(), 1):
        try:
            values = tuple(float(value) for value in line.split(","))
        except ValueError as error:
            raise ValueError(f"{path}: invalid values at row {index}") from error
        if not values or not all(math.isfinite(value) for value in values):
            raise ValueError(f"{path}: non-finite or empty values at row {index}")
        result.append(values)
    return result


def compare_values(paths, count):
    reference = read_values(paths[0])
    if len(reference) != count:
        raise ValueError(f"{paths[0]}: expected {count} values, found {len(reference)}")
    different = False
    for path in paths[1:]:
        values = read_values(path)
        if len(values) != count:
            raise ValueError(f"{path}: expected {count} values, found {len(values)}")
        mismatches = [i for i, (left, right) in enumerate(zip(reference, values), 1) if left != right]
        if mismatches:
            different = True
            print(f"\nValue differences: {path} versus {paths[0]}: {len(mismatches)} rows; first rows {mismatches[:10]}.")
        else:
            print(f"\nValues agree: {path} versus {paths[0]}: all {count:,} rows.")
    return different


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", nargs="+", type=Path)
    parser.add_argument("--values", nargs="+", type=Path, help="compare per-molecule files for one workload, in input order")
    args = parser.parse_args()
    try:
        rows = [row for path in args.results for row in read_results(path)]
        different = False
        if args.values:
            if len({row["workload"] for row in rows}) != 1:
                raise ValueError("--values comparison requires exactly one workload")
            if len(args.values) < 2:
                raise ValueError("--values requires at least two files")
            different = compare_values(args.values, rows[0]["molecules"])
        render(rows)
        if different:
            return 1
    except (OSError, ValueError) as error:
        parser.error(str(error))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
