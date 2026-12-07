#!/usr/bin/env python3
"""Benchmark LillyMol's standard GFP nearest-neighbour search.

Reads a smi file with lillymol.slurp(), builds the standard MPR+IW+MK+MK2
fingerprint bundle (GFPContext.standard()) via GFPList, then does an
exhaustive 1-nearest-neighbour search for every molecule using
GFPList.nearest_neighbours() - one bulk C++ scan per query molecule, the
direct structural counterpart to RDKit's DataStructs.BulkTanimotoSimilarity.

Meant to be run alongside benchmark_rdkit_ecfp.py against the same smi file
for a same-task speed comparison; see docs/GFP/rdkit_vs_gfp_speed.md.
"""

from __future__ import annotations

import argparse
import json
import statistics
import sys
import time
from typing import Sequence

import lillymol


def summarize(values: Sequence[float]) -> dict:
    return {
        "mean": statistics.fmean(values),
        "stdev": statistics.pstdev(values) if len(values) > 1 else 0.0,
        "min": min(values),
        "max": max(values),
    }


def parse_args(argv: Sequence[str]) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smi", required=True, help="Input smi file (smiles id per line)")
    parser.add_argument("--limit", type=int, default=None,
                         help="Use only the first N molecules read from --smi")
    parser.add_argument("--trials", type=int, default=1,
                         help="Independent repeats over the same molecule list, to gauge "
                              "run-to-run variability")
    parser.add_argument("--json", action="store_true")
    return parser.parse_args(argv)


def main(argv: Sequence[str]) -> int:
    args = parse_args(argv)

    print(f"reading {args.smi} ...", file=sys.stderr)
    start = time.perf_counter()
    molecules = lillymol.slurp(args.smi)
    if molecules is None:
        print(f"cannot read {args.smi}", file=sys.stderr)
        return 1
    if args.limit:
        molecules = molecules[:args.limit]
    read_s = time.perf_counter() - start
    n = len(molecules)
    print(f"read {n} molecules in {read_s:.2f}s", file=sys.stderr)

    fp_gen_times = []
    nn_search_times = []
    last_best_dist = None
    tags = None
    for t in range(args.trials):
        start = time.perf_counter()
        gfp = lillymol.GFPList.standard(preprocess=True)
        gfp.add_molecules(molecules, True)
        fp_gen_s = time.perf_counter() - start
        fp_gen_times.append(fp_gen_s)
        tags = gfp.tags()

        start = time.perf_counter()
        best_dist = [gfp.nearest_neighbours(i, 1)[0].distance for i in range(n)]
        nn_search_s = time.perf_counter() - start
        nn_search_times.append(nn_search_s)
        last_best_dist = best_dist

        comparisons = n * n
        print(f"trial {t}: fp_gen={fp_gen_s:.2f}s  nn_search={nn_search_s:.2f}s  "
              f"({comparisons / nn_search_s:,.0f} comparisons/s)  "
              f"mean_best_distance={statistics.fmean(best_dist):.4f}", file=sys.stderr)

    result = {
        "tool": "lillymol",
        "n_molecules": n,
        "tags": tags,
        "trials_run": args.trials,
        "read_s": read_s,
        "fp_gen_s": summarize(fp_gen_times),
        "nn_search_s": summarize(nn_search_times),
        "comparisons_per_trial": n * n,
        "mean_best_distance": statistics.fmean(last_best_dist) if last_best_dist else None,
    }

    if args.json:
        print(json.dumps(result, indent=2))
    else:
        print(f"\ntool=lillymol n_molecules={n} tags={tags}")
        print(f"read:          {read_s:8.2f}s")
        fg = result["fp_gen_s"]
        ns = result["nn_search_s"]
        print(f"fp_gen:   mean={fg['mean']:8.2f}s  stdev={fg['stdev']:6.2f}  "
              f"min={fg['min']:8.2f}  max={fg['max']:8.2f}")
        print(f"nn_search: mean={ns['mean']:8.2f}s  stdev={ns['stdev']:6.2f}  "
              f"min={ns['min']:8.2f}  max={ns['max']:8.2f}  "
              f"({n * n / ns['mean']:,.0f} comparisons/s at mean)")

    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
