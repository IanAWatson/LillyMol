#!/usr/bin/env python3
"""Benchmark LillyMol's fixed-width EC fingerprint nearest-neighbour search.

Reads a smi file one molecule at a time via lillymol.MolReaderContext (rather
than a bulk lillymol.slurp()), applying lillymol.Standardise() to each
molecule as it is read - the LillyMol counterpart to RDKit's default
Chem.MolFromSmiles() sanitization. Builds a single fixed-width binary EC
fingerprint (GFP.ec(..., fixed_width=N)) via GFPList, then does an exhaustive
1-nearest-neighbour search for every molecule using
GFPList.nearest_neighbours() - one bulk C++ scan per query molecule, the
direct structural counterpart to RDKit's DataStructs.BulkTanimotoSimilarity.

Meant to be run alongside benchmark_rdkit_ecfp.py against the same smi file,
with matching --radius/--nbits, for a same-definition speed comparison; see
docs/GFP/rdkit_vs_gfp_speed.md.
"""

from __future__ import annotations

import argparse
import json
import statistics
import sys
import time
from typing import Sequence

import lillymol


def read_molecules(fname: str, limit: int | None = None) -> list:
    standardise = lillymol.Standardise()
    standardise.activate_all()

    molecules = []
    with lillymol.MolReaderContext(fname) as reader:
        for mol in reader:
            standardise.process(mol)
            molecules.append(mol)
            if limit and len(molecules) >= limit:
                break
    return molecules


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
    parser.add_argument("--radius", type=int, default=3,
                         help="EC fingerprint radius, matched to RDKit's Morgan radius")
    parser.add_argument("--nbits", type=int, default=2048,
                         help="Fixed binary fingerprint width (GFP.ec fixed_width)")
    parser.add_argument("--atom-type", default="UST:Z", help="LillyMol atom typing for EC")
    parser.add_argument("--trials", type=int, default=1,
                         help="Independent repeats over the same molecule list, to gauge "
                              "run-to-run variability")
    parser.add_argument("--json", action="store_true")
    return parser.parse_args(argv)


def main(argv: Sequence[str]) -> int:
    args = parse_args(argv)

    print(f"reading {args.smi} ...", file=sys.stderr)
    start = time.perf_counter()
    molecules = read_molecules(args.smi, args.limit)
    read_s = time.perf_counter() - start
    n = len(molecules)
    print(f"read {n} molecules in {read_s:.2f}s", file=sys.stderr)

    spec = lillymol.GFP.ec(radius=args.radius, atom_type=args.atom_type, fixed_width=args.nbits)
    context = lillymol.GFPContext.from_specs([spec])

    fp_gen_times = []
    nn_search_times = []
    last_best_dist = None
    tags = None
    for t in range(args.trials):
        start = time.perf_counter()
        gfp = lillymol.GFPList(context)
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
        "tool": "lillymol_ec",
        "n_molecules": n,
        "radius": args.radius,
        "nbits": args.nbits,
        "atom_type": args.atom_type,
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
        print(f"\ntool=lillymol_ec n_molecules={n} radius={args.radius} nbits={args.nbits} "
              f"tags={tags}")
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
