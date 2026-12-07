#!/usr/bin/env python3
"""Benchmark RDKit ECFP nearest-neighbour search.

Reads a smi file, generates Morgan/ECFP fingerprints, then does an
exhaustive 1-nearest-neighbour search for every molecule against the full
pool using DataStructs.BulkTanimotoSimilarity - one bulk call per query
molecule, matching the structure of LillyMol's GFPList.nearest_neighbours().

Meant to be run alongside benchmark_lillymol_standard.py against the same
smi file for a same-task speed comparison; see
docs/GFP/rdkit_vs_gfp_speed.md.
"""

from __future__ import annotations

import argparse
import json
import statistics
import sys
import time
from typing import Sequence

from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator


def read_molecules(fname: str, limit: int | None = None) -> list:
    mols = []
    with open(fname, "r", encoding="utf-8") as reader:
        for line in reader:
            if limit and len(mols) >= limit:
                break
            parts = line.split()
            if not parts:
                continue
            smi = parts[0]
            name = parts[1] if len(parts) > 1 else ""
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                continue
            mol.SetProp("_Name", name)
            mols.append(mol)
    return mols


def generate_fingerprints(mols: Sequence, radius: int, nbits: int) -> list:
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=nbits)
    return [generator.GetFingerprint(mol) for mol in mols]


def nearest_neighbour_search(fps: Sequence) -> tuple[list[int], list[float]]:
    n = len(fps)
    best_idx = [-1] * n
    best_sim = [0.0] * n
    for i in range(n):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps)
        sims[i] = -1.0  # exclude self
        j = max(range(n), key=sims.__getitem__)
        best_idx[i] = j
        best_sim[i] = sims[j]
    return best_idx, best_sim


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
                         help="Morgan fingerprint radius. LillyMol's -EC<r>/-FEC<r> flags "
                              "use the radius directly, so 'ECFP3' here means radius=3, "
                              "not the diameter-based ECFP6 some literature would call it.")
    parser.add_argument("--nbits", type=int, default=2048, help="Folded fingerprint width")
    parser.add_argument("--trials", type=int, default=1,
                         help="Independent repeats over the same molecule list, to gauge "
                              "run-to-run variability")
    parser.add_argument("--json", action="store_true")
    return parser.parse_args(argv)


def main(argv: Sequence[str]) -> int:
    args = parse_args(argv)

    print(f"reading {args.smi} ...", file=sys.stderr)
    start = time.perf_counter()
    mols = read_molecules(args.smi, args.limit)
    read_s = time.perf_counter() - start
    n = len(mols)
    print(f"read {n} molecules in {read_s:.2f}s", file=sys.stderr)

    fp_gen_times = []
    nn_search_times = []
    last_best_sim = None
    for t in range(args.trials):
        start = time.perf_counter()
        fps = generate_fingerprints(mols, args.radius, args.nbits)
        fp_gen_s = time.perf_counter() - start
        fp_gen_times.append(fp_gen_s)

        start = time.perf_counter()
        _, best_sim = nearest_neighbour_search(fps)
        nn_search_s = time.perf_counter() - start
        nn_search_times.append(nn_search_s)
        last_best_sim = best_sim

        comparisons = n * n
        print(f"trial {t}: fp_gen={fp_gen_s:.2f}s  nn_search={nn_search_s:.2f}s  "
              f"({comparisons / nn_search_s:,.0f} comparisons/s)  "
              f"mean_best_similarity={statistics.fmean(best_sim):.4f}", file=sys.stderr)

    result = {
        "tool": "rdkit",
        "n_molecules": n,
        "radius": args.radius,
        "nbits": args.nbits,
        "trials_run": args.trials,
        "read_s": read_s,
        "fp_gen_s": summarize(fp_gen_times),
        "nn_search_s": summarize(nn_search_times),
        "comparisons_per_trial": n * n,
        "mean_best_similarity": statistics.fmean(last_best_sim) if last_best_sim else None,
    }

    if args.json:
        print(json.dumps(result, indent=2))
    else:
        print(f"\ntool=rdkit n_molecules={n} radius={args.radius} nbits={args.nbits}")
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
