#!/usr/bin/env python3
"""Benchmark random-pair distance(i, j) lookups.

Compares two approaches to answering distance(i, j) for two arbitrary
molecules from a large pool:

  A. In-memory fingerprints (lillymol.GFPList loaded from a .gfp file),
     computing the Tanimoto-based composite distance on demand.
  B. A precomputed truncated distance matrix (lillymol.TruncatedDistanceMatrix
     loaded from a TFDataRecord file of nnbr.NearNeighbours protos), doing a
     lookup that falls back to a default distance outside the truncation
     radius.
"""

from __future__ import annotations

import argparse
import gc
import json
import os
import random
import statistics
import struct
import sys
import time
from typing import Sequence

import lillymol

_GFP_TOOLS_DIR = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "..", "Utilities", "GFP_Tools")
if _GFP_TOOLS_DIR not in sys.path:
    sys.path.insert(0, _GFP_TOOLS_DIR)
import nearneighbours_pb2 as nnpb  # noqa: E402


def read_rss_kb() -> int:
    with open("/proc/self/status", "r", encoding="utf-8") as reader:
        for line in reader:
            if line.startswith("VmRSS:"):
                return int(line.split()[1])
    return 0


def load_gfplist(fname: str):
    gc.collect()
    rss_before = read_rss_kb()
    start = time.perf_counter()
    gfplist = lillymol.GFPList.from_file(fname)
    elapsed = time.perf_counter() - start
    return gfplist, elapsed, read_rss_kb() - rss_before


def load_truncated_matrix(fname: str, storage):
    gc.collect()
    rss_before = read_rss_kb()
    start = time.perf_counter()
    tdm = lillymol.TruncatedDistanceMatrix(
        fname, storage, lillymol.TruncatedDistanceMatrixProto.NEARNEIGHBOURS)
    elapsed = time.perf_counter() - start
    return tdm, elapsed, read_rss_kb() - rss_before


def make_random_pairs(n: int, npairs: int, seed: int) -> list[tuple[int, int]]:
    rng = random.Random(seed)
    return [(rng.randrange(n), rng.randrange(n)) for _ in range(npairs)]


def map_pairs_to_matrix(gfplist, tdm, pairs: Sequence[tuple[int, int]]):
    mapped = []
    unmapped = 0
    for i, j in pairs:
        mi = tdm.index(gfplist.id(i))
        mj = tdm.index(gfplist.id(j))
        if mi is None or mj is None:
            unmapped += 1
            continue
        mapped.append((mi, mj))
    return mapped, unmapped


def iter_tfrecords(path: str, start_byte: int = 0):
    """Stream the length-prefixed protobuf payloads out of a TFDataRecord
    file, without materialising the whole file. CRC fields are skipped
    (not verified) - we only need the length to frame each record."""
    with open(path, "rb") as reader:
        if start_byte:
            reader.seek(start_byte)
        while True:
            header = reader.read(8)
            if len(header) < 8:
                return
            (length,) = struct.unpack("<Q", header)
            reader.read(4)  # crc of the length field, not verified
            data = reader.read(length)
            if len(data) < length:
                return
            reader.read(4)  # crc of the data, not verified
            yield data


def scan_record_offsets(path: str, n_points: int) -> list[int]:
    """One lightweight pass over the TFDataRecord file - reading only the
    8-byte length headers and seeking past each payload, never parsing a
    proto - to find n_points byte offsets spread evenly across the file,
    each sitting on a genuine record boundary. Used so a multi-trial sample
    of true neighbour pairs draws from scattered regions of a multi-GB file
    instead of only ever reading its first records."""
    size = os.path.getsize(path)
    targets = [round(i * size / n_points) for i in range(n_points)]
    offsets = [0] * n_points
    ti = 0
    pos = 0
    with open(path, "rb") as reader:
        while ti < n_points:
            if pos >= targets[ti]:
                offsets[ti] = pos
                ti += 1
                continue
            header = reader.read(8)
            if len(header) < 8:
                break
            (length,) = struct.unpack("<Q", header)
            reader.seek(4 + length + 4, os.SEEK_CUR)
            pos += 8 + 4 + length + 4
        while ti < n_points:
            offsets[ti] = pos
            ti += 1
    return offsets


def sample_true_neighbour_pairs(tdm_fname: str, max_pairs: int, per_molecule: int = 1,
                                 start_byte: int = 0):
    """Read nnbr.NearNeighbours protos straight out of the TFDataRecord file
    and collect (needle_id, neighbour_id, proto_distance) triples for pairs
    that are genuinely within the truncation radius - stopping as soon as
    enough have been collected, rather than materialising the whole file
    the way nn2csv does."""
    pairs = []
    for raw in iter_tfrecords(tdm_fname, start_byte):
        proto = nnpb.NearNeighbours()
        proto.ParseFromString(raw)
        if not proto.nbr:
            continue
        for nbr in proto.nbr[:per_molecule]:
            pairs.append((proto.name, nbr.id, nbr.dist))
            if len(pairs) >= max_pairs:
                return pairs
    return pairs


def build_id_to_index(gfplist) -> dict[str, int]:
    return {gfplist.id(i): i for i in range(gfplist.size())}


def map_neighbour_pairs(id_to_gfp_index, tdm, triples):
    a_pairs = []
    b_pairs = []
    proto_distances = []
    unmapped = 0
    for name_i, name_j, dist in triples:
        gi = id_to_gfp_index.get(name_i)
        gj = id_to_gfp_index.get(name_j)
        mi = tdm.index(name_i)
        mj = tdm.index(name_j)
        if gi is None or gj is None or mi is None or mj is None:
            unmapped += 1
            continue
        a_pairs.append((gi, gj))
        b_pairs.append((mi, mj))
        proto_distances.append(dist)
    return a_pairs, b_pairs, proto_distances, unmapped


def time_calls(fn, pairs: Sequence[tuple[int, int]], loops: int) -> dict:
    times = []
    checksum = None
    for _ in range(loops):
        gc.collect()
        start = time.perf_counter()
        total = 0.0
        for i, j in pairs:
            total += fn(i, j)
        elapsed = time.perf_counter() - start
        if checksum is None:
            checksum = total
        times.append(elapsed)
    return {
        "loops": loops,
        "pairs": len(pairs),
        "best_s": min(times),
        "median_s": statistics.median(times),
        "pairs_per_s_best": len(pairs) / min(times) if min(times) else 0.0,
        "checksum": checksum,
    }


def time_batched(tdm, pairs: Sequence[tuple[int, int]], loops: int) -> dict:
    is_ = [p[0] for p in pairs]
    js_ = [p[1] for p in pairs]
    times = []
    checksum = None
    for _ in range(loops):
        gc.collect()
        start = time.perf_counter()
        result = tdm.distances_or_default(is_, js_)
        elapsed = time.perf_counter() - start
        total = sum(result)
        if checksum is None:
            checksum = total
        times.append(elapsed)
    return {
        "loops": loops,
        "pairs": len(pairs),
        "best_s": min(times),
        "median_s": statistics.median(times),
        "pairs_per_s_best": len(pairs) / min(times) if min(times) else 0.0,
        "checksum": checksum,
    }


def hit_rate(tdm, pairs: Sequence[tuple[int, int]]) -> float:
    if not pairs:
        return 0.0
    default = tdm.default_distance()
    hits = sum(1 for i, j in pairs if tdm.distance_or_default(i, j) != default)
    return hits / len(pairs)


def parse_args(argv: Sequence[str]) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gfp", required=True, help="Fingerprint file (.gfp/.gfp.gz)")
    parser.add_argument("--tdm", required=True,
                        help="Truncated near-neighbour TFDataRecord file")
    parser.add_argument("--storage", choices=["sparse", "hash"], default="sparse")
    parser.add_argument("--mode", choices=["random", "neighbours"], default="random",
                        help="'random' = uniformly random (i,j) pairs; "
                             "'neighbours' = pairs sampled directly from the "
                             "truncated matrix's own stored near-neighbours")
    parser.add_argument("--pairs", type=int, default=200_000, help="Number of pairs per trial")
    parser.add_argument("--trials", type=int, default=1,
                        help="Independent repeats, each with a fresh sample of pairs, "
                             "to gauge run-to-run variability without reloading the "
                             "pool/matrix each time")
    parser.add_argument("--per-molecule", type=int, default=1,
                        help="--mode neighbours: neighbours sampled per needle molecule")
    parser.add_argument("--loops", type=int, default=3)
    parser.add_argument("--seed", type=int, default=12345)
    parser.add_argument("--json", action="store_true")
    return parser.parse_args(argv)


def summarize(values: Sequence[float]) -> dict:
    return {
        "mean": statistics.fmean(values),
        "stdev": statistics.pstdev(values) if len(values) > 1 else 0.0,
        "min": min(values),
        "max": max(values),
    }


def main(argv: Sequence[str]) -> int:
    args = parse_args(argv)
    storage = (
        lillymol.TruncatedDistanceMatrixStorage.ROW_HASH
        if args.storage == "hash"
        else lillymol.TruncatedDistanceMatrixStorage.ROW_SPARSE
    )

    print(f"loading {args.gfp} ...", file=sys.stderr)
    gfplist, gfp_load_s, gfp_rss_kb = load_gfplist(args.gfp)
    print(f"loading {args.tdm} (storage={args.storage}) ...", file=sys.stderr)
    tdm, tdm_load_s, tdm_rss_kb = load_truncated_matrix(args.tdm, storage)

    n = gfplist.size()

    neighbour_chunks: list[list[tuple[str, str, float]]] = []
    id_to_gfp_index: dict[str, int] | None = None
    if args.mode == "neighbours":
        print(f"locating {args.trials} scattered start offsets in {args.tdm} ...",
              file=sys.stderr)
        offsets = scan_record_offsets(args.tdm, args.trials)
        print(f"sampling {args.pairs} true near-neighbour pairs per trial from "
              f"{args.trials} scattered regions of {args.tdm} ...", file=sys.stderr)
        neighbour_chunks = [
            sample_true_neighbour_pairs(args.tdm, args.pairs, args.per_molecule,
                                         start_byte=offsets[t])
            for t in range(args.trials)
        ]
        print("building GFPList id index ...", file=sys.stderr)
        id_to_gfp_index = build_id_to_index(gfplist)

    trials = []
    for t in range(args.trials):
        if args.mode == "random":
            pairs = make_random_pairs(n, args.pairs, args.seed + t)
            mapped_pairs, unmapped = map_pairs_to_matrix(gfplist, tdm, pairs)
        else:
            pairs, mapped_pairs, _, unmapped = map_neighbour_pairs(
                id_to_gfp_index, tdm, neighbour_chunks[t])

        approach_a = time_calls(gfplist.distance, pairs, args.loops)
        approach_b_single = time_calls(tdm.distance_or_default, mapped_pairs, args.loops)
        approach_b_batch = time_batched(tdm, mapped_pairs, args.loops)
        b_hit_rate = hit_rate(tdm, mapped_pairs)

        trial = {
            "trial": t,
            "usable_pairs": len(pairs),
            "unmapped_pairs": unmapped,
            "approach_a_fingerprint_distance": approach_a,
            "approach_b_matrix_lookup_single": approach_b_single,
            "approach_b_matrix_lookup_batch": approach_b_batch,
            "approach_b_hit_rate": b_hit_rate,
        }
        trials.append(trial)
        print(f"trial {t}: A={approach_a['pairs_per_s_best']:.0f} pairs/s  "
              f"B_single={approach_b_single['pairs_per_s_best']:.0f} pairs/s  "
              f"B_batch={approach_b_batch['pairs_per_s_best']:.0f} pairs/s  "
              f"hit_rate={b_hit_rate:.4%}", file=sys.stderr)

    summary = {
        "approach_a_pairs_per_s": summarize(
            [t["approach_a_fingerprint_distance"]["pairs_per_s_best"] for t in trials]),
        "approach_b_single_pairs_per_s": summarize(
            [t["approach_b_matrix_lookup_single"]["pairs_per_s_best"] for t in trials]),
        "approach_b_batch_pairs_per_s": summarize(
            [t["approach_b_matrix_lookup_batch"]["pairs_per_s_best"] for t in trials]),
        "approach_b_hit_rate": summarize([t["approach_b_hit_rate"] for t in trials]),
    }

    result = {
        "mode": args.mode,
        "pool_size": n,
        "matrix_size": tdm.size(),
        "matrix_storage": args.storage,
        "matrix_number_distances": tdm.number_distances(),
        "matrix_max_stored_distance": tdm.max_stored_distance(),
        "matrix_default_distance": tdm.default_distance(),
        "requested_pairs_per_trial": args.pairs,
        "trials_run": args.trials,
        "gfp_load_s": gfp_load_s,
        "gfp_load_rss_delta_kb": gfp_rss_kb,
        "tdm_load_s": tdm_load_s,
        "tdm_load_rss_delta_kb": tdm_rss_kb,
        "trials": trials,
        "summary": summary,
    }

    if args.json:
        print(json.dumps(result, indent=2))
    else:
        print(f"mode={args.mode} pool_size={n} matrix_size={tdm.size()} storage={args.storage}")
        print(f"matrix distances stored={tdm.number_distances()} "
              f"max_stored_distance={tdm.max_stored_distance():.4f} "
              f"default_distance={tdm.default_distance():.4f}")
        print(f"gfp load:  {gfp_load_s:8.2f}s  rss+{gfp_rss_kb / 1024:8.1f} MiB")
        print(f"tdm load:  {tdm_load_s:8.2f}s  rss+{tdm_rss_kb / 1024:8.1f} MiB")
        print()
        header = f"{'':30s} {'mean':>14s} {'stdev':>14s} {'min':>14s} {'max':>14s}"
        print(header)
        for label, key in (
            ("A: fingerprint distance", "approach_a_pairs_per_s"),
            ("B: matrix lookup (single)", "approach_b_single_pairs_per_s"),
            ("B: matrix lookup (batch)", "approach_b_batch_pairs_per_s"),
        ):
            s = summary[key]
            print(f"{label:30s} {s['mean']:14.0f} {s['stdev']:14.0f} "
                  f"{s['min']:14.0f} {s['max']:14.0f}")
        hr = summary["approach_b_hit_rate"]
        print(f"\nhit_rate(B, within radius): mean={hr['mean']:.4%} "
              f"min={hr['min']:.4%} max={hr['max']:.4%}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
