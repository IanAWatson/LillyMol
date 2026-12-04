#!/usr/bin/env python3
"""Run memory and streaming storage benchmarks in independent processes."""
import argparse
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import platform
import re
import shutil
import statistics
import subprocess
import time


def run(command, log):
    start = time.monotonic()
    result = subprocess.run(command, capture_output=True, text=True, check=False)
    log.write_text(result.stderr)
    if result.returncode:
        raise RuntimeError("Command failed: {}\n{}".format(command, result.stderr[-4000:]))
    return result, time.monotonic() - start


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--limit", type=int, default=100000)
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--workload", choices=("reconstruct", "rings", "aromaticity", "unique"))
    args = parser.parse_args()
    if args.limit < 1 or args.repeats < 1:
        parser.error("limit and repeats must be positive")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    exe = str(args.executable.resolve())
    stem = args.output_dir.resolve() / "supported"
    command = [exe, "-n", str(args.limit), "-r", str(args.repeats), "-S", str(stem)]
    if args.workload:
        command.extend(["-p", args.workload])
    command.append(str(args.input.resolve()))
    result, elapsed = run(command, args.output_dir / "memory.log")
    (args.output_dir / "memory.csv").write_text(result.stdout)
    metadata = {"input": str(args.input.resolve()), "platform": platform.platform(),
                "executable": exe, "limit": args.limit, "repeats": args.repeats,
                "memory_process_wall_seconds": elapsed, "files": {}, "stream_runs": []}
    for suffix in ("smi", "tfdata"):
        path = stem.with_suffix("." + suffix)
        zipped = path.with_suffix(path.suffix + ".gz")
        start = time.monotonic()
        with path.open("rb") as source, gzip.open(str(zipped), "wb", compresslevel=6) as dest:
            shutil.copyfileobj(source, dest)
        metadata["files"][suffix] = {
            "bytes": path.stat().st_size, "gzip_bytes": zipped.stat().st_size,
            "gzip_seconds": time.monotonic() - start,
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
    samples = {}
    for rep in range(args.repeats):
        for workload in ([args.workload] if args.workload else
                         ("reconstruct", "rings", "aromaticity", "unique")):
            formats = ["smiles", "proto"] if rep % 2 == 0 else ["proto", "smiles"]
            checksums = []
            for fmt in formats:
                suffix = "smi" if fmt == "smiles" else "tfdata"
                result, elapsed = run(
                    [exe, "-m", "stream_" + fmt, "-p", workload, str(stem.with_suffix("." + suffix))],
                    args.output_dir / ("stream_{}_{}_{}.log".format(fmt, workload, rep)))
                row = next(csv.DictReader(io.StringIO(result.stdout)))
                row["process_wall_seconds"] = elapsed
                row["peak_rss_mib"] = float(re.search(r"Peak RSS MiB (\S+)", result.stderr)[1])
                row["checksum"] = int(re.search(r"Checksum (\d+)", result.stderr)[1])
                checksums.append(row["checksum"])
                metadata["stream_runs"].append(row)
                samples.setdefault((row["format"], workload), []).append(row)
            if checksums[0] != checksums[1]:
                raise RuntimeError("Streaming workload checksums differ: " + workload)
    with (args.output_dir / "stream.csv").open("w", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(["format", "workload", "molecules", "median_seconds", "min_seconds",
                         "max_seconds", "molecules_per_second", "max_peak_rss_mib"])
        for (fmt, workload), rows in sorted(samples.items()):
            times = [float(row["median_seconds"]) for row in rows]
            n = int(rows[0]["molecules"])
            median = statistics.median(times)
            writer.writerow([fmt, workload, n, median, min(times), max(times), n / median,
                             max(row["peak_rss_mib"] for row in rows)])
    (args.output_dir / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print("Results written to", args.output_dir)


if __name__ == "__main__":
    main()
