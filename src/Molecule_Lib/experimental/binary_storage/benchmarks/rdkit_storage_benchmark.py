#!/usr/bin/env python3
"""Compare RDKit sanitized SMILES parsing with native binary reconstruction."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import platform
import statistics
import struct
import sys
import time

from rdkit import Chem, rdBase


def measure(records, mode):
    start = time.perf_counter()
    checksum = 0
    for smiles, name, binary, named in records:
        if mode == "sanitized_smiles":
            mol = Chem.MolFromSmiles(smiles)
        elif mode == "sanitized_smiles_with_name":
            mol = Chem.MolFromSmiles(smiles)
            if mol is not None:
                mol.SetProp("_Name", name)
        elif mode == "unsanitized_smiles":
            mol = Chem.MolFromSmiles(smiles, sanitize=False)
        elif mode == "binary":
            mol = Chem.Mol(binary)
        else:
            mol = Chem.Mol(named)
        if mol is None:
            raise RuntimeError("Unexpected timed reconstruction failure: " + name)
        checksum += mol.GetNumAtoms()
        del mol
    return time.perf_counter() - start, checksum


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--limit", type=int, default=100000)
    parser.add_argument("--repeats", type=int, default=5)
    args = parser.parse_args()
    if args.limit < 1 or args.repeats < 1:
        parser.error("limit and repeats must be positive")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    records, failures = [], []
    flags = int(Chem.PropertyPickleOptions.MolProps | Chem.PropertyPickleOptions.PrivateProps)
    lines_read = 0
    rings_preserved = True
    properties_ready = True
    start = time.perf_counter()
    with args.input.open() as source:
        for number, line in enumerate(source, 1):
            if number > args.limit:
                break
            lines_read += 1
            fields = line.rstrip("\r\n").split(maxsplit=1)
            if not fields:
                failures.append({"line": number, "reason": "empty record"})
                continue
            smiles, name = fields[0], fields[1] if len(fields) > 1 else ""
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                failures.append({"line": number, "smiles": smiles, "name": name,
                                 "reason": "sanitized MolFromSmiles returned None"})
                continue
            mol.SetProp("_Name", name)
            binary = mol.ToBinary(0)
            named = mol.ToBinary(flags)
            expected = Chem.MolToSmiles(mol, isomericSmiles=True)
            for data, has_name in ((binary, False), (named, True)):
                restored = Chem.Mol(data)
                # Inspect restored caches before MolToSmiles can populate them.
                rings_preserved &= restored.GetRingInfo().NumRings() == mol.GetRingInfo().NumRings()
                properties_ready &= not restored.NeedsUpdatePropertyCache()
                if Chem.MolToSmiles(restored, isomericSmiles=True) != expected:
                    raise RuntimeError("Binary identity disagreement: " + name)
                if restored.HasProp("_Name") != has_name:
                    raise RuntimeError("Unexpected name preservation: " + name)
                if has_name and restored.GetProp("_Name") != name:
                    raise RuntimeError("Name changed: " + name)
            records.append((smiles, name, binary, named))
    if not records:
        raise RuntimeError("No molecules passed RDKit sanitization")
    preparation = time.perf_counter() - start
    print("Prepared {} / {} records; {} sanitization failures".format(
          len(records), lines_read, len(failures)), flush=True)
    modes = ["sanitized_smiles", "sanitized_smiles_with_name", "unsanitized_smiles",
             "binary", "binary_with_name"]
    # Untimed warm-up on the beginning of the same retained subset.
    for mode in modes:
        measure(records[:1000], mode)
    samples = {mode: [] for mode in modes}
    expected_checksum = None
    for rep in range(args.repeats):
        for mode in modes if rep % 2 == 0 else reversed(modes):
            elapsed, checksum = measure(records, mode)
            if expected_checksum is not None and checksum != expected_checksum:
                raise RuntimeError("Atom-count checksum differs: " + mode)
            expected_checksum = checksum
            samples[mode].append(elapsed)
            print("{} {} {:.6f}s".format(rep + 1, mode, elapsed), flush=True)
    with (args.output_dir / "timings.csv").open("w", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(["mode", "molecules", "median_seconds", "min_seconds",
                         "max_seconds", "molecules_per_second"])
        for mode, times in samples.items():
            median = statistics.median(times)
            writer.writerow([mode, len(records), median, min(times), max(times),
                             len(records) / median])
    sizes = {}
    # Store native binary payloads with an explicit 8-byte little-endian length.
    # Report payload separately so record framing cannot obscure format size.
    for mode, index in (("binary", 2), ("binary_with_name", 3)):
        path = args.output_dir / (mode + ".bin")
        with path.open("wb") as output:
            for record in records:
                data = record[index]
                output.write(struct.pack("<Q", len(data)))
                output.write(data)
        compressed = path.with_suffix(".bin.gz")
        with gzip.open(str(compressed), "wb", compresslevel=6) as output, path.open("rb") as source:
            while chunk := source.read(1024 * 1024):
                output.write(chunk)
        sizes[mode] = {"payload_bytes": sum(len(r[index]) for r in records),
                       "framed_bytes": path.stat().st_size,
                       "gzip_framed_bytes": compressed.stat().st_size}
    metadata = {"rdkit_version": rdBase.rdkitVersion, "python": sys.version,
                "platform": platform.platform(), "input": str(args.input.resolve()),
                "input_sha256": hashlib.sha256(args.input.read_bytes()).hexdigest(),
                "input_records": lines_read, "retained": len(records),
                "failures": failures, "repeats": args.repeats,
                "preparation_seconds": preparation, "sizes": sizes,
                "name_preserving_flags": flags, "ring_counts_preserved": rings_preserved,
                "decoded_property_caches_ready": properties_ready,
                "atom_count_checksum": expected_checksum, "samples": samples}
    (args.output_dir / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print("Results written to", args.output_dir, flush=True)


if __name__ == "__main__":
    main()
