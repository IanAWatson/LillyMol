#!/usr/bin/env python3
"""Compare LillyMol and RDKit storage in one Python interpreter and process."""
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

import lillymol
import lillymol_binary_storage as storage
from rdkit import Chem, rdBase


def measure(records, toolkit, representation, workload):
    start = time.perf_counter()
    total = 0
    for smiles, name, proto, fragments, binary in records:
        if toolkit == "lillymol":
            if representation == "smiles":
                mol = lillymol.MolFromSmiles(smiles)
                if mol is not None:
                    mol.set_name(name)
            else:
                mol = storage.from_proto(proto if representation == "proto" else fragments)
            if mol is None:
                raise RuntimeError("Unexpected LillyMol parse failure")
            if workload == "rings":
                mol.ring_membership()  # Forces ring perception, not just Euler counting.
            elif workload == "aromaticity":
                mol.aromatic_atom_count()
            total += mol.natoms()
        else:
            if representation == "smiles":
                mol = Chem.MolFromSmiles(smiles)
                if mol is not None:
                    mol.SetProp("_Name", name)
            else:
                mol = Chem.Mol(binary)
            if mol is None:
                raise RuntimeError("Unexpected RDKit parse failure")
            total += mol.GetNumAtoms()
        del mol
    return time.perf_counter() - start, total


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--limit", type=int, default=100000)
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    if args.limit < 1 or args.repeats < 1:
        parser.error("limit and repeats must be positive")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    records, failures = [], []
    flags = int(Chem.PropertyPickleOptions.MolProps | Chem.PropertyPickleOptions.PrivateProps)
    read = 0
    for line in args.input.open():
        if read >= args.limit:
            break
        read += 1
        fields = line.rstrip("\r\n").split(maxsplit=1)
        if not fields:
            failures.append({"line": read, "reason": "blank"})
            continue
        smiles, name = fields[0], fields[1] if len(fields) > 1 else ""
        rd = Chem.MolFromSmiles(smiles)
        if rd is None:
            failures.append({"line": read, "name": name, "reason": "RDKit sanitization"})
            continue
        lm = lillymol.MolFromSmiles(smiles)
        if lm is None:
            failures.append({"line": read, "name": name, "reason": "LillyMol parsing"})
            continue
        lm.set_name(name)
        rd.SetProp("_Name", name)
        try:
            proto = storage.to_proto(lm)
            fragments = storage.to_proto(lm, include_fragment_membership=True)
        except ValueError:
            failures.append({"line": read, "name": name, "reason": "LillyMol proto unsupported"})
            continue
        binary = rd.ToBinary(flags)
        expected = lm.unique_smiles()
        for data in (proto, fragments):
            restored = storage.from_proto(data)
            if restored.unique_smiles() != expected or restored.name() != name:
                raise RuntimeError("LillyMol round trip changed " + name)
        restored_rd = Chem.Mol(binary)
        # Verify readiness before canonicalisation can populate caches.
        if restored_rd.NeedsUpdatePropertyCache() or restored_rd.GetRingInfo().NumRings() != rd.GetRingInfo().NumRings():
            raise RuntimeError("RDKit restored caches are not ready")
        if Chem.MolToSmiles(restored_rd, isomericSmiles=True) != Chem.MolToSmiles(rd, isomericSmiles=True):
            raise RuntimeError("RDKit round trip changed " + name)
        if restored_rd.GetProp("_Name") != name or lm.natoms() != rd.GetNumAtoms():
            raise RuntimeError("Name or cross-toolkit atom-count disagreement: " + name)
        records.append((smiles, name, proto, fragments, binary))
    if not records:
        raise RuntimeError("No common supported molecules")
    print("Common subset: {} / {}; failures {}".format(len(records), read, len(failures)), flush=True)
    cases = [("lillymol", rep, work) for rep in ("smiles", "proto", "proto_fragments")
             for work in ("reconstruct", "rings", "aromaticity")]
    cases += [("rdkit", rep, "processed") for rep in ("smiles", "binary")]
    for case in cases:
        measure(records[:1000], *case)
    samples = {case: [] for case in cases}
    checksum = None
    for repetition in range(args.repeats):
        for case in cases if repetition % 2 == 0 else reversed(cases):
            elapsed, total = measure(records, *case)
            if checksum is not None and total != checksum:
                raise RuntimeError("Workload atom-count checksums differ")
            checksum = total
            samples[case].append(elapsed)
            print(repetition + 1, *case, "{:.6f}".format(elapsed), flush=True)
    with (args.output_dir / "timings.csv").open("w", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(["toolkit", "representation", "workload", "molecules", "median_seconds",
                         "min_seconds", "max_seconds", "molecules_per_second"])
        for (toolkit, rep, work), times in samples.items():
            median = statistics.median(times)
            writer.writerow([toolkit, rep, work, len(records), median, min(times), max(times), len(records) / median])
    sizes = {}
    for rep, index in (("lillymol_proto", 2), ("lillymol_proto_fragments", 3), ("rdkit_binary", 4)):
        path = args.output_dir / (rep + ".bin")
        with path.open("wb") as output:
            for record in records:
                data = record[index]
                output.write(struct.pack("<Q", len(data)))
                output.write(data)
        zipped = path.with_suffix(".bin.gz")
        with path.open("rb") as source, gzip.open(str(zipped), "wb", compresslevel=6) as output:
            while chunk := source.read(1024 * 1024):
                output.write(chunk)
        sizes[rep] = {"payload_bytes": sum(len(r[index]) for r in records),
                      "framed_bytes": path.stat().st_size, "gzip_framed_bytes": zipped.stat().st_size}
    metadata = {"python": sys.version, "platform": platform.platform(),
                "rdkit_version": rdBase.rdkitVersion, "lillymol_module": lillymol.__file__,
                "input": str(args.input.resolve()), "input_sha256": hashlib.sha256(args.input.read_bytes()).hexdigest(),
                "input_records": read, "retained": len(records), "failures": failures,
                "repeats": args.repeats, "samples": {"/".join(k): v for k, v in samples.items()},
                "sizes": sizes, "atom_count_checksum": checksum}
    (args.output_dir / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print("Results written to", args.output_dir, flush=True)


if __name__ == "__main__":
    main()
