#!/usr/bin/env python3
"""Look up the ring systems of molecules in precomputed rings databases.

Wraps the LillyMol smi2rings_bdb executable in LOOKUP mode.

Every collection under the collections directory that contains a
<collection>.rings.bdb database becomes a flag: a directory named `chembl`
gives `-chembl`, a directory named `takeda` gives `-takeda`. Any number of
collection flags may be given, in any order.

The options that must match how the databases were built (see
contrib/bin/Makefile.collection, STORE rule) are fixed by this wrapper.
The -j qualifier that selects how rings are matched is chosen with --match:

  ring          bare ring; substitution pattern ignored (-j ring)
  substitution  substitution pattern preserved (-j iso)        [default]
  environment   attachment environment preserved (-j env)

Only the rarest ring system of each molecule is reported (-a) unless
--all-rings is given. The wrapper always adds -d LOOKUP, -n and -g all
(query standardisation, as used to build the collections).

Options the wrapper does not know are passed through unchanged, in order,
to smi2rings_bdb. Passing -d or -f is an error: use the collection flags and
--min-examples / --rejects instead.

Examples:
  smi2rings_lookup.py -takeda -chembl query.smi
  smi2rings_lookup.py -takeda --match=environment --min-examples=10 query.smi
  smi2rings_lookup.py -takeda --all-rings --echo-command -v query.smi
  smi2rings_lookup.py -chembl --dry-run query.smi        # show command only
  smi2rings_lookup.py --list-collections

Wrapper options accept hyphens or underscores, e.g. --min-examples and
--min_examples.

Environment:
  LILLYMOL_COLLECTIONS_DIR   collections directory, required unless --collections-dir
                          is given. Each collection is a subdirectory holding
                          <name>.rings.bdb, see docs/Molecule_Tools/smi2rings.md
  LILLYMOL_HOME           used to locate smi2rings_bdb (overridden by --smi2rings)
"""

from __future__ import annotations

import argparse
import os
import platform
import re
import shlex
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

COLLECTIONS_ENV = "LILLYMOL_COLLECTIONS_DIR"
NO_COLLECTIONS_DIR = (
    f"no collections directory: give --collections-dir or set {COLLECTIONS_ENV}. "
    "Build collections with contrib/bin/Makefile.collection, see "
    "docs/Molecule_Tools/smi2rings.md (Building collections)."
)
DB_SUFFIX = ".rings.bdb"

# Must match the STORE rule in contrib/bin/Makefile.collection, minus the
# per-run pieces (-d, -n) and the -j ring/iso/env matching qualifiers.
BUILD_OPTIONS = [
    "-c",
    "-N", "add",
    "-z", "10",
    "-R", "8",
    "-j", "double",
    "-j", "spiro",
]

# -j env=UST:ACHRY both sets the atom typing used for environment labels and
# switches environment lookup on. It must only be given for environment mode:
# when present, smi2rings_bdb tries the environment lookup first and returns
# that hit, whatever other -j qualifier was given, so ring and substitution
# lookups would silently be answered by the environment key.
MATCH_QUALIFIERS = {
    "ring": ["-j", "ring"],
    "substitution": ["-j", "iso"],
    "environment": ["-j", "env=UST:ACHRY"],
}
DEFAULT_MATCH = "substitution"
# -j values that select a match mode. Only the one chosen with --match is
# used; passing any of these through -j is an error.
MATCH_QUALIFIER_VALUES = {"ring", "iso", "env", "isocon", "isoatt"}

# Standardisation applied to the query. The collections were built from
# fileconv -g all standardised input (see Makefile.collection), so queries
# are standardised the same way.
LOOKUP_STANDARDISATION = ["-g", "all"]

# Wrapper options recognised before passthrough splitting.
WRAPPER_WITH_VALUE = {"--match", "--min-examples", "--rejects", "--collections-dir", "--smi2rings"}
WRAPPER_FLAGS = {"-h", "--help", "--all-rings", "--echo-command", "--dry-run", "--list-collections"}

# Options the wrapper manages itself; these must not be passed through.
FORBIDDEN_PASSTHROUGH = {
    "-d": "managed by the wrapper; use collection flags such as -takeda",
    "-f": "use --min-examples and --rejects",
}

COLLECTION_NAME = re.compile(r"[A-Za-z][A-Za-z0-9_]*")
# A single-dash token with two or more letters: a collection flag, never a
# smi2rings option (smi2rings options are all single letters).
MULTI_LETTER_FLAG = re.compile(r"-[A-Za-z][A-Za-z0-9_]+")


@dataclass(frozen=True)
class Collection:
    name: str
    db: Path


def discover_collections(root: Path) -> tuple[dict[str, Collection], list[str]]:
    """Return collections found under root, keyed by name, plus warnings."""
    found: dict[str, Collection] = {}
    warnings: list[str] = []
    if not root.is_dir():
        warnings.append(f"collections directory not found: {root}")
        return found, warnings

    for sub in sorted(p for p in root.iterdir() if p.is_dir()):
        candidates = sorted(sub.glob("*" + DB_SUFFIX))
        if not candidates:
            continue
        if not COLLECTION_NAME.fullmatch(sub.name):
            warnings.append(f"skipping {sub}: directory name cannot be a flag")
            continue
        preferred = sub / (sub.name + DB_SUFFIX)
        if preferred in candidates:
            db = preferred
        elif len(candidates) == 1:
            db = candidates[0]
        else:
            names = ", ".join(c.name for c in candidates)
            warnings.append(f"skipping {sub}: several rings databases ({names})")
            continue
        found[sub.name] = Collection(sub.name, db)
    return found, warnings


def split_wrapper_args(argv: list[str]) -> tuple[list[str], list[str]]:
    """Split argv into wrapper tokens (for argparse) and everything else."""
    wrapper: list[str] = []
    rest: list[str] = []
    i = 0
    while i < len(argv):
        tok = argv[i]
        i += 1
        if tok.startswith("--"):
            name, eq, value = tok.partition("=")
            name = "--" + name[2:].replace("_", "-")
            if name in WRAPPER_WITH_VALUE:
                if eq:
                    wrapper.append(f"{name}={value}")
                elif i < len(argv):
                    wrapper += [name, argv[i]]
                    i += 1
                else:
                    wrapper.append(name)  # argparse reports the missing value
                continue
            if name in WRAPPER_FLAGS:
                wrapper.append(name)
                continue
        elif tok in WRAPPER_FLAGS:  # -h
            wrapper.append(tok)
            continue
        rest.append(tok)
    return wrapper, rest


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="smi2rings_lookup.py",
        description="Look up ring systems in precomputed rings databases.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        add_help=False,
    )
    parser.add_argument("-h", "--help", action="store_true",
                        help="show this help and the available collection flags")
    parser.add_argument("--match", choices=sorted(MATCH_QUALIFIERS), default=DEFAULT_MATCH,
                        help="how rings are matched (default: %(default)s)")
    parser.add_argument("--all-rings", action="store_true",
                        help="report all ring systems, not just the rarest (omits -a)")
    parser.add_argument("--min-examples", type=int, metavar="N",
                        help="discard molecules whose rarest ring system has fewer "
                             "than N instances in the database (-f N)")
    parser.add_argument("--rejects", metavar="FILE",
                        help="write discarded molecules to FILE (-f file=FILE); "
                             "requires --min-examples")
    parser.add_argument("--collections-dir", metavar="DIR",
                        default=os.environ.get(COLLECTIONS_ENV),
                        help="directory holding one subdirectory per collection "
                             f"(default: ${COLLECTIONS_ENV})")
    parser.add_argument("--smi2rings", metavar="PATH",
                        help="smi2rings_bdb executable (default: under $LILLYMOL_HOME, "
                             "else from PATH)")
    parser.add_argument("--echo-command", action="store_true",
                        help="print the underlying command to stderr before running it")
    parser.add_argument("--dry-run", action="store_true",
                        help="print the underlying command to stderr and do not run it")
    parser.add_argument("--list-collections", action="store_true",
                        help="list the collections found and exit")
    return parser


def find_smi2rings(explicit: str | None) -> str:
    if explicit:
        return explicit
    home = os.environ.get("LILLYMOL_HOME")
    if home:
        system = platform.system()
        candidate = Path(home) / "bin" / system / "smi2rings_bdb"
        if candidate.is_file():
            return str(candidate)
    return "smi2rings_bdb"  # fall back to PATH


def build_command(exe: str, collections: list[Collection], match: str, all_rings: bool,
                  min_examples: int | None, rejects: str | None,
                  passthrough: list[str]) -> list[str]:
    cmd = [exe, *BUILD_OPTIONS, *LOOKUP_STANDARDISATION, *MATCH_QUALIFIERS[match]]
    for coll in collections:
        cmd += ["-d", str(coll.db)]
    cmd += ["-d", "LOOKUP", "-n"]
    if not all_rings:
        cmd.append("-a")
    if min_examples is not None:
        cmd += ["-f", str(min_examples)]
        if rejects:
            cmd += ["-f", f"file={rejects}"]
    cmd += passthrough
    return cmd


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else list(argv)
    parser = build_parser()

    wrapper_tokens, rest = split_wrapper_args(argv)
    args = parser.parse_args(wrapper_tokens)

    if args.collections_dir is None:
        if args.help:
            print(parser.format_help())
            print(NO_COLLECTIONS_DIR)
            return 0
        parser.error(NO_COLLECTIONS_DIR)

    collections, warnings = discover_collections(Path(args.collections_dir))
    for w in warnings:
        print(f"warning: {w}", file=sys.stderr)

    if args.help or args.list_collections:
        if args.help:
            print(parser.format_help())
        print(f"Collections in {args.collections_dir}:")
        if not collections:
            print("  (none found)")
        for name in sorted(collections):
            print(f"  -{name:<16} {collections[name].db}")
        return 0

    selected: list[Collection] = []
    passthrough: list[str] = []
    for i, tok in enumerate(rest):
        if tok.startswith("-") and tok[1:] in collections:
            selected.append(collections[tok[1:]])
        elif MULTI_LETTER_FLAG.fullmatch(tok):
            available = ", ".join("-" + n for n in sorted(collections)) or "none"
            parser.error(f"unknown collection {tok} (available: {available})")
        elif tok in FORBIDDEN_PASSTHROUGH:
            parser.error(f"{tok}: {FORBIDDEN_PASSTHROUGH[tok]}")
        elif i > 0 and rest[i - 1] == "-j" and (tok in MATCH_QUALIFIER_VALUES or tok.startswith("env=")):
            parser.error(f"-j {tok}: choose the match mode with --match "
                         f"(one mode per lookup)")
        else:
            passthrough.append(tok)

    if not selected:
        parser.error("no collection selected; give one or more collection flags "
                     "(see --list-collections)")
    if args.rejects and args.min_examples is None:
        parser.error("--rejects requires --min-examples")

    cmd = build_command(find_smi2rings(args.smi2rings), selected, args.match,
                        args.all_rings, args.min_examples, args.rejects, passthrough)

    if args.echo_command or args.dry_run:
        print(shlex.join(cmd), file=sys.stderr)
    if args.dry_run:
        return 0

    try:
        return subprocess.run(cmd).returncode
    except FileNotFoundError:
        print(f"error: cannot run {cmd[0]}; set LILLYMOL_HOME or use --smi2rings",
              file=sys.stderr)
        return 127


if __name__ == "__main__":
    sys.exit(main())
