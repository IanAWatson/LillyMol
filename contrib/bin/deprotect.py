#!/usr/bin/env python3
"""Apply the distributed deprotection catalogue with optional exclusions."""
import json
import os
from pathlib import Path
import re
import subprocess
import sys


def catalogue(home):
    """Read only when listing reactions or selecting a subset."""
    listing = home / 'data/deprotection/REACTIONS'
    entries = []
    seen = set()
    for line in listing.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        filename = Path(os.path.expandvars(line))
        if not filename.is_absolute():
            filename = listing.parent / filename
        identifier = filename.stem
        if identifier in seen:
            raise ValueError(f'duplicate transformation identifier: {identifier}')
        seen.add(identifier)
        entries.append((identifier, filename))
    if not entries:
        raise ValueError(f'no transformations in {listing}')
    return entries


def description(filename):
    # Display-only metadata; multiple_reactions parses the actual reaction proto.
    text = filename.read_text()
    for field in ('name', 'comment'):
        match = re.search(r'^' + field + r'\s*:\s*("(?:[^"\\]|\\.)*")',
                          text, re.MULTILINE)
        if match:
            return json.loads(match.group(1))
    return ''


def main(argv):
    home = Path(os.environ.get('LILLYMOL_HOME') or Path(__file__).resolve().parents[2])
    disabled = set()
    passthrough = []
    help_requested = False
    list_requested = False
    index = 0
    while index < len(argv):
        arg = argv[index]
        if arg == '--':
            passthrough.extend(argv[index + 1:])
            break
        if arg in ('--help', '-h'):
            help_requested = True
        elif arg == '--list':
            list_requested = True
        elif arg == '--disable' or arg.startswith('--disable='):
            if arg == '--disable':
                index += 1
                if index == len(argv) or argv[index].startswith('-'):
                    raise ValueError('--disable requires a transformation identifier')
                value = argv[index]
            else:
                value = arg.split('=', 1)[1]
            if not value or any(not item for item in value.split(',')):
                raise ValueError('--disable requires a transformation identifier')
            disabled.update(value.split(','))
        else:
            passthrough.append(arg)
            # Preserve option arguments, even if a filename or suffix resembles
            # one of our long options. All backend value options are single-letter.
            if arg in ('-E', '-A', '-i', '-g', '-R', '-S', '-o', '-z', '-r',
                       '-V', '-G', '-x', '-J', '-C') and index + 1 < len(argv):
                index += 1
                passthrough.append(argv[index])
        index += 1

    entries = catalogue(home) if disabled or help_requested or list_requested else None
    if help_requested or list_requested:
        if help_requested:
            print("""Usage: deprotect.sh [--disable NAME] [multiple_reactions options] input...

Apply all distributed deprotection reactions, in catalogue order.
  --help, -h       show this help and available transformations
  --list           list available transformations
  --disable NAME   omit a transformation; repeat or use comma-separated names

Other arguments are passed unchanged to multiple_reactions. Output defaults to
SMILES on stdout; use -S stem to write a file. Unchanged molecules are retained.

Examples:
  deprotect.sh input.smi > deprotected.smi
  deprotect.sh --disable benzyl_ether --disable cbz -S products input.smi
  deprotect.sh -J 'appchanged= DEPROTECTED' input.smi

Available transformations:""")
        for identifier, filename in entries:
            print(f'  {identifier:20s} {description(filename)}')
        return 0

    command = [str(home / 'bin' / os.uname().sysname / 'multiple_reactions')]
    if entries is None:
        # Keep the ordinary path cheap: let the C++ reader load the catalogue.
        command.extend(['-R', f'F:{home}/data/deprotection/REACTIONS'])
    else:
        known = {identifier for identifier, _ in entries}
        unknown = disabled - known
        if unknown:
            raise ValueError('unknown transformation(s): ' + ', '.join(sorted(unknown))
                             + '; available: ' + ', '.join(sorted(known)))
        selected = [filename for identifier, filename in entries if identifier not in disabled]
        if not selected:
            raise ValueError('all transformations disabled; select at least one')
        for filename in selected:
            command.extend(['-R', str(filename)])
    command.extend(['-x', '.', '-z', 'w', '-q', '-V', 'drop'])
    if '-S' not in passthrough:
        command.extend(['-S', '-'])
    command.extend(passthrough)
    return subprocess.call(command)


if __name__ == '__main__':
    try:
        sys.exit(main(sys.argv[1:]))
    except (OSError, ValueError) as error:
        print(f'deprotect: {error}', file=sys.stderr)
        sys.exit(1)
