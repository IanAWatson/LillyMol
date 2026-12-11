#!/usr/bin/env python3
"""Contract fused aromatic rings, retaining products that lose at most one aromatic atom.

Run with shrink_aromatic_rings.sh, using LillyMol nanobind bindings. The reaction
supplies both the scaffold query and the transformation; this script filters its
products rather than attempting additional tautomer or Kekule reconstruction.
"""
import argparse
from collections import Counter
from contextlib import ExitStack
import os
from pathlib import Path
import sys

from lillymol import Molecule
from lillymol_reaction import Reaction


def products(mol, reaction, counts):
    """Yield unique accepted products from independent scaffold embeddings."""
    aromatic = mol.aromatic_atom_count()
    seen = set()
    embeddings = reaction.substructure_search_embeddings(mol)
    counts['molecules'] += 1
    if not embeddings:
        counts['unmatched'] += 1
    for embedding in embeddings:
        counts['embeddings'] += 1
        # perform_reaction constructs a fresh product, leaving mol unchanged.
        product = reaction.perform_reaction(mol, embedding)
        if product is None:
            counts['reaction_failed'] += 1
            continue
        if not product.valence_ok():
            counts['invalid_valence'] += 1
            continue
        if aromatic - product.aromatic_atom_count() > 1:
            counts['aromaticity_rejected'] += 1
            continue
        key = product.unique_smiles()
        if key in seen:
            counts['duplicates'] += 1
            continue
        seen.add(key)
        counts['accepted'] += 1
        yield product, embedding[0]


def main(argv=None):
    home = Path(os.environ.get('LILLYMOL_HOME', Path(__file__).resolve().parents[2]))
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', nargs='+', help='SMILES files; - reads standard input')
    parser.add_argument('-r', '--reaction', type=Path,
                        default=home / 'data/MedchemWizard/shrink_6a6a_aromatic_ring.rxn',
                        help='textproto reaction containing the scaffold query and contraction')
    parser.add_argument('-v', '--verbose', action='store_true', help='report processing counts to stderr')
    args = parser.parse_args(argv)
    reaction = Reaction()
    if not reaction.read_proto(str(args.reaction)):
        parser.error(f'cannot read reaction {args.reaction}')
    counts = Counter()
    try:
        for fname in args.input:
            with ExitStack() as stack:
                source = sys.stdin if fname == '-' else stack.enter_context(open(fname))
                for lineno, line in enumerate(source, 1):
                    if not line.strip() or line.lstrip().startswith('#'):
                        continue
                    fields = line.split(maxsplit=1)
                    mol = Molecule()
                    if not mol.build_from_smiles(fields[0]):
                        raise ValueError(f'{fname}:{lineno}: invalid SMILES')
                    name = fields[1].strip() if len(fields) == 2 else ''
                    for product, atom in products(mol, reaction, counts):
                        print(f'{product.unique_smiles()} {name} shrink_atom={atom}'.strip())
    except (OSError, ValueError) as exc:
        print(f'{parser.prog}: {exc}', file=sys.stderr)
        return 1
    if args.verbose:
        for key in ('molecules', 'unmatched', 'embeddings', 'reaction_failed',
                    'invalid_valence', 'aromaticity_rejected', 'duplicates', 'accepted'):
            print(f'{key}: {counts[key]}', file=sys.stderr)
    return 0


if __name__ == '__main__':
    sys.exit(main())
