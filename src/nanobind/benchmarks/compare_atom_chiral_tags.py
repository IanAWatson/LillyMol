#!/usr/bin/env python3
"""Compare stored atom tags to RDKit with explicit hydrogens retained.

Run using a matching interpreter via run_python.sh, or an installed wheel.
No standardisation is applied. Input is a SMILES file; native slurp performs
LillyMol input. Both atom identities and connection ordering are checked.
"""
import argparse
from collections import Counter
import itertools
import json
from pathlib import Path

from lillymol import slurp
from rdkit import Chem, rdBase


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    parser.add_argument('--max-molecules', type=int)
    parser.add_argument('--differences', type=Path)
    args = parser.parse_args()
    molecules = slurp(str(args.input), max_molecules=args.max_molecules)
    if molecules is None:
        parser.error('LillyMol input failed')
    with args.input.open() as source:
        records = (line.split()[0] for line in source if line.strip())
        smiles = list(records if args.max_molecules is None else
                      itertools.islice(records, args.max_molecules))
    if len(smiles) != len(molecules):
        parser.error('Input records do not align')
    params = Chem.SmilesParserParams()
    params.removeHs = False
    summary = Counter()
    differences = []
    for smi, mol in zip(smiles, molecules):
        ref = Chem.MolFromSmiles(smi, params)
        if ref is None:
            summary['reference_parse_failures'] += 1
            continue
        if list(mol.atomic_numbers()) != [a.GetAtomicNum() for a in ref.GetAtoms()]:
            summary['atom_alignment_failures'] += 1
            continue
        neighbours = [[] for _ in range(mol.natoms())]
        for bond in mol.bonds():
            a, b = bond.a1(), bond.a2()
            neighbours[a].append(b)
            neighbours[b].append(a)
        ref_neighbours = [[n.GetIdx() for n in a.GetNeighbors()] for a in ref.GetAtoms()]
        if any(sorted(a) != sorted(b) for a, b in zip(neighbours, ref_neighbours)):
            summary['connectivity_alignment_failures'] += 1
            continue
        tags = mol.atom_chiral_tags()
        summary['compared_molecules'] += 1
        summary['compared_atoms'] += mol.natoms()
        for i, tag in enumerate(tags):
            expected = int(ref.GetAtomWithIdx(i).GetChiralTag())
            summary['assigned_lillymol_centres'] += tag != 0
            summary['assigned_rdkit_centres'] += expected != 0
            summary['different_neighbour_orders'] += neighbours[i] != ref_neighbours[i]
            # Convert the reference orientation to native connection order.
            if expected in (1, 2):
                order = [ref_neighbours[i].index(n) for n in neighbours[i]]
                inversions = sum(a > b for j, a in enumerate(order) for b in order[j+1:])
                if inversions % 2:
                    expected = 3 - expected
            if tag != expected:
                summary['different_tags'] += 1
                differences.append(dict(id=mol.name(), smiles=smi, atom=i,
                                        lillymol=tag, rdkit_in_native_order=expected))
    print(json.dumps(dict(rdkit_version=rdBase.rdkitVersion, **summary), indent=2))
    if args.differences:
        args.differences.write_text(json.dumps(differences, indent=2)+'\n')


if __name__ == '__main__':
    main()
