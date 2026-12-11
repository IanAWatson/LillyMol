#!/usr/bin/env python3
"""Compare LillyMol bond conjugation with RDKit, aligning by atom endpoints.

Requires RDKit only as a reference. LillyMol reads molecules with slurp(); raw
SMILES are read separately for RDKit so source atom ordering can be verified.
Run with an installed wheel or a matching interpreter via run_python.sh.
This comparison is not a timing benchmark.
"""
import argparse
from collections import Counter
import itertools
import json
from pathlib import Path

from lillymol import slurp
from rdkit import Chem, rdBase


def compare(path, limit=None):
    molecules = slurp(str(path), max_molecules=limit)
    if molecules is None:
        raise ValueError(f'LillyMol could not read {path}')
    with open(path) as source:
        records = (line.split()[0] for line in source if line.strip())
        smiles = list(records if limit is None else itertools.islice(records, limit))
    if len(smiles) != len(molecules):
        raise ValueError('Input records do not align with native reader output')
    params = Chem.SmilesParserParams()
    params.removeHs = False
    summary = Counter()
    differences = []
    for smi, mol in zip(smiles, molecules):
        summary['input_molecules'] += 1
        reference = Chem.MolFromSmiles(smi, params)
        if reference is None:
            summary['rdkit_parse_failures'] += 1
            continue
        if ([a.GetAtomicNum() for a in reference.GetAtoms()] != list(mol.atomic_numbers())):
            summary['atom_alignment_failures'] += 1
            continue
        bonds = mol.bonds()
        endpoints = {tuple(sorted((b.a1(), b.a2()))) for b in bonds}
        ref_endpoints = {tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx())))
                         for b in reference.GetBonds()}
        if endpoints != ref_endpoints:
            summary['connectivity_alignment_failures'] += 1
            continue
        charge_changed = any(mol.formal_charge(i) != reference.GetAtomWithIdx(i).GetFormalCharge()
                             for i in range(mol.natoms()))
        summary['charge_representation_changed'] += charge_changed
        flags = mol.bond_conjugation()
        assert len(flags) == len(bonds)
        summary['compared_molecules'] += 1
        different = False
        for bond, flag in zip(bonds, flags):
            a, b = bond.a1(), bond.a2()
            rb = reference.GetBondBetweenAtoms(a, b)
            summary['compared_bonds'] += 1
            aromatic_changed = bond.is_aromatic() != rb.GetIsAromatic()
            summary['aromaticity_disagreements'] += aromatic_changed
            if bool(flag) == rb.GetIsConjugated():
                continue
            different = True
            summary['conjugation_disagreements'] += 1
            summary['disagreements_with_charge_change'] += charge_changed
            differences.append({'id': mol.name(), 'smiles': smi, 'bond': [a, b],
                                'lillymol': bool(flag), 'rdkit': rb.GetIsConjugated(),
                                'charge_representation_changed': charge_changed,
                                'aromaticity_changed': aromatic_changed})
        summary['molecules_with_disagreements'] += different
    return {'rdkit_version': rdBase.rdkitVersion, **summary}, differences


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    parser.add_argument('--max-molecules', type=int)
    parser.add_argument('--differences', type=Path, help='write detailed disagreements as JSON')
    args = parser.parse_args()
    summary, differences = compare(args.input, args.max_molecules)
    print(json.dumps(summary, indent=2, sort_keys=True))
    if args.differences:
        args.differences.write_text(json.dumps(differences, indent=2) + '\n')


if __name__ == '__main__':
    main()
