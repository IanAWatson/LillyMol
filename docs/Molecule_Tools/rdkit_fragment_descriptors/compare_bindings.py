#!/usr/bin/env python3
"""Compare RDKit's original fragment SMARTS with LillyMol-adapted queries.
Run through LillyMol's run_python.sh with RDKit and NumPy installed.
"""
import argparse
import csv
import gc
import json
from pathlib import Path
import platform
import time

import numpy as np
import lillymol
from rdkit import Chem, rdBase
from rdkit.Chem import rdMolDescriptors


def elapsed(call):
    start = time.perf_counter()
    result = call()
    return result, time.perf_counter() - start


def make_lillymol_queries(patterns):
    queries = lillymol.TSubstructure()
    queries.set_unique_embeddings_only(True)
    queries.set_max_matches_to_find(1000)
    for name, smarts in patterns:
        if not queries.add_query_from_smarts(smarts + ' ' + name):
            raise ValueError('Cannot parse ' + name + ': ' + smarts)
    return queries


def parse_rdkit(smiles):
    with rdBase.BlockLogs():
        return [Chem.MolFromSmiles(s) for s in smiles]


def rdkit_counts(molecules, reorder):
    result = np.full((len(molecules), len(reorder)), -1, dtype=np.int32)
    for i, mol in enumerate(molecules):
        if mol is not None:
            result[i] = np.asarray(rdMolDescriptors.CalcFragmentDescriptors(mol), dtype=np.int32)[reorder]
    return result


def rdkit_changed_counts(molecules, patterns):
    result = np.full((len(molecules), len(patterns)), -1, dtype=np.int32)
    for i, mol in enumerate(molecules):
        if mol is not None:
            result[i] = [len(mol.GetSubstructMatches(q, uniquify=True, maxMatches=1000)) for q in patterns]
    return result


def compare(source, args, original, adapted, queries, changed_queries, changed_indices, rd_changed, reorder):
    lines = [line.split(maxsplit=1) for line in source.read_text().splitlines() if line.strip()]
    smiles = [row[0] for row in lines]
    identifiers = [row[1] if len(row) > 1 else str(i) for i, row in enumerate(lines)]
    names = [n for n, s in adapted]
    timings = {}
    print(source.name + ': parsing ' + str(len(smiles)) + ' molecules', flush=True)
    mols, timings['lillymol_parse'] = elapsed(lambda: [lillymol.MolFromSmiles(s) for s in smiles])
    failures = [i for i, m in enumerate(mols) if m is None]
    if failures:
        raise ValueError('LillyMol parse failures: ' + repr(failures[:10]))
    standardize = lillymol.Standardise()
    standardize.activate_all()
    changed, timings['lillymol_standardize'] = elapsed(lambda: sum(standardize.process(m) > 0 for m in mols))
    standard_smiles, timings['lillymol_write_smiles'] = elapsed(lambda: [m.smiles() for m in mols])
    raw_rd, timings['rdkit_parse_original'] = elapsed(lambda: parse_rdkit(smiles))
    std_rd, timings['rdkit_parse_standardized'] = elapsed(lambda: parse_rdkit(standard_smiles))
    timings['lillymol_search'] = []
    timings['rdkit_search_original'] = []
    timings['rdkit_search_standardized'] = []
    lm = rd_raw = rd_std = None
    for repeat in range(args.repeats):
        # Alternate order to reduce any systematic first-run advantage.
        methods = ['lillymol_search', 'rdkit_search_original']
        if repeat == 0:
            methods.append('rdkit_search_standardized')
        if repeat % 2:
            methods.reverse()
        current = {}
        for method in methods:
            if method == 'lillymol_search':
                values, seconds = elapsed(lambda: np.asarray(queries.num_matches(mols), dtype=np.int32))
            elif method == 'rdkit_search_original':
                values, seconds = elapsed(lambda: rdkit_counts(raw_rd, reorder))
            else:
                values, seconds = elapsed(lambda: rdkit_counts(std_rd, reorder))
            timings[method].append(seconds)
            current[method] = values
            print(source.name, 'repeat', repeat + 1, method, round(seconds, 3), 'seconds', flush=True)
        if repeat:
            assert np.array_equal(lm, current['lillymol_search'])
            assert np.array_equal(rd_raw, current['rdkit_search_original'])
        lm = current['lillymol_search']
        rd_raw = current['rdkit_search_original']
        if repeat == 0:
            rd_std = current['rdkit_search_standardized']
    lm_original = lm.copy()
    if changed_indices:
        counts, timings['lillymol_original_changed_queries'] = elapsed(lambda: np.asarray(changed_queries.num_matches(mols), dtype=np.int32))
        lm_original[:, changed_indices] = counts
    rd_adapted = rd_std.copy()
    if changed_indices:
        counts, timings['rdkit_adapted_changed_queries'] = elapsed(lambda: rdkit_changed_counts(std_rd, rd_changed))
        rd_adapted[:, changed_indices] = counts
    valid_raw = rd_raw[:, 0] >= 0
    valid_std = rd_std[:, 0] >= 0
    pairs = {
        'operational': (lm, rd_raw, valid_raw),
        'standardized_original': (lm, rd_std, valid_std),
        'same_original_queries': (lm_original, rd_std, valid_std),
        'same_adapted_queries': (lm, rd_adapted, valid_std),
        'standardization_changes_rdkit': (rd_raw, rd_std, valid_raw & valid_std),
        'query_adaptation_changes_rdkit': (rd_std, rd_adapted, valid_std),
    }
    stats = {}
    for label, (left, right, mask) in pairs.items():
        differences = (left != right) & mask[:, None]
        stats[label] = {
            'molecules_compared': int(mask.sum()),
            'cells_compared': int(mask.sum()) * len(names),
            'differing_cells': int(differences.sum()),
            'differing_molecules': int(np.any(differences, axis=1).sum()),
            'per_descriptor': {name: int(n) for name, n in zip(names, differences.sum(axis=0))},
        }
    saturated = {label: int((matrix >= 1000).sum()) for label, matrix in [('lillymol', lm), ('rdkit_original', rd_raw), ('rdkit_standardized', rd_std)]}
    report = {
        'source': str(source.resolve()), 'records': len(mols), 'rdkit_version': rdBase.rdkitVersion,
        'platform': platform.platform(), 'repeats': args.repeats, 'standardization_changed_molecules': changed,
        'rdkit_original_parse_failures': int((~valid_raw).sum()),
        'rdkit_standardized_parse_failures': int((~valid_std).sum()),
        'match_cap_1000_cells': saturated, 'timings_seconds': timings, 'comparisons': stats,
    }
    stem = args.out / source.stem
    Path(str(stem) + '.json').write_text(json.dumps(report, indent=2) + '\n')
    np.savez_compressed(str(stem) + '.npz', lillymol=lm, lillymol_original=lm_original,
                        rdkit_original=rd_raw, rdkit_standardized=rd_std, rdkit_adapted=rd_adapted,
                        names=names, smiles=smiles, standardized_smiles=standard_smiles, identifiers=identifiers)
    differing = ((lm != rd_raw) & valid_raw[:, None]) | ((lm != rd_adapted) & valid_std[:, None])
    with Path(str(stem) + '.differences.tsv').open('w') as out:
        writer = csv.writer(out, delimiter='\t')
        writer.writerow(['Record', 'Identifier', 'Descriptor', 'LillyMolAdapted', 'RDKitOriginalInput',
                         'RDKitStandardizedInput', 'RDKitAdaptedStandardized', 'LillyMolOriginal',
                         'OriginalSMILES', 'StandardizedSMILES'])
        for row, col in zip(*np.where(differing)):
            writer.writerow([int(row), identifiers[row], names[col], int(lm[row,col]), int(rd_raw[row,col]),
                             int(rd_std[row,col]), int(rd_adapted[row,col]), int(lm_original[row,col]),
                             smiles[row], standard_smiles[row]])
    print(source.name, 'completed:', {k: v['differing_cells'] for k,v in stats.items()}, flush=True)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('sources', type=Path, nargs='+')
    parser.add_argument('--queries', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--name-map', type=Path, help='Optional LillyMol-to-RDKit descriptor name map')
    parser.add_argument('--repeats', type=int, default=3)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error('--repeats must be positive')
    args.out.mkdir(parents=True, exist_ok=True)
    adapted = []
    for line in args.queries.read_text().splitlines():
        if line.strip() and not line.startswith('#'):
            smarts, name = line.split(maxsplit=1)
            adapted.append((name, smarts))
    name_map_path = args.name_map or args.queries.with_name('rdkit_name_map.tsv')
    aliases = {}
    if name_map_path.exists():
        with name_map_path.open() as inp:
            aliases = {row['LillyMolDescriptor']: row['RDKitDescriptor']
                       for row in csv.DictReader(inp, delimiter='\t')}
    rd_names = list(rdMolDescriptors.GetFragmentDescriptorNames())
    rd_smarts = dict(zip(rd_names, rdMolDescriptors.GetFragmentDescriptorSmarts()))
    assert set(rd_smarts) == {aliases.get(n, n) for n,s in adapted}
    original = [(n, rd_smarts[aliases.get(n, n)]) for n,s in adapted]
    changed_indices = [i for i, ((n,a), (_,b)) in enumerate(zip(adapted,original)) if a != b]
    lillymol.set_aromatic_bonds_lose_kekule_identity(1)
    queries, setup = elapsed(lambda: make_lillymol_queries(adapted))
    changed_queries = make_lillymol_queries([original[i] for i in changed_indices])
    rd_changed = [Chem.MolFromSmarts(adapted[i][1]) for i in changed_indices]
    assert all(q is not None for q in rd_changed)
    reorder = [rd_names.index(aliases.get(n, n)) for n,s in adapted]
    summary = {'query_setup_seconds': setup, 'changed_queries': [adapted[i][0] for i in changed_indices], 'datasets': []}
    for source in args.sources:
        summary['datasets'].append(compare(source,args,original,adapted,queries,changed_queries,changed_indices,rd_changed,reorder))
        gc.collect()
    (args.out / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')


if __name__ == '__main__':
    main()
