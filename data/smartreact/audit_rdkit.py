#!/usr/bin/env python3
"""Optional independent audit of the source templates used by native examples."""
import argparse
import csv
import gzip
import json
from pathlib import Path

from rdkit import Chem, RDLogger, __version__
from rdkit.Chem import rdChemReactions


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    with gzip.open(root / 'source/templates.txt.gz', 'rt') as source:
        rows = {int(r['template_id']): r for r in csv.DictReader(source, delimiter='\t')}
    with gzip.open(root / 'source/keys.txt.gz', 'rt') as source:
        next(source)
        keys = {r[2]: Chem.MolFromSmarts(r[3])
                for line in source if line.strip() for r in [line.split(None, 3)]}
    RDLogger.DisableLog('rdApp.warning')
    results = []
    failed = False
    for example in json.loads((root / 'examples.json').read_text()):
        row = rows[example['source_template_id']]
        reactants = tuple(Chem.MolFromSmiles(s) for s in example['reactants'])
        categories = row['reactant_categories'].split('.')
        matches = [m.HasSubstructMatch(keys[k]) for m, k in zip(reactants, categories)]
        reaction = rdChemReactions.ReactionFromSmarts(row['reaction_template'])
        products = set()
        invalid = 0
        for outcome in reaction.RunReactants(reactants):
            for molecule in outcome:
                try:
                    Chem.SanitizeMol(molecule)
                    products.add(Chem.MolToSmiles(molecule))
                except Exception:
                    invalid += 1
        expected = {Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in example['products']}
        ok = all(matches) and products == expected and invalid == 0
        failed |= not ok
        results.append({'case': example['case'], 'passed': ok, 'categories_match': matches,
                        'products': sorted(products), 'invalid_products': invalid})
    text = json.dumps({'rdkit_version': __version__, 'examples': results}, indent=2) + '\n'
    if args.output:
        args.output.write_text(text)
    else:
        print(text, end='')
    return failed


if __name__ == '__main__':
    raise SystemExit(main())
