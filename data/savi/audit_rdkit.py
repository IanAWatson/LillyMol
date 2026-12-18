#!/usr/bin/env python3
"""Optional source audit; RDKit is not needed to use the native reactions."""
import argparse
import json
from pathlib import Path

from rdkit import Chem, RDLogger, __version__
from rdkit.Chem import rdChemReactions


def audit(root):
    RDLogger.DisableLog('rdApp.warning')
    source = json.loads((root / 'source/smirks.json').read_text())
    result = {'rdkit_version': __version__, 'templates': [], 'examples': []}
    failures = []
    for number, family in source.items():
        if number.startswith('_'):
            continue
        for group, variants in enumerate(family['smirks']):
            for variant, smarts in enumerate(variants):
                record = {'id': int(number), 'group': group, 'variant': variant}
                try:
                    reaction = rdChemReactions.ReactionFromSmarts(smarts)
                    record['parsed'] = reaction is not None
                    if reaction is not None:
                        record['reactants'] = reaction.GetNumReactantTemplates()
                except Exception as exc:
                    record.update(parsed=False, error=str(exc))
                result['templates'].append(record)
                if not record['parsed']:
                    failures.append(record)
    for example in json.loads((root / 'examples.json').read_text()):
        smarts = source[str(example['id'])]['smirks'][example['source_group']][example['source_variant']]
        reaction = rdChemReactions.ReactionFromSmarts(smarts)
        actual = set()
        invalid = 0
        reactants = tuple(Chem.MolFromSmiles(s) for s in example['reactants'])
        for products in reaction.RunReactants(reactants):
            try:
                for product in products:
                    Chem.SanitizeMol(product)
                actual.add('.'.join(sorted(Chem.MolToSmiles(p) for p in products)))
            except Exception:
                invalid += 1
        expected = {Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in example['products']}
        # The source SMARTS file does not itself apply the separate KILL rules.
        needs_filter = example.get('requires_kill_filter', False)
        agrees = expected.issubset(actual) if needs_filter else expected == actual
        record = {'case': example['case'], 'expected_present': agrees,
                  'requires_separate_kill_filter': needs_filter,
                  'products': sorted(actual), 'invalid_products': invalid}
        result['examples'].append(record)
        if not agrees or invalid:
            failures.append(record)
    return result, failures


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, help='Write JSON here instead of stdout')
    args = parser.parse_args()
    result, failures = audit(Path(__file__).resolve().parent)
    text = json.dumps(result, indent=2) + '\n'
    if args.output:
        args.output.write_text(text)
    else:
        print(text, end='')
    return bool(failures)


if __name__ == '__main__':
    raise SystemExit(main())
