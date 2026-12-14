#!/usr/bin/env python3
"""Compare RDKit QED, LillyMol Python QED and the QED.sh wrapper.

Use a Python environment with both toolkits installed. No standardisation is
applied. Python timings separate molecule loading from scoring; wrapper timings
include process startup, loading, scoring and two-column output to /dev/null.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import statistics
import subprocess
import tempfile
import time


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--smiles', required=True, type=Path)
    parser.add_argument('--home', required=True, type=Path)
    parser.add_argument('--qed', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--repeats', type=int, default=3)
    args = parser.parse_args()
    import lillymol
    import rdkit
    from rdkit import Chem, RDLogger
    from rdkit.Chem import QED
    RDLogger.DisableLog('rdApp.warning')
    lines = args.smiles.read_text().splitlines()
    # Require exactly the same input for every run; fail rather than silently
    # excluding molecules rejected by one toolkit.
    records = [line.split(maxsplit=1) for line in lines if line.strip()]
    report = dict(python=platform.python_version(), platform=platform.platform(),
                  rdkit=rdkit.__version__, molecules=len(records), repeats=args.repeats,
                  input_sha256=hashlib.sha256(args.smiles.read_bytes()).hexdigest(),
                  qed_sha256=hashlib.sha256(args.qed.read_bytes()).hexdigest(),
                  lillymol_module=str(lillymol.__file__), samples=[])
    with tempfile.TemporaryDirectory() as directory:
        home = Path(directory)
        (home / 'data').symlink_to(args.home.resolve() / 'data', target_is_directory=True)
        bindir = home / 'bin' / platform.system()
        bindir.mkdir(parents=True)
        (bindir / 'qed').symlink_to(args.qed.resolve())
        env = dict(os.environ, LILLYMOL_HOME=str(home))
        for repeat in range(args.repeats):
            order = ['rdkit', 'lillymol', 'wrapper']
            order = order[repeat % 3:] + order[:repeat % 3]
            for tool in order:
                start = time.perf_counter()
                if tool == 'wrapper':
                    result = subprocess.run([str(args.home.resolve() / 'contrib/bin/QED.sh'),
                                             str(args.smiles.resolve())], env=env,
                                            stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
                    if result.returncode:
                        raise RuntimeError(result.stderr.decode())
                    row = dict(tool=tool, repeat=repeat, total=time.perf_counter()-start)
                else:
                    if tool == 'rdkit':
                        mols = [Chem.MolFromSmiles(row[0]) for row in records]
                        assert all(m is not None for m in mols), 'RDKit rejected input'
                        score = QED.qed
                    else:
                        mols = lillymol.slurp(str(args.smiles))
                        assert len(mols) == len(records), 'LillyMol rejected input'
                        calculator = lillymol.QED(str(args.home.resolve() / 'data/queries/QED'))
                        score = calculator.qed
                    loaded = time.perf_counter()
                    scores = [score(m) for m in mols]
                    end = time.perf_counter()
                    assert all(s is not None for s in scores), 'QED calculation failed'
                    row = dict(tool=tool, repeat=repeat, load=loaded-start,
                               score=end-loaded, total=end-start, score_sum=sum(scores))
                    del mols, scores
                report['samples'].append(row)
                args.output.write_text(json.dumps(report, indent=2)+'\n')
                print(row, flush=True)
    report['medians'] = {tool: {key: statistics.median(r[key] for r in report['samples']
                              if r['tool'] == tool)
                       for key in (['total'] if tool == 'wrapper' else ['load', 'score', 'total'])}
                       for tool in ['rdkit', 'lillymol', 'wrapper']}
    args.output.write_text(json.dumps(report, indent=2)+'\n')
    print(report['medians'], flush=True)


if __name__ == '__main__':
    main()
