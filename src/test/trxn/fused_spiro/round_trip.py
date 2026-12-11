"""Check contraction/expansion using CLI tools, without Python chemistry bindings.

Junction stereochemistry cannot survive conversion of a fusion CH to CH2.
Compare connectivity with same_structures -c while retaining all other atom data.
"""
import os
from pathlib import Path
import subprocess
import sys
import tempfile

trxn = Path(sys.argv[1]).resolve()
same_structures = trxn.with_name('same_structures')
reactions = Path(os.environ['LILLYMOL_HOME']) / 'data/MedchemWizard'


def apply(parent, reaction, stem):
    source = stem.with_suffix('.input.smi')
    source.write_text(parent + '\n')
    subprocess.run([str(trxn), '-r', str(reactions / (reaction + '.rxn')),
                    '-m', 'each', '-z', 'i', '-V', str(stem) + '_bad',
                    '-o', 'usmi', '-S', str(stem), str(source)], check=True,
                   stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    assert Path(str(stem) + '_bad.smi').stat().st_size == 0
    return stem.with_suffix('.smi').read_text().splitlines()


with tempfile.TemporaryDirectory() as directory:
    tmp = Path(directory)
    for line in Path(sys.argv[2]).read_text().splitlines():
        if not line.strip():
            continue
        smiles = line.split()[0]
        reference = tmp / 'reference.smi'
        reference.write_text(smiles + ' reference\n')
        forward = apply(line, 'fused_5_6_to_spiro_5_5', tmp / 'forward')
        assert forward, line
        for product in forward:
            reverse = apply(product, 'spiro_5_5_to_fused_5_6', tmp / 'reverse')
            assert reverse, product
            recovered = False
            for candidate in reverse:
                check = tmp / 'candidate.smi'
                check.write_text(candidate.split()[0] + ' reference\n')
                rc = subprocess.run([str(same_structures), '-c', str(reference), str(check)],
                                    stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                if rc.returncode == 0:
                    recovered = True
                    break
            assert recovered, ('starting connectivity not recovered', line, product)
print('All forward products recover their parent connectivity', file=sys.stderr)
