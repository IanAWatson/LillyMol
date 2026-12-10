"""Find pairs (open, closed) where closed = open + one ring-closing bond.

Both molecules are reduced with LillyMol's graph form. Element-aware mode uses
change_to_graph_form(); --blind also translates every atom to carbon with the
Mol2Graph all-atoms-carbon option. Each closed molecule produces one key per
ring bond: unique_smiles of the reduced molecule with that bond removed. An open
molecule pairs with it when its reduced key is the same. Ring bonds are never
bridges, so removing one keeps the molecule connected.

Usage: ${LILLYMOL_HOME}/run_python.sh ${LILLYMOL_HOME}/contrib/bin/ring_closure_pairs.py [--blind] input.smi > pairs.tsv
"""
import sys
from collections import defaultdict
from lillymol import *


def reduced(m, blind):
    """Copy of m in graph form. Copy, so the numbering of m is kept."""
    r = Molecule(m)
    if blind:
        options = Mol2Graph()
        options.set_all_atoms_carbon(True)
        r.to_graph(options)
    else:
        r.change_to_graph_form()
    return r


def run(path, blind):
    names = {}
    reduced_of = {}
    index = defaultdict(list)
    with open(path) as fh:
        for n, line in enumerate(fh):
            words = line.split()
            if not words:
                continue
            m = Molecule()
            if not m.build_from_smiles(words[0]):
                continue
            r = reduced(m, blind)
            names[n] = (words[1] if len(words) > 1 else str(n), words[0])
            reduced_of[n] = r
            index[r.unique_smiles()].append(n)

    pairs = 0
    seen = set()
    for b_id, r in reduced_of.items():
        r.compute_aromaticity_if_needed()
        ring_bonds = [(b.a1(), b.a2()) for b in r.bonds() if b.IsInRing()]
        for a1, a2 in ring_bonds:
            opened = Molecule(r)
            opened.remove_bond_between_atoms(a1, a2)
            key = opened.unique_smiles()
            ring_size = opened.bonds_between(a1, a2) + 1
            for a_id in index.get(key, []):
                if a_id == b_id or (a_id, b_id) in seen:
                    continue
                seen.add((a_id, b_id))
                pairs += 1
                print("\t".join([
                    "open:" + names[a_id][0], names[a_id][1],
                    "closed:" + names[b_id][0], names[b_id][1],
                    f"bond:{a1}-{a2}", key, f"ringsize:{ring_size}"]))
    print(f"# molecules={len(names)} pairs={pairs}", file=sys.stderr)


if __name__ == "__main__":
    blind = "--blind" in sys.argv
    args = [a for a in sys.argv[1:] if a != "--blind"]
    run(args[0], blind)
