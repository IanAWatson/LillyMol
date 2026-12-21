"""Find ring closures that change only the atoms that form the new ring.

For each pair (open, closed), where the closed molecule is the open molecule
with one extra ring bond, the two molecules are compared atom by atom in their
original form. A feature is (element, hcount, formal charge, aromatic, number of
bonds). The pair is a pure closure when the only atoms whose feature
differs are the two atoms that the new bond joins. That is the minimal change
for a ring closure; a pair that also changes other atoms is usually a
coincidental skeleton match between unrelated molecules.

Output is one line per pair, sorted by the GFP (LillyMol standard fingerprint)
distance between the two molecules (smaller is more similar):
  dist ringsize ring open_name open_smiles closed_name closed_smiles bond far near

  dist      GFP distance between open and closed. Pairs near 0 are close analogues.
  ringsize  size of the ring formed by the closure.
  ring      the atoms of the new ring, in order, as element symbols. Use this to
            group pairs by the type of ring formed.
  far       changed atoms more than RADIUS bonds from both closure atoms.
  near      changed atoms within RADIUS bonds of a closure atom.

Pairs are pure closures when far=0 and near=2. With --all, every pair is written.

Usage: ${LILLYMOL_HOME}/run_python.sh ${LILLYMOL_HOME}/contrib/bin/ring_closure_local.py [--all] input.smi > ring_closures.tsv

Input is a smiles file, optionally with a name in the second column.
"""
import argparse
import sys
from collections import defaultdict
from lillymol import *

RADIUS = 2


def feature(m, i):
    return (m.atomic_number(i), m.hcount(i), m.formal_charge(i),
            m.is_aromatic(i), m.nbonds(i))


def ring_path(o, a1, a2):
    """Shortest path from a1 to a2 in o, the molecule with the closing bond removed."""
    parent = {a1: None}
    queue = [a1]
    qi = 0
    while qi < len(queue):
        x = queue[qi]
        qi += 1
        if x == a2:
            break
        for k in range(o.ncon(x)):
            y = o.other_atom(x, k)
            if y not in parent:
                parent[y] = x
                queue.append(y)
    path = []
    x = a2
    while x is not None:
        path.append(x)
        x = parent[x]
    path.reverse()
    return path


def read_molecules(path):
    """Yield (name, smiles, original molecule with atom map numbers, reduced molecule)."""
    with open(path) as fh:
        for n, line in enumerate(fh):
            words = line.split()
            if not words:
                continue
            m = Molecule()
            if not m.build_from_smiles(words[0]):
                continue
            # Atom map numbers survive the reduction, so reduced atoms can be
            # traced back to the original molecule.
            for a in range(m.natoms()):
                m.set_atom_map_number(a, a + 1)
            m.compute_aromaticity_if_needed()
            r = Molecule(m)
            r.change_to_graph_form()
            r.compute_aromaticity_if_needed()
            name = words[1] if len(words) > 1 else str(n)
            yield name, words[0], m, r


def run(path, all_pairs, out):
    records = []
    index = defaultdict(list)
    for name, smi, m, r in read_molecules(path):
        records.append((name, smi, m, r))
        index[r.unique_smiles()].append(len(records) - 1)

    gfp_smiles = [rec[1] for rec in records]
    gfp = GFPList.standard()
    gfp.add_smiles(gfp_smiles)

    seen = set()
    rows = []
    for b_id, (bname, bsmi, bm, br) in enumerate(records):
        br.compute_aromaticity_if_needed()
        ring_bonds = [(b.a1(), b.a2()) for b in br.bonds() if b.IsInRing()]
        for a1, a2 in ring_bonds:
            opened = Molecule(br)
            opened.remove_bond_between_atoms(a1, a2)
            key = opened.unique_smiles()
            ranks_o = opened.canonical_ranks()
            path_atoms = ring_path(opened, a1, a2)
            ring = "|".join(br.atomic_symbol(x) for x in path_atoms)
            for a_id in index.get(key, []):
                if a_id == b_id or (a_id, b_id) in seen:
                    continue
                seen.add((a_id, b_id))
                aname, asmi, am, ar = records[a_id]
                ranks_a = ar.canonical_ranks()
                rank_to_a = {ranks_a[y]: y for y in range(ar.natoms())}
                far = near = 0
                for x in range(br.natoms()):
                    y = rank_to_a[ranks_o[x]]
                    ob = br.atom_map_number(x) - 1
                    oa = ar.atom_map_number(y) - 1
                    if feature(bm, ob) != feature(am, oa):
                        d = min(br.bonds_between(x, a1), br.bonds_between(x, a2))
                        if d > RADIUS:
                            far += 1
                        else:
                            near += 1
                if not all_pairs and (far != 0 or near != 2):
                    continue
                dist = gfp.distance(a_id, b_id)
                rows.append((dist, len(path_atoms), ring, aname, asmi, bname, bsmi,
                             f"{a1}-{a2}", far, near))

    rows.sort(key=lambda x: x[0])
    out.write("dist\tringsize\tring\topen_name\topen_smiles\tclosed_name\tclosed_smiles"
              "\tbond\tfar\tnear\n")
    for row in rows:
        out.write(f"{row[0]:.3f}\t" + "\t".join(str(x) for x in row[1:]) + "\n")
    print(f"# pairs written={len(rows)}", file=sys.stderr)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--all", action="store_true",
                        help="write every pair, not just pure closures")
    parser.add_argument("input", help="smiles file")
    args = parser.parse_args()
    run(args.input, args.all, sys.stdout)
