"""Explore graph-preserving QED SMARTS root changes with LillyMol bindings.

Research helper, not a general SMARTS writer: atom predicates are opaque tokens;
chirality, directional bonds and disconnected/grouped queries are left unchanged.
Every generated candidate is checked against its original labelled graph before
matching. Use qed_query_order.py for independent larger-set validation/timing.
"""
import argparse
import hashlib
import json
from pathlib import Path
import random
import re
import statistics
import time

import lillymol as lm


def parse(smarts):
    atoms, edges = [], []
    current, pending, rings, branches = None, '', {}, []
    i = 0
    while i < len(smarts):
        c = smarts[i]
        if c == '(':
            if current is None:
                raise ValueError('grouped/disconnected SMARTS')
            branches.append(current)
            i += 1
            continue
        if c == ')':
            current = branches.pop()
            i += 1
            continue
        if c == '.':
            raise ValueError('disconnected SMARTS')
        if c.isdigit() or c == '%':
            size = 3 if c == '%' else 1
            label = smarts[i:i+size]
            if label in rings:
                other, bond = rings.pop(label)
                if pending and bond and pending != bond:
                    raise ValueError('conflicting ring bonds')
                edges.append((other, current, pending or bond))
            else:
                rings[label] = (current, pending)
            pending = ''
            i += size
            continue
        if c in '/\\':
            raise ValueError('directional bonds are not supported')
        if c in '-=#:~@!&;':
            pending += c
            i += 1
            continue
        if c == '[':
            start, depth = i, 1
            i += 1
            while depth:
                depth += (smarts[i] == '[') - (smarts[i] == ']')
                i += 1
            atom = smarts[start:i]
        else:
            atom = smarts[i:i+2] if smarts[i:i+2] in ('Cl', 'Br', 'se', 'as') else c
            if not re.fullmatch(r'[A-Za-z*]+', atom):
                raise ValueError(smarts[i:])
            i += len(atom)
        if '@' in atom:
            raise ValueError('chirality is not supported')
        node = len(atoms)
        atoms.append(atom)
        if current is not None:
            edges.append((current, node, pending))
        current, pending = node, ''
    if rings or branches or pending:
        raise ValueError('incomplete graph')
    return atoms, edges


def priority(atom):
    if atom == '*':
        return 100
    if atom in ('C', 'c', 'a', 'A'):
        return 90
    if any(x in atom for x in ('+', '-')):
        return 5
    if atom in ('I', 'Br', 'Cl', 'S', 's', 'P'):
        return 10
    if atom in ('N', 'n', 'O', 'o', 'F'):
        return 30
    return 50


def rewrite(atoms, edges, root):
    adjacency = [[] for _ in atoms]
    for k, (a, b, _) in enumerate(edges):
        adjacency[a].append((b, k))
        adjacency[b].append((a, k))
    visited, tree, closures = set(), {}, set()
    def visit(a, parent_edge=-1):
        visited.add(a)
        tree[a] = []
        for b, edge in sorted(adjacency[a], key=lambda p: (priority(atoms[p[0]]), p[0])):
            if edge == parent_edge:
                continue
            if b in visited:
                if (a, edge) not in tree.get(b, []):
                    closures.add(edge)
                continue
            tree[a].append((b, edge))
            visit(b, edge)
    visit(root)
    marks = [[] for _ in atoms]
    emitted = set()
    for label, edge in enumerate(sorted(closures), 1):
        a, b, _ = edges[edge]
        marks[a].append((label, edge))
        marks[b].append((label, edge))
    order = []
    def emit(a):
        order.append(a)
        result = atoms[a]
        for label, edge in marks[a]:
            bond = '' if edge in emitted else edges[edge][2]
            emitted.add(edge)
            result += bond + (str(label) if label < 10 else '%' + str(label))
        children = tree[a]
        for k, (b, edge) in enumerate(children):
            branch = edges[edge][2] + emit(b)
            result += '(' + branch + ')' if k + 1 < len(children) else branch
        return result
    result = emit(root)
    # Verify every token and bond survived exactly, using the known permutation.
    aa, ee = parse(result)
    assert aa == [atoms[i] for i in order], (result, atoms, aa)
    normal = lambda graph: sorted((min(a,b), max(a,b), bond) for a,b,bond in graph)
    assert normal([(order[a], order[b], bond) for a,b,bond in ee]) == normal(edges), result
    return result


def query(smarts):
    q = lm.TSubstructure()
    q.set_max_matches_to_find(1)
    if not q.add_query_from_smarts(smarts):
        raise ValueError(smarts)
    return q


def measure(q, molecules, repeats=3):
    samples = []
    hits = None
    for _ in range(repeats):
        start = time.perf_counter()
        hits = bytes(q.substructure_search(molecules))
        samples.append(time.perf_counter() - start)
    return statistics.median(samples), hits, samples


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--queries',type=Path,required=True)
    parser.add_argument('--smiles',required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    molecules=lm.slurp(args.smiles)
    assert molecules
    for m in molecules:
        m.compute_aromaticity_if_needed()
    lines=args.queries.read_text().splitlines()
    results=[]
    rng=random.Random(741)
    for line in lines:
        smarts,name=line.split(maxsplit=1)
        baseline=query(smarts)
        original_time, original_hits, _=measure(baseline,molecules)
        candidates={smarts}
        try:
            atoms,edges=parse(smarts)
            if len(set(atoms))>1:
                candidates.update(rewrite(atoms,edges,root) for root in range(len(atoms)))
        except ValueError:
            pass
        candidates=sorted(candidates)
        rng.shuffle(candidates)
        timings=[]
        for candidate in candidates:
            q=query(candidate)
            seconds,hits,samples=measure(q,molecules)
            if hits != original_hits:
                raise RuntimeError((name,smarts,candidate,'different matches'))
            timings.append((seconds,candidate))
        timings.sort()
        best_time,best=timings[0]
        # Recheck the original alongside the winner after the exploration pass.
        q=query(best)
        a,b=[],[]
        for repeat in range(7):
            order=[(baseline,a),(q,b)] if repeat%2==0 else [(q,b),(baseline,a)]
            for test,dest in order:
                seconds,hits,_=measure(test,molecules,repeats=1)
                assert hits==original_hits
                dest.append(seconds)
        old,new=statistics.median(a),statistics.median(b)
        retain=best!=smarts and new < old*.95 and old-new > .0005
        chosen=best if retain else smarts
        results.append(dict(name=name,original=smarts,proposed=best,chosen=chosen,
                            old_seconds=old,new_seconds=new,old_samples=a,new_samples=b,
                            hits=sum(original_hits),candidates=len(candidates)))
        print(name, 'changed' if retain else 'keep', round(old,5),round(new,5),flush=True)
    args.output.write_text(json.dumps(results,indent=2)+'\n')
    args.output.with_suffix('.smt').write_text(''.join(r['chosen']+' '+r['name']+'\n' for r in results))


if __name__=='__main__':
    main()
