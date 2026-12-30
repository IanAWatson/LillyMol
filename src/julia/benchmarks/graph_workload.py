#!/usr/bin/env python3
"""Host-language BFS and recursive simple-path benchmarks, without native graph algorithms."""
import argparse
import gc
import statistics
import time
from pathlib import Path


def separation(numbers, neighbours):
    """Maximum finite heteroatom shortest-path distance; zero if no connected pair."""
    hetero = [i for i, z in enumerate(numbers) if z not in (1, 6)]
    best = 0
    for source in hetero:
        distances = [-1] * len(numbers)
        distances[source] = 0
        queue = [source]
        head = 0
        while head < len(queue):
            atom = queue[head]
            head += 1
            for other in neighbours(atom):
                if distances[other] >= 0:
                    continue
                distances[other] = distances[atom] + 1
                queue.append(other)
        for other in hetero:
            best = max(best, distances[other])
    return best


def paths(numbers, neighbours, length=5):
    """Count undirected simple paths of exactly length bonds, including all atom types."""
    seen = [False] * len(numbers)

    def visit(atom, remaining):
        if remaining == 0:
            return 1
        seen[atom] = True
        count = 0
        for other in neighbours(atom):
            if not seen[other]:
                count += visit(other, remaining - 1)
        seen[atom] = False
        return count

    return sum(visit(atom, length) for atom in range(len(numbers))) // 2


def measure(function, repeats):
    reference = function()
    timings = []
    for _ in range(repeats):
        gc.collect()
        start = time.perf_counter()
        result = function()
        timings.append(time.perf_counter() - start)
        if result != reference:
            raise ValueError('results changed across repetitions')
    return statistics.median(timings), reference


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input')
    parser.add_argument('--backend', choices=('lillymol', 'rdkit'), required=True)
    parser.add_argument('--limit', type=int, default=10000)
    parser.add_argument('--repeats', type=int, default=5)
    parser.add_argument('--values', type=Path)
    args = parser.parse_args()
    if args.limit <= 0 or args.repeats <= 0:
        parser.error('limit and repeats must be positive')
    if args.values and (args.values.resolve() == Path(args.input).resolve() or
                        (args.values.exists() and args.values.samefile(args.input))):
        parser.error('values must not overwrite input')
    start = time.perf_counter()
    if args.backend == 'lillymol':
        import lillymol
        molecules = lillymol.slurp(args.input, max_molecules=args.limit)
        number = lambda m: [m.atomic_number(i) for i in range(m.natoms())]
        neighbours = lambda m, i: m.connections(i)
    else:
        from rdkit import Chem
        import itertools
        # The supplier removes explicit H even with sanitize=False. Use the
        # parser option instead so every input atom remains in the graph.
        params = Chem.SmilesParserParams()
        params.removeHs = False
        molecules = []
        with open(args.input) as source:
            for row, line in enumerate(itertools.islice(source, args.limit), 1):
                tokens = line.split(None, 1)
                molecule = Chem.MolFromSmiles(tokens[0], params) if tokens else None
                if molecule is None:
                    raise ValueError(f'RDKit rejected record {row}')
                molecules.append(molecule)
        number = lambda m: [a.GetAtomicNum() for a in m.GetAtoms()]
        neighbours = lambda m, i: [a.GetIdx() for a in m.GetAtomWithIdx(i).GetNeighbors()]
    read_seconds = time.perf_counter() - start
    if not molecules or any(m is None for m in molecules):
        raise ValueError('empty input or rejected molecule')
    def extract():
        result = []
        for m in molecules:
            numbers = number(m)
            result.append((numbers, [neighbours(m, i) for i in range(len(numbers))]))
        return result
    extraction, graphs = measure(extract, args.repeats)
    print('backend\tworkload\tphase\tmolecules\tmedian_seconds\tchecksum')
    print(f'python/{args.backend}\tgraph\tread\t{len(molecules)}\t{read_seconds:.6f}\t0')
    print(f'python/{args.backend}\tgraph\textract\t{len(molecules)}\t{extraction:.6f}\t0')
    outputs = []
    for name, algorithm in [('hetero_separation', separation), ('paths5', paths)]:
        def direct():
            return [algorithm(number(m), lambda i: neighbours(m, i)) for m in molecules]
        def cached(data):
            return [algorithm(numbers, adjacency.__getitem__) for numbers, adjacency in data]
        direct_time, reference = measure(direct, args.repeats)
        cached_time, values = measure(lambda: cached(graphs), args.repeats)
        total_time, total_values = measure(lambda: cached(extract()), args.repeats)
        if reference != values or reference != total_values:
            raise ValueError('direct and extracted graph results differ')
        outputs.append(reference)
        for phase, seconds in [('direct', direct_time), ('cached', cached_time), ('total', total_time)]:
            print(f'python/{args.backend}\t{name}\t{phase}\t{len(molecules)}\t{seconds:.6f}\t{sum(reference)}')
    if args.values:
        args.values.write_text(''.join(f'{a},{b}\n' for a, b in zip(*outputs)))


if __name__ == '__main__':
    main()
