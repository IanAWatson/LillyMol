#!/usr/bin/env python3
"""Time warm, memory-resident host-language molecular-property workloads.

Workloads are fraction_sp3, aromatic_acid and lipinski. All chemical selection
and counting run in Python using primitive C++ graph/atom properties. No SMARTS
search or whole-descriptor routine is used except the optional, separately
labelled RDKit fraction_sp3 native reference.
"""
import argparse
import gc
import itertools
import statistics
import sys
import time
from pathlib import Path


def lillymol_kernel(sp3_type):
    def fraction(molecule):
        carbons = sp3 = 0
        for atom in range(molecule.natoms()):
            if molecule.atomic_number(atom) != 6:
                continue
            carbons += 1
            sp3 += molecule.hybridization(atom) == sp3_type
        return sp3 / carbons if carbons else 0.0
    return fraction


def rdkit_kernel(sp3_type):
    def fraction(molecule):
        carbons = sp3 = 0
        for atom in molecule.GetAtoms():
            if atom.GetAtomicNum() != 6:
                continue
            carbons += 1
            sp3 += atom.GetHybridization() == sp3_type
        return sp3 / carbons if carbons else 0.0
    return fraction


def lillymol_hydrogens(molecule, atom):
    # Native implicit H includes bracket-specified H. Count actual H nodes here.
    hydrogens = molecule.implicit_hydrogens(atom)
    for neighbour in molecule.connections(atom):
        hydrogens += molecule.atomic_number(neighbour) == 1
    return hydrogens


def rdkit_hydrogens(atom):
    # RDKit keeps bracket-specified H separately from valence-derived implicit H.
    hydrogens = atom.GetNumImplicitHs() + atom.GetNumExplicitHs()
    for neighbour in atom.GetNeighbors():
        hydrogens += neighbour.GetAtomicNum() == 1
    return hydrogens


def lipinski_lillymol(molecule):
    donors = acceptors = 0
    for atom in range(molecule.natoms()):
        if molecule.atomic_number(atom) in (7, 8):
            acceptors += 1
            donors += lillymol_hydrogens(molecule, atom)
    return donors, acceptors


def lipinski_rdkit(molecule):
    donors = acceptors = 0
    for atom in molecule.GetAtoms():
        if atom.GetAtomicNum() in (7, 8):
            acceptors += 1
            donors += rdkit_hydrogens(atom)
    return donors, acceptors


def acid_lillymol_kernel(single, double):
    def aromatic_acid(molecule):
        for carbon in range(molecule.natoms()):
            if (molecule.atomic_number(carbon) != 6 or molecule.ncon(carbon) != 3
                    or molecule.formal_charge(carbon) != 0 or molecule.is_aromatic(carbon)):
                continue
            carbonyl = hydroxyl = aromatic = False
            for neighbour in molecule.connections(carbon):
                bond = molecule.bond_type_between_atoms(carbon, neighbour)
                if bond == single and molecule.is_aromatic(neighbour):
                    aromatic = True
                if molecule.atomic_number(neighbour) != 8 or molecule.formal_charge(neighbour) != 0:
                    continue
                if bond == double and molecule.ncon(neighbour) == 1:
                    carbonyl = True
                elif bond == single and lillymol_hydrogens(molecule, neighbour) == 1:
                    heavy = 0
                    for attached in molecule.connections(neighbour):
                        heavy += molecule.atomic_number(attached) != 1
                    hydroxyl = heavy == 1
            if carbonyl and hydroxyl and aromatic:
                return True
        return False
    return aromatic_acid


def acid_rdkit_kernel(single, double):
    def aromatic_acid(molecule):
        for carbon in molecule.GetAtoms():
            if (carbon.GetAtomicNum() != 6 or carbon.GetDegree() != 3
                    or carbon.GetFormalCharge() != 0 or carbon.GetIsAromatic()):
                continue
            carbonyl = hydroxyl = aromatic = False
            for neighbour in carbon.GetNeighbors():
                bond = molecule.GetBondBetweenAtoms(carbon.GetIdx(), neighbour.GetIdx()).GetBondType()
                if bond == single and neighbour.GetIsAromatic():
                    aromatic = True
                if neighbour.GetAtomicNum() != 8 or neighbour.GetFormalCharge() != 0:
                    continue
                if bond == double and neighbour.GetDegree() == 1:
                    carbonyl = True
                elif bond == single and rdkit_hydrogens(neighbour) == 1:
                    heavy = sum(attached.GetAtomicNum() != 1 for attached in neighbour.GetNeighbors())
                    hydroxyl = heavy == 1
            if carbonyl and hydroxyl and aromatic:
                return True
        return False
    return aromatic_acid


def value_columns(value):
    return value if isinstance(value, tuple) else (value,)


def encoded(value, precision):
    return ",".join(format(float(item), precision) for item in value_columns(value))


def checksum(values):
    return ",".join(format(sum(column), ".12g") for column in zip(*(value_columns(v) for v in values)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="headerless SMILES, one molecule per record")
    parser.add_argument("--backend", choices=("lillymol", "rdkit"), required=True)
    parser.add_argument("--workload", choices=("fraction_sp3", "aromatic_acid", "lipinski"),
                        default="fraction_sp3")
    parser.add_argument("--native-reference", action="store_true",
                        help="include the separate RDKit C++ fraction_sp3 baseline; not an interface kernel")
    parser.add_argument("--limit", type=int, default=10000)
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--values", type=Path, help="write scalar results in input order, outside timing")
    args = parser.parse_args()
    if args.limit <= 0 or args.repeats <= 0:
        parser.error("--limit and --repeats must be positive")
    if args.native_reference and (args.backend != "rdkit" or args.workload != "fraction_sp3"):
        parser.error("--native-reference is only available for RDKit fraction_sp3")
    if args.values is not None and (args.values.resolve() == args.input.resolve() or
                                    (args.values.exists() and args.values.samefile(args.input))):
        parser.error("--values must not overwrite the input")
    if args.backend == "lillymol":
        import lillymol
        start = time.perf_counter()
        molecules = lillymol.slurp(str(args.input), max_molecules=args.limit)
        read_seconds = time.perf_counter() - start
        if molecules is None:
            raise ValueError("LillyMol could not read the input; no records are silently skipped")
        if args.workload == "fraction_sp3":
            function = lillymol_kernel(lillymol.Hybridization.SP3)
        elif args.workload == "aromatic_acid":
            function = acid_lillymol_kernel(lillymol.BondType.SINGLE_BOND, lillymol.BondType.DOUBLE_BOND)
        else:
            function = lipinski_lillymol
        kernels = [("scalar", function)]
        version = "LillyMol"
    else:
        import rdkit
        from rdkit import Chem
        start = time.perf_counter()
        supplier = Chem.SmilesMolSupplier(str(args.input), delimiter=" \t", titleLine=False)
        molecules = []
        for row, molecule in enumerate(itertools.islice(supplier, args.limit), 1):
            if molecule is None:
                raise ValueError(f"RDKit rejected input record {row}; use an input accepted by both toolkits")
            molecules.append(molecule)
        read_seconds = time.perf_counter() - start
        if args.workload == "fraction_sp3":
            function = rdkit_kernel(Chem.HybridizationType.SP3)
        elif args.workload == "aromatic_acid":
            function = acid_rdkit_kernel(Chem.BondType.SINGLE, Chem.BondType.DOUBLE)
        else:
            function = lipinski_rdkit
        kernels = [("scalar", function)]
        if args.native_reference:
            from rdkit.Chem import rdMolDescriptors
            kernels.append(("native", rdMolDescriptors.CalcFractionCSP3))
        version = "RDKit " + rdkit.__version__
    if not molecules:
        raise ValueError("input contains no molecules")
    print(f"# Python {sys.version.split()[0]}, {version}; warm in-memory calculation, startup excluded")
    print("backend\tworkload\tmolecules\tread_seconds\tkernel\tmin_seconds\tmedian_seconds\tchecksum")
    reference = None
    for name, function in kernels:
        warm = [function(molecule) for molecule in molecules]
        if reference is None:
            reference = warm
        elif warm != reference:
            raise ValueError(f"{name} differs from scalar results")
        timings = []
        for _ in range(args.repeats):
            gc.collect()
            start = time.perf_counter()
            values = [function(molecule) for molecule in molecules]
            timings.append(time.perf_counter() - start)
            if values != reference:
                raise ValueError("results changed between repetitions")
        print(f"python/{args.backend}\t{args.workload}\t{len(molecules)}\t{read_seconds:.6f}\t{name}\t"
              f"{min(timings):.6f}\t{statistics.median(timings):.6f}\t{checksum(reference)}")
    if args.values is not None:
        args.values.write_text("".join(encoded(value, ".17g") + "\n" for value in reference))


if __name__ == "__main__":
    main()
