"""
example_dict.py

Slightly more realistic example: attach a dictionary of per-atom
metadata (e.g. computed properties, provenance info) rather than a
bare int. Also demonstrates a consequence of the registry approach
worth understanding: because atom copies share the same key, they
resolve to the *same* underlying Python object, not independent
copies of it - so mutating the dict through one atom is visible
through any other atom sharing that key.

Run directly:
    python example_dict.py
"""

from atom_registry import AtomRegistry

try:
    from lillymol import Molecule
    HAVE_LILLYMOL = True
except ImportError:
    HAVE_LILLYMOL = False
    from atom_stub import StubAtom


def get_atom():
    if HAVE_LILLYMOL:
        mol = Molecule()
        mol.build_from_smiles("CCO")
        return mol.atom(0)
    return StubAtom()


def main():
    registry = AtomRegistry()
    atom = get_atom()

    metadata = {
        "source": "docking_run_014",
        "score": 0.87,
        "flags": ["needs_review"],
    }
    key = registry.attach(atom, metadata)
    print(f"Attached metadata under key {key}: {metadata}")

    recovered = registry.get(atom)
    print(f"Recovered: {recovered}")
    assert recovered is metadata  # same object, not a copy

    # Mutate through the retrieved reference.
    recovered["score"] = 0.91
    recovered["flags"].append("rescored")

    # An atom copy carries the same integer key, so it sees the same
    # live object - including the mutation above. This mirrors how a
    # real LillyMol atom copy behaves: the void_ptr bit pattern is
    # duplicated, not the Python object it happens to reference.
    atom_copy = get_atom()
    atom_copy.set_void_ptr(atom.get_void_ptr())
    print(f"atom_copy sees the same updated metadata: {registry.get(atom_copy)}")

    # If you want each atom to have its own independent copy of the
    # metadata instead of sharing one object, attach a separate copy
    # explicitly rather than relying on registry.attach's identity
    # semantics:
    import copy
    atom2 = get_atom()
    registry.attach(atom2, copy.deepcopy(metadata))
    registry.get(atom2)["score"] = 0.10
    print(f"Independent copy on atom2: {registry.get(atom2)}")
    print(f"Original metadata unaffected: {metadata}")

    registry.clear()
    print(f"After clear(), get(atom) returns: {registry.get(atom)}")
    print(f"Registry size at end: {len(registry)}")


if __name__ == "__main__":
    main()
