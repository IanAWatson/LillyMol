"""
example_int.py

Minimal smoke test for atom_registry: attach a plain Python int to an
atom, retrieve it, and confirm the attachment survives an atom "copy"
(simulated here, since it just requires the copy to carry the same
void_ptr integer - exactly what LillyMol's real atom copying does).

Run directly:
    python example_int.py

If the LillyMol Python bindings are importable, this uses a real atom
from a real molecule. Otherwise it falls back to the StubAtom in
atom_stub.py, which is enough to exercise AtomRegistry on its own.
"""

from atom_registry import AtomRegistry

try:
    from lillymol import Molecule
    HAVE_LILLYMOL = True
except ImportError:
    HAVE_LILLYMOL = False
    from atom_stub import StubAtom


def get_atom():
    """Return a single atom to experiment with."""
    if HAVE_LILLYMOL:
        mol = Molecule()
        mol.build_from_smiles("CCO")
        return mol.atom(0)
    return StubAtom()


def main():
    registry = AtomRegistry()
    atom = get_atom()

    key = registry.attach(atom, 42)
    print(f"Attached value 42 under key {key}")

    recovered = registry.get(atom)
    print(f"Recovered: {recovered!r} (type {type(recovered).__name__})")
    assert recovered == 42

    # Simulate what happens when LillyMol copies this atom internally:
    # the void_ptr bit pattern (our integer key) gets copied verbatim,
    # so the copy resolves to the same object with no extra bookkeeping.
    atom_copy = get_atom()
    atom_copy.set_void_ptr(atom.get_void_ptr())
    print(f"Copy of the atom resolves to: {registry.get(atom_copy)!r}")

    released = registry.release(atom)
    print(f"Released value: {released!r}")
    print(f"After release, get(atom) returns: {registry.get(atom)!r}")

    # Note: releasing `atom` does not affect `atom_copy` - it still
    # holds the same integer key, which the registry no longer
    # recognizes now that the entry has been popped.
    print(f"atom_copy still resolves to: {registry.get(atom_copy)!r}")

    print(f"Registry size at end: {len(registry)}")


if __name__ == "__main__":
    main()
