"""
atom_stub.py

Minimal stand-in for a LillyMol Atom, exposing only the two methods
AtomRegistry needs: set_void_ptr(int) and get_void_ptr() -> int.

This exists purely so the example scripts in this directory can be run
and understood without requiring a built LillyMol Python extension on
hand. Real code should use an actual lillymol.Molecule/Atom instead of
StubAtom - see the "Binding requirements" section of README.md for
what the real set_void_ptr/get_void_ptr bindings need to do on the
C++ side.
"""


class StubAtom:
    def __init__(self):
        self._void_ptr = 0

    def set_void_ptr(self, value: int) -> None:
        self._void_ptr = value

    def get_void_ptr(self) -> int:
        return self._void_ptr

    def __repr__(self) -> str:
        return f"StubAtom(void_ptr={self._void_ptr})"
