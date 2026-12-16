"""
atom_registry.py

A lightweight helper for attaching arbitrary Python objects to LillyMol
Atom objects via the C++-side `void*` (void_ptr) mechanism.

Background
----------
LillyMol's Atom class exposes a raw, untyped `void*` slot intended as a
convenience for callers to associate arbitrary external data with an
atom. LillyMol itself never reads or writes through this pointer - it
is pure storage, and it is copied byte-for-byte whenever an Atom is
copied internally (molecule copy construction, `add_atom`, and other
internal restructuring).

Storing a raw Python object pointer directly in that slot is unsafe:

  - Python's garbage collector has no visibility into a C++-side
    pointer, so unless you manually incref/decref the object, it can
    be freed while the atom still "points" to it.
  - Even with manual refcounting, LillyMol's internal atom-copying
    does not know to bump the refcount when it duplicates an atom, so
    a single incref can end up backing multiple atom copies, leading
    to premature frees or permanent leaks depending on destruction
    order.

This module sidesteps both problems by never storing a Python object
pointer in void_ptr at all. Instead:

  - Python objects live in an ordinary Python dict (the "registry"),
    which Python's own garbage collector understands perfectly.
  - The only thing stored in the atom's void_ptr is a small integer
    key into that dict.

Because LillyMol only ever copies the integer bit pattern, atom copies
that share the same key simply continue to resolve to the same live
Python object - nothing dangles, nothing double-frees, and no C++-side
change is required to make this safe.

See README.md in this directory for a full walkthrough and two worked
examples (a plain integer, then a dictionary).
"""

import itertools
from typing import Any, Optional


class AtomRegistry:
    """Associates arbitrary Python objects with LillyMol Atom objects.

    Works by storing a small integer key in the atom's void_ptr slot
    (via set_void_ptr / get_void_ptr) and keeping the actual Python
    object in an ordinary dict owned by this registry instance.

    A registry is intentionally not a global singleton - create one
    registry per logical scope (a script, a batch job, a single
    molecule-processing session) so keys and lifetimes stay easy to
    reason about. A shared module-level instance, `default_registry`,
    is provided below for quick scripts where that distinction doesn't
    matter.
    """

    # Sentinel meaning "nothing attached". LillyMol Atom objects
    # initialize void_ptr to 0/nullptr, so 0 is never a real key.
    UNSET = 0

    def __init__(self):
        self._store: dict[int, Any] = {}
        self._counter = itertools.count(start=1)

    def attach(self, atom, obj: Any) -> int:
        """Attach obj to atom, returning the key that was stored.

        If atom already has something attached, the previous entry is
        released first, so overwriting an atom's attachment does not
        leave an orphaned entry sitting in the registry forever.
        """
        self.release(atom)
        key = next(self._counter)
        self._store[key] = obj
        atom.set_void_ptr(key)
        return key

    def get(self, atom) -> Optional[Any]:
        """Return the object attached to atom, or None if nothing is."""
        key = atom.get_void_ptr()
        if not key or key == self.UNSET:
            return None
        return self._store.get(key)

    def release(self, atom) -> Optional[Any]:
        """Detach whatever is attached to atom and forget it.

        Returns the object that was attached, or None if there was
        nothing attached. Leaves the atom's void_ptr cleared either way.
        """
        key = atom.get_void_ptr()
        if not key or key == self.UNSET:
            return None
        obj = self._store.pop(key, None)
        atom.set_void_ptr(self.UNSET)
        return obj

    def clear(self) -> None:
        """Forget every entry in this registry.

        This does not touch any atoms - any atom still holding one of
        these keys will simply find get() returns None from now on.
        Use this when you are done processing a batch of molecules and
        want to release the Python-side memory in bulk, rather than
        atom by atom.
        """
        self._store.clear()

    def __len__(self) -> int:
        return len(self._store)


# A shared instance for simple scripts that don't need multiple
# independent registries. Reach for a dedicated AtomRegistry() instance
# instead if you want two unrelated batches of work to keep separate
# dicts - e.g. so calling clear() on one cannot affect the other.
default_registry = AtomRegistry()
