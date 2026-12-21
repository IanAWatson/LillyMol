# Obsolete Code
This directory contains code that is obsolete, deprecated, never worked
properly, failed ideas.

Much of this probably does not build.

Released because if retained inside Lilly it will definitely never be
used for anything, if released maybe.

The `ring_closure*` sources were retired in favour of the Medchem Wizard
tools. They are retained for reference and have no build targets.

`enough_inventory_bdb.cc` and `iwbdb_merge_into_tdt.cc` were retired from
`BerkeleyDB`. They are retained for reference and have no build targets.

The former `Molecule_Lib/molecular_formula` implementation and its tests are
retained here for reference, without build targets. Active formula counting uses
`mformula::MFormula` in `Molecule_Lib/mformula.h`. Its fingerprint layout retains
18 counts, including aromatic, ring and hydrogen-bearing atom counts; elements
without a dedicated slot (including boron) share the Other slot. The text reader
provides element-only counts; molecular builds can provide the richer counts.
