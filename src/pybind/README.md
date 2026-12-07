# Obsolete

This directory (`src/pybind/`) is **obsolete**. LillyMol's Python bindings
are now built with nanobind, in `src/nanobind/`. Nanobind is the
production binding; this pybind tree is no longer maintained.

Do not add new functionality, fixes, or tests here. Port any such work to
the equivalent module/test file under `src/nanobind/` instead - e.g.
`lillymol_reaction_test.py` in this directory has an up-to-date,
maintained counterpart at `src/nanobind/lillymol_nb_test.py`.
