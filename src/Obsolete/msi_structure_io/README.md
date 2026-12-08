# Obsolete MSI molecule structure I/O

`msi.cc` preserves the former Molecule reader and writer for MSI/Cerius2
structure files. MSI molecule I/O is no longer supported. This source is
historical reference only: it has no build target and depends on Molecule
methods removed from the active API.

The generic MSI object parser in `Foundational/iwmisc` remains active because
legacy substructure queries and reaction files still use it. Their support is
independent of this obsolete molecular structure format.
