# Original molecular volume implementation

These are the original Dodd–Theodorou Fortran source and its f2c-generated C
translation, retained for provenance and numerical comparisons. Neither is built.
The active standalone C++ implementation is `../../Molecule_Tools/smolvol.cc`.
It preserves the original algorithm and copyright/license notice while removing
the f2c runtime and the cross-language COMMON-block interface.
