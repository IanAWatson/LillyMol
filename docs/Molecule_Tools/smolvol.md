# Molecular volume and surface area

`jwsadb` and `jwdip` use a native C++ implementation of the Dodd–Theodorou
analytical union-of-spheres algorithm. No Fortran compiler or f2c runtime is
needed for these tools. Each atom is represented by a sphere; the wrapper adds
the configured probe radius (default 1.4 angstroms) to its van der Waals radius.
The result is exposed sphere area and union volume, rather than a solvent
excluded (rolling-probe) surface.

## C++ interface

`src/Molecule_Tools/smolvol.h` declares `smolvol::Calculate`. Supply spheres
containing coordinates and radii, and equally sized output spans for per-sphere
volume and area. Any probe radius must already be included in these radii.
The routine normalizes coordinates and radii internally without changing input.
Volumes and areas are in the corresponding cubic and square coordinate units.

Empty input, more than 901 spheres, non-finite coordinates, non-positive or
non-finite radii, incompatible output sizes, workspace exhaustion and detected
numerical failures return false. Output arrays are unchanged on failure.
The molecule wrapper retains its coordinate-perturbation retries and restores
original coordinates after processing, including failed calculations.

The implementation still uses the original fixed workspaces. A mutex serializes
calls to the geometry routine; this prevents races but does not provide parallel
geometry calculations. Separate `Surface_Area_Molvol` objects are needed for
concurrent callers because each wrapper retains its own counters and perturbation
sequence. Changing workspace storage and geometric tolerances is deferred.

## Validation and provenance

The initial C++ conversion matched the original f2c implementation exactly at
17 printed digits on 120 randomized inputs containing 1–70 spheres. GCC and
Clang builds were compared, and 1,000 additional randomized inputs containing
up to 120 spheres were exercised with AddressSanitizer and UBSan. Regression
tests cover analytical one/two-sphere results, containment, coincident and
tangent spheres, geometric invariance, per-sphere reference values, invalid
inputs, workspace limits, concurrent calls and coordinate restoration.
The existing `jwsadb` regression output was unchanged.

The original Fortran and generated C are retained without build targets in
`src/Obsolete/smolvol`. The C++ adaptation retains their copyright and GPL
notice. It removes the cross-language COMMON-block layout assumptions, Fortran
I/O/STOP calls and pointer-before-array index adjustments. Native arithmetic
preserves the original rounding and SIGN behaviour, including negative zero.

Reference: L. R. Dodd and D. N. Theodorou, “Analytical treatment of the volume
and surface area of molecules formed by an arbitrary collection of unequal
spheres intersected by planes”, Molecular Physics 72 (1991), 1313–1345.
