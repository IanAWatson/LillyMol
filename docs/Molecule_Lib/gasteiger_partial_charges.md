# Gasteiger partial charges

LillyMol offers two Gasteiger models. Both return an independently owned array
and leave the input molecule's structure and formal charges unchanged.

```python
from lillymol import MolFromSmiles, PartialChargeMethod

m = MolFromSmiles("C[NH3+] methylammonium")
historical = m.partial_charges(PartialChargeMethod.GASTEIGER)
rdkit_style = m.partial_charges(PartialChargeMethod.GASTEIGER_RDKIT)
```

C++ uses `m.PartialCharges(lillymol::PartialChargeMethod::kGasteiger)` or
`kGasteigerRdkit`. Failure returns `nullptr`; Python raises `ValueError`.
Unsupported element/hybridization combinations fail rather than returning NaN.
`fileconv -Q gast` and `fileconv -Q rdkit` select these models when writing
charge-capable formats. `labute` accepts `-Q Gasteiger` or `-Q GasteigerRdkit`.

## Model choices

The historical mode retains the SYBYL parameters used by LillyMol since the
1990s. Planar/amide nitrogen, four-connected nitrogen, and oxidized sulfur have
parameters distinct from the hybridization-based choices used by RDKit.
These are retained as a historical model, not an assertion that they are more
accurate. The RDKit-style mode is preferable when seeking agreement with RDKit
charge-based descriptors.

Both modes use 12 iterations, with charge transfers damped by 1/2, 1/4, and so
on. Each iteration computes electronegativities from the preceding charges
before applying any transfers. Implicit hydrogens participate numerically
without adding atoms to the molecule. Their aggregate charges are not included
in the returned array. Consequently the returned array's sum need not equal the
formal charge unless all hydrogens are explicit.

The updated implementation fixes invalid parameter-table indexing, the swapped
F/Br ionization denominators, and the incorrect -1.5 initialization of a -1
sulfonate. It also supports isolated atoms and disconnected structures, and
accounts for hydrogens and additional iterations. Existing Gasteiger and
Gasteiger-Huckel values change as a result. Abraham and Huckel calculations are
unchanged.

## RDKit-style compatibility

The implementation uses RDKit's hybridization-based coefficient choices and
shares initial formal charge between same-element atoms across conjugated
two-bond paths, as in carboxylate and guanidinium. Neutral LillyMol nitro groups and N-oxides
are initialized as the equivalent charge-separated representation used by RDKit,
without changing the molecule.

LillyMol and RDKit have different aromaticity, hybridization, and conjugation
perception. This mode targets numerical compatibility for supported common
chemistry, rather than guaranteeing identical charges for every possible
structure. It does not call RDKit and has no RDKit dependency. Independent
regression values were generated with RDKit 2026.09.3 using 12 iterations and
strict parameter checking, including acids, amides, ammonium, guanidinium,
sulfones, nitro groups, aromatic atoms, boron, silicon and explicit hydrogens.

The parameter and iteration reference is RDKit's
[GasteigerCharges.cpp](https://github.com/rdkit/rdkit/blob/master/Code/GraphMol/PartialCharges/GasteigerCharges.cpp)
and [GasteigerParams.cpp](https://github.com/rdkit/rdkit/blob/master/Code/GraphMol/PartialCharges/GasteigerParams.cpp).
The underlying method is J. Gasteiger and M. Marsili, Tetrahedron 36 (1980),
3219–3228.

## Comparison checks

On the first 1,000 molecules in a local random ChEMBL sample, the RDKit-style
mode agreed with RDKit within 1e-6 on every atom for 998 molecules. The other
two contained `N=N#N` azide representations that RDKit rewrites during
sanitization. This compatibility mode does not reproduce every RDKit graph
normalization; equivalent chemical input graphs remain important. These counts
are a sample check, not a chemical accuracy assessment.

Both modes also passed 1,280 randomized SMILES/atom-ordering checks with a 1e-6
tolerance. Focused regressions verify explicit/implicit hydrogen equivalence,
charge conservation with explicit hydrogens, caller ownership, invalid cached
SYBYL types, and command-line selection of the models.
