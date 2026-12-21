# ring_closure_local.py

Finds ring closures in a set of molecules where only the atoms that form the new
ring change. Given a molecule and a second molecule that is the first with one
extra ring bond, it reports the pair if the closure is the only difference
between them. Use it to find candidate ring-forming changes that are minimal and
local, and to group them by the type of ring they form.

## Usage

```shell
${LILLYMOL_HOME}/run_python.sh ${LILLYMOL_HOME}/contrib/bin/ring_closure_local.py [--all] input.smi > ring_closures.tsv
```

The input is a smiles file. A name may be given in the second column.

- `--all` writes every pair with a common skeleton, not only pure closures.

## Example

With input `propylbenzene` and `cyclopropylbenzene`:

```
CCCc1ccccc1 propylbenzene
C1CC1c1ccccc1 cyclopropylbenzene
```

the output is:

```
# pairs written=1
dist	ringsize	ring	open_name	open_smiles	closed_name	closed_smiles	bond	far	near
0.437	3	C|C|C	propylbenzene	CCCc1ccccc1	cyclopropylbenzene	C1CC1c1ccccc1	1-2	0	2
```

## Output columns

| Column | Meaning |
| ------ | ------- |
| `dist` | GFP (LillyMol standard fingerprint) distance between the open and closed molecules. Values near 0 are close analogues. |
| `ringsize` | Size of the ring formed by the closure. |
| `ring` | Atoms of the new ring in order, as element symbols. Use it to group pairs by ring type. |
| `open_name`, `open_smiles` | The molecule without the ring bond. |
| `closed_name`, `closed_smiles` | The molecule with the ring bond. |
| `bond` | The two atoms joined by the closure, as atom indices in the closed molecule (the one with the ring bond). |
| `far` | Changed atoms more than 2 bonds from both closure atoms. |
| `near` | Changed atoms within 2 bonds of a closure atom. |

## How a pair is judged

Each atom has a feature: element, hydrogen count, formal charge, aromaticity and
number of bonds. The two molecules are compared atom by atom in their
original form. A pair is a **pure closure** when `far=0` and `near=2`: the only
atoms whose feature changes are the two that the new bond joins.

Pairs that change other atoms are usually coincidental skeleton matches between
unrelated molecules, so they are left out by default. Use `--all` to see them.

## Notes

- The script pairs molecules by skeleton. Only molecules present in the same
  input can be paired, so the input must contain both the open and closed forms.
- Pure-closure criteria are strict. A valid ring-forming change that also alters
  a neighbouring atom's hydrogen count will not be reported as pure.
- Ring types are reported as element symbols, not as ring-system shapes.
