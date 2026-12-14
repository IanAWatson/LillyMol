# QED

QED is often used for prioritising molecules.

While I generally don't use it, many people do use QED.

I would prefer a more comprehensive alert system, Lilly Medchem
Rules for example, and some of the weights applied are probably
not what I would choose.

The reason for using the LillyMol QED implementation is speed. A December 2026
comparison on 99,999 ChEMBL molecules measured 129.48 seconds for
RDKit Python, 23.54 seconds for LillyMol Python, and
19.90 seconds for `QED.sh`. See the timing methodology below;
relative timings depend on molecule size, toolkit version and hardware.

## HowTo
```
./contrib/bin/QED.sh file.smi > file.qed
```
will generate a two column output with the ID and QED score for
each molecule. Add the -a option to also include the individual
components of the QED computation.

## Details
As other implementations of QED have observed, there will be
variability among implementations, often due to differening
discernment of aromaticity. The same is the case here, complicated
by the chemical standardisation process used by LillyMol applications.

The overall agreement between the RDKit implementation and the
LillyMol implementation is reasonable. The R2 is 0.994206. The
average absolute difference is 0.00258164 and RMS 0.0164326. 99%
of values are within 0.103. Graphically this looks like
![QED](Images/qed_all.png). Remember, 99% of differences are within
0.01, but the plot emphasises the relatively small number of molecules
with differences.

Remember too that QED is not a precise estimate of a physical
quantity, it is a model for measures of drug-likeness.

Some of these differences are due to differences in aromaticity
perception. For example, the ring system in
![CHEMBL4458726](Images/CHEMBL4458726.png)
is considered aromatic by LillyMol, but not by RDKit, so this
molecule is assigned an extra alert by LillyMol. Hard to know
which is more correct.

A potentially more serious discrepancy comes from the query 
```
[OR0,NR0][OR0,NR0]
```
which is an Oxygen or Nitrogen, neither in a ring, singly bonded to
another Oxygen or Nitrogen. But if Nitro groups are represented
in their charge separated forms, this alert will also match
all Nitro groups. My guess is that this is not what was
intended, but I don't know.

There are also differences in alogp and PSA estimates, due
to ambiguities in the original publications, and differing
aromaticity definitions (and presumably bugs). The alogp
values look like
![alogp](Images/qed_alogp.png)
and PSA
![psa](Images/qed_psa.png)
Most of the banded differences shown can be attributed to
differences associated with a particular functional group, or
aromatic form. These could be investigated, but the usual
outcome from that is neither implementation is obviously
right or wrong.

## RDKit, Python bindings and command-line timings

The current comparison uses the reordered alerts described below. On the same
99,999 molecules, median wall-clock times over three trials were:

| Interface | Molecule parsing/loading (s) | QED scoring (s) | Total (s) |
| --- | ---: | ---: | ---: |
| RDKit Python `QED.qed(mol)` | 10.26 | 118.58 | 129.48 |
| LillyMol Python `calculator.qed(mol)` | 1.23 | 22.20 | 23.54 |
| `contrib/bin/QED.sh` | included | included | 19.90 |

LillyMol Python parsing plus scoring was 5.5x faster than
RDKit; the shell wrapper was 6.5x faster. With molecules already loaded,
LillyMol Python scoring was 5.3x faster. The total column is the median
of each trial's total, so it need not equal the sum of the other medians.

Measurements used Python 3.15.2, RDKit 2026.09.2, an Intel Core i7-8700K,
and GCC 15.2.0. The CLI used `-c opt --config=native`; LillyMol Python used an
optimised hardware-popcount baseline build. Trials ran sequentially, rotating
which interface ran first. Imports and reading/tokenising the Python input text
were outside the timed intervals. RDKit loading includes default sanitisation;
LillyMol loading uses `slurp()` and initialises one reusable QED object. Every
trial loads fresh molecules. Python scoring collects one result per molecule;
there is one Python/C++ call per molecule. The binding currently copies each
molecule before calculating QED, and that cost is included.

The shell wrapper ran unchanged, with a temporary installation tree pointing to
the optimised executable and repository query files. Its time includes process
startup, file reading, scoring and the usual two-column output, redirected to
`/dev/null`. It uses the default score-only output; the alert optimisation
comparison below uses `-a` to validate all components.

No chemical standardisation was applied. Both implementations used their default
mean-weight QED, but their component calculations and scores are not identical,
as discussed above. RDKit rejected one of the original 100,000 molecules,
CHEMBL3924478, because of a nitrogen valence check. That molecule was excluded
from **all three** runs; all remaining molecules parsed and scored successfully.
This replaces the earlier 78 s versus 23 s timing comparison, whose environment
and Python-binding availability were not recorded.

The [complete timing record](../benchmarks/qed_toolkit_comparison_2026-12-14.json)
contains all samples, versions, input hashes and the exclusion. To repeat with
both toolkits installed in a compatible Python environment, from `src`:

```shell
awk '$2 != "CHEMBL3924478"' ~/rand100k.smi > /tmp/qed_common.smi
python benchmarks/qed_toolkit_comparison.py \
  --smiles /tmp/qed_common.smi --home "$LILLYMOL_HOME" \
  --qed bazel-bin/Molecule_Tools/qed \
  --output /tmp/qed_toolkit_comparison.json
```

For application code, initialise the calculator once:

```python
import lillymol

calculator = lillymol.QED()  # Query data from LILLYMOL_HOME.
molecules = lillymol.slurp("molecules.smi")
scores = [calculator.qed(mol) for mol in molecules]
```

## Alert query optimisation

In December 2026, 59 of the 114 alerts in
`data/queries/QED/unwanted-groups.smt` were reordered to reduce search time.
The atom predicates, bond predicates, query names and query order were retained;
only the starting atom and graph traversal changed. For example:

| Alert | Original | Reordered |
| --- | --- | --- |
| q1 | `*1[O,S,N]*1` | `[O,S,N]1**1` |
| q3 | `[CX4][Cl,Br,I]` | `[Cl,Br,I][CX4]` |
| q19 | `[C,c]=S` | `S=[C,c]` |
| q97 | `[*]=[N+]=[*]` | `[N+](=[*])=[*]` |

A rarer starting atom often helps, but timings determined which changes were
retained. Some improvements also come from changing traversal through a ring.
No new ring-size, degree or other chemical constraints were introduced.

On 100,000 molecules from `rand100k.smi`, median elapsed times were:

| Calculation | Original alerts (s) | Reordered alerts (s) | Time reduction |
| --- | ---: | ---: | ---: |
| Complete QED, no standardisation | 31.29 | 19.16 | 38.8% |
| Complete QED, `-g all` | 31.73 | 19.90 | 37.3% |
| Bulk alert matching, no standardisation | 28.59 | 13.79 | 51.8% |
| Bulk alert matching, standardised molecules | 27.55 | 13.27 | 51.8% |

These are five alternating before/after trials on an Intel Core i7-8700K,
using GCC 15.2.0 and `-c opt --config=native` for the CLI. Complete QED runs
used `-a` and include input, descriptor calculation and output formatting.
Bulk alert timings use LillyMol Python batch searches with molecules already
in memory and aromaticity computed, capped at one match per alert. They include
conversion of the result matrix to Python and are a separate measurement from
the CLI. The Python bindings used an optimised hardware-popcount baseline build.
These measurements are separate from the three-interface comparison above.

All 11.4 million per-query hit/no-hit decisions were identical on the raw set,
and again on the standardised set. Complete QED descriptor output was byte
identical in both cases. QED counts each alert once per molecule; changes to
embedding order are irrelevant to that calculation.

The [timing record](../benchmarks/qed_query_order_2026-12-14.json) contains every
sample, per-query timings and hit counts, input hashes and output hashes.
The original alerts are retained as a
[regression fixture](../../src/test/qed/query_order/in/original_alerts.smt).
The [benchmark script](../../src/benchmarks/qed_query_order.py) can repeat the
comparison with a compatible LillyMol Python installation:

```shell
# From src; first prepare a standardised copy using the same build.
bazel-bin/Molecule_Tools/fileconv -g all -o smi -S /tmp/qed_standardised rand100k.smi
python benchmarks/qed_query_order.py \
  --before test/qed/query_order/in/original_alerts.smt \
  --after ../data/queries/QED/unwanted-groups.smt \
  --smiles rand100k.smi --standardised-smiles /tmp/qed_standardised.smi \
  --qed bazel-bin/Molecule_Tools/qed --data-dir ../data/queries/QED \
  --output /tmp/qed_query_order.json
```

The [root-order exploration helper](../../src/benchmarks/qed_query_root_experiment.py)
checks that generated candidates preserve the labelled query graph. It is a
research helper for these alerts, not a general SMARTS rewriting utility.
A focused executable regression test compares all alert results and QED output
with and without standardisation.

## Future

There are queries that do not match when run across 100k Chembl
molecules. Perhaps the queries are wrong in some way, or perhaps
there are incompatibilities with the LillyMol standardisation.

If we run the queries against 100k Chembl molecules, RDKit
substructure matching matches 53908. Using LillyMol matching
without standardisation sees 53920 matched. Differences are
largely due to aromaticity differences. If LillyMol
standardisation is turned on that becomes 53915, but
even though the overall numbers are close, there are
53 differences. This seems close enough, especially since
QED is a model.

Currently the only weighting scheme implemented is the 
Mean weight scheme. It would be easy to enable the other
forms.
