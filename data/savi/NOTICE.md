# Attribution, source and licence

Native reactions are adaptations of **SAVI-Space**, created by Malte Korn and
Matthias Rarey, Center for Bioinformatics, University of Hamburg, with support
from Marc Nicklaus (NIH/NCI), Phil Judson, Raphael Klein (BioSolveIT GmbH), and
Christian Lemmen (BioSolveIT GmbH). Philip Judson and Marc Nicklaus provided the
LHASA transform rules and their knowledge of SAVI-2020.

Source repository: https://github.com/rareylab/SAVI-Space

Snapshot: `233fd65e37e344fdf57ef8494c5b249f58e31685`.

The material is licensed under **Creative Commons Attribution 4.0 International**:
https://creativecommons.org/licenses/by/4.0/. The unchanged upstream licence and
citation instructions are included in [LICENSE](LICENSE). Files in `source/`
are unchanged copies from this snapshot. The native textprotos, examples,
inventory and tests are LillyMol adaptations; changes and scope are described in
[README.md](README.md). No claim of reproducing the complete original
CHMTRN/PATRAN expert-system execution is made.

Please cite the upstream work:

- Korn, M., Judson, P., Klein, R. et al. *SAVI Space—combinatorial encoding of the
  billion-size synthetically accessible virtual inventory*. Scientific Data 12,
  1064 (2025). https://doi.org/10.1038/s41597-025-05384-z
- Korn, Malte. (2025). *SAVI-Space*, Version 1.0.0 [Data set].
  https://doi.org/10.25592/uhhfdm.15990

Background on SAVI-2020: https://doi.org/10.1038/s41597-020-00727-4.

The reference implementation of substrate filtering is
[`kill_statements.py`](https://github.com/rareylab/SAVI-Space/blob/233fd65e37e344fdf57ef8494c5b249f58e31685/src/space_builder/kill_statements.py).
It is linked for interpretation; no dependency on the upstream Python package
is introduced.
