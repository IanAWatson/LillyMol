# Takeda retrosynthesis templates

Radius-specific reaction templates for single-step retrosynthesis with LillyMol,
built from the Takeda reaction collection. The set name is `takeda`.

## Running

With LillyMol activated (`source ${LILLYMOL_HOME}/activate_lillymol`):

```bash
$LILLYMOL_HOME/contrib/bin/retrosynthesis_driver.py \
  -t /shared/scratch/stb6199/Reactions/Takeda -s takeda -S 2 -r 1,2,3 \
  -U unmatched.smi targets.smi > decompositions.txt
```

- `-t` is this directory, `-s takeda` is the set name, `-S 2` the minimum support.
- `-r` selects radii from 1 to 10 (the driver's default is 2,3,4).
- `targets.smi` holds named molecules, one `smiles name` per line.

The driver reads `selected_takeda_s2_r<R>.rsmi` for each radius. See
`data/retrosynthesis/README.md` in the LillyMol repository for the pipeline.

## Contents

- `selected_takeda_s<S>_r<R>.rsmi`: templates with support at least S (S = 2 here),
  one per line: reversed reaction SMILES, then the representative reaction ID. These
  are the files the driver uses.
- `templates_takeda_r<R>.tsv`: every template class at radius R, with columns support,
  representative ID and reversed record, sorted by support.

## Provenance

- Built from the Takeda reaction collection: 226,561 forward reactions, after
  ingestion 71,429 representatives.
- Ingestion used the stereo-only rule (no stereo-only reactions kept).
- Signatures were computed for radii 1 to 10; templates and selection were written
  with `make_templates.sh` (LillyMol `contrib/admin/retrosynthesis`). The signatures
  were recomputed with LillyMol commit f62e99c5, which does not compare single and
  double bond orders for bonds aromatic on both sides, so Kekule forms of aromatic
  rings no longer count as changes.
- Reversed records with an empty reactant component after standardisation (for
  example a [H][H] reagent) were written with a doubled `.` separator, for example
  `[CH3:28]..`. Fixed in `ingest_reactions.py` (LillyMol commit b5d5f3af) by dropping
  such components. Two records were affected; the templates were regenerated from the
  corrected records. Signatures are unchanged, and no `..` remains in the files.

## Confidentiality

The reaction identifiers (`ord_...`) and the reversed records come from a
confidential corporate source. Do not copy them outside the organisation.
