# Retrosynthesis data

This directory holds reaction collections for building retrosynthesis templates.
These templates are used by [retrosynthesis](../../docs/Workflows/reaction_retrosynthesis.md).

Reaction templates from different sources should be stored in separate directories:

```
data/retrosynthesis/
  README.md          this file
  demo/              100 public Open Reaction Database reactions (demo.smi)
  <collection>/      other collections, such as ord, uspto or corporate
```

The scripts are in two places:

| Script | Purpose |
|--------|---------|
| `contrib/bin/ingest_reactions.py` | Step 1: clean forward reactions and write reversed reactions |
| `contrib/admin/retrosynthesis/run_rxn_signature.sh` | Step 2: radius-specific signatures |
| `contrib/admin/retrosynthesis/make_templates.sh` | Step 3: template classes and selection |
| `contrib/bin/retrosynthesis_driver.py` | Step 4: run retrosynthesis over a set of targets |

Only the reaction input (`<collection>/<collection>.smi`) is versioned. The files
the pipeline produces are written to the directory you run it from, so keep
each collection's output out of this tree.

## From reaction SMILES to retrosynthesis input

Set `LILLYMOL_HOME` first. Each command below is run from a working directory
for the collection, for example `~/retro/demo`, which is not in the repository.

### 0. Prepare the input

The input is one forward reaction per line:

```
reactants>>products id
reactants>agents>products id
```

- `id` is the reaction identifier and is used in the output names. If it is
  missing, the id is `line<N>`.
- Agents are treated as reactants. They are joined to the reactant side, and
  nothing else is done with them, so either form works.
- Any further tokens after the id are ignored. The demo file has a third column
  with the mapping confidence.
- The reactants must carry atom map numbers, and every product map must appear
  on the reactant side. Unmapped reagents are allowed.

Name the file `<collection>.smi`. The default outputs take their names from it.

### 1. Ingest

```
$LILLYMOL_HOME/run_python.sh $LILLYMOL_HOME/contrib/bin/ingest_reactions.py <collection>.smi
```

This writes `<collection>.reversed.smi`, `<collection>.rejects.tsv`,
`<collection>.unanchored.tsv` and `<collection>.duplicates.tsv`. The reversed
file has a `#` header line that retrosynthesis skips. Each record is
`products>>reactants name`, where `name` is the representative's id, or
`id1:id2:...` when duplicates were found.

The steps, applied to each reaction:

1. Reject isotope labels on either side. These are checked on the text, so `[2H]`
   and `[13C]` are caught.
2. Reject dative bonds (`->`), which LillyMol does not support.
3. Parse each side, component by component.
4. Check atom maps on the forward reaction. The reactants need at least one map
   number. No map number may appear twice on one side. Every product map must also
   be on the reactant side.
5. Deprotect the product side in one batch with `contrib/bin/deprotect.sh`. One
   input can give several products, named `id`, `id.2`, `id.3`, and so on.
6. Apply the map rules to each deprotected product. A product with no mapped atoms
   goes to the unanchored file.
7. Keep the one product component that carries atom maps. Two or more such components
   is a rejection, because keeping one would silently drop the other.
8. Standardise the product and reactant components. The map numbers must not change.
9. Check the product for valence, organic elements and the atom count limits.
   Reactant components are not checked for organic elements, since reagents may be salts.
10. Stereo: tetrahedral stereo is removed only with `--remove-chirality`, and E/Z
    stereo is removed unless `--keep-cis-trans` is given.
11. Reject reactions where only stereo differs, judged on connectivity.
12. Find duplicates. Two reactions are duplicates when the largest mapped reactant
    component and the product have the same unique SMILES. The first reaction in input
    order is the representative.

Options (short and long forms are equivalent): `-o`/`--output`, `-r`/`--rejects`,
`-u`/`--unanchored`, `-d`/`--duplicates` (file names), `-n`/`--min-atoms N` (default 1),
`-x`/`--max-atoms N` (default none), `--remove-chirality`, `--keep-cis-trans`,
`-v`/`--verbose`. Run with `--help` for the full list.

Rejects are written as `reason<TAB>original input line`. The reasons are:

| Reason | Meaning |
|--------|---------|
| no '>>' or empty product | the line has no arrow or no product |
| dative bond (->) not supported by LillyMol | the reaction has a `->` bond |
| isotope label | the reaction has an isotope label |
| reactants do not parse | a reactant component is not valid SMILES |
| product does not parse | the product is not valid SMILES |
| no atom maps on reactant side | the reactants carry no map numbers |
| duplicate atom map number on one side | a map number appears twice on one side |
| product atom map absent from reactants | a product map is not on the reactant side |
| deprotect.sh returned no product | deprotection gave nothing |
| deprotected product does not parse | a deprotected product is not valid SMILES |
| more than one mapped product fragment | two mapped product components |
| standardisation changed atom maps | Standardise altered the map numbers |
| invalid valence | the product fails the valence check |
| non-organic atom in product | the product has a non-organic element |
| product below --min-atoms | the product is too small |
| product above --max-atoms | the product is too large |
| no mapped atoms on product side | the product has no mapped atoms |
| product identical to a reactant after deprotection | the reaction is trivial |
| no connectivity change; stereo only | only stereo differs (step 11) |

### 2. Signatures

`rxn_signature` does not accept the `#` header, so remove it first, then run one
pass over radii 1 to 10:

```
grep -v '^#' <collection>.reversed.smi > <collection>.reversed.body.smi
$LILLYMOL_HOME/contrib/admin/retrosynthesis/run_rxn_signature.sh \
  <collection>.reversed.body.smi <collection>.signatures.txt <collection>.signature_skipped.smi 1 10
```

Each output row has the changed-atom count, the id, and one signature column per
radius (radius R is column R+3). Reactions that fail to parse go to the skipped file.

### 3. Templates and selection

```
$LILLYMOL_HOME/contrib/admin/retrosynthesis/make_templates.sh \
  <collection> <collection>.reversed.smi <collection>.signatures.txt [min_support]
```

For each radius 1 to 10, reactions are grouped by signature (reactions with zero
changed atoms are excluded). The representative of a class is its first reaction in
input order. Support counts input reactions, so a name `id1:id2:...` counts each
member. `min_support` defaults to 2.

The script writes:

- `templates_<collection>_r<R>.tsv`: all classes, columns support, representative
  id, reversed record; sorted by support, then id.
- `selected_<collection>_s<S>_r<R>.rsmi`: classes with support at least S, one line
  per template, reversed record then representative id.

### Naming

| File | Pattern |
|------|---------|
| Forward input | `<collection>.smi` |
| Reversed reactions | `<collection>.reversed.smi` |
| Rejects, unanchored, duplicates | `<collection>.rejects.tsv`, `<collection>.unanchored.tsv`, `<collection>.duplicates.tsv` |
| Signatures | `<collection>.signatures.txt`, `<collection>.signature_skipped.smi` |
| All classes | `templates_<collection>_r<R>.tsv` |
| Selected templates | `selected_<collection>_s<S>_r<R>.rsmi` |

`R` is the radius (1 to 10, no leading zeros). `S` is the minimum support and is part
of the name so the threshold is recorded in the file name.

### 4. Run retrosynthesis

Use the same radius for template selection and retrosynthesis (`-R`). Radii
must agree, or the classes do not match the contexts they were built from. For one
radius:

```
$LILLYMOL_HOME/bin/Linux/retrosynthesis -R 1 -P UST:AZUCORS \
  -I selected_<collection>_s2_r1.rsmi -X proto -U unmatched_r1.smi targets.smi \
  > decompositions_r1.textproto 2> retrosynthesis.log
```

`contrib/bin/retrosynthesis_driver.py` runs this over several radii at once. It takes
the collection name and reads `selected_<collection>_s<S>_r<R>.rsmi` from a template
directory:

```
$LILLYMOL_HOME/contrib/bin/retrosynthesis_driver.py -s <collection> [-S 2] \
  -r 1,2,3 -t <template_dir> -U unmatched.smi targets.smi > decompositions.textproto
```

`-s` is required. `-S` is the minimum support, default 2, and must match a set of
selected files built with `make_templates.sh`. If a file is missing, the driver stops
before running anything and names the file. Each radius is run in parallel, and the
output is written in radius order.

## Demo collection

`demo/demo.smi` is 100 reactions from the public Open Reaction Database
(`open-reaction-database/ord-data`, the `ord_dataset-0078ecb24abd66512594995d2e098f5e`
file). Their ids are `ord-...`. The ORD reactions had no atom maps. They were mapped
with rxnmapper 0.5.0 on CPU, and the third column is rxnmapper's confidence. 14 of the
reactions have confidence below 0.5 and are kept. One reaction had nested grouping
parentheses in the ORD export, which were removed before mapping. The mapping script
is not in the repository.

Running the pipeline on it gives:

- 100 reactions read, 0 rejected, 0 unanchored.
- 57 representatives and 43 duplicates.
- Signatures for all 57 representatives, none skipped.
- Templates for radii 1 to 10. At support 2, radius 1 has 13 selected templates and
  radius 10 has 17.

Agents-kept and agents-merged inputs give identical reversed files.
