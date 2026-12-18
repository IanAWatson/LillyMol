# From recorded reactions to single-step retrosynthesis

This workflow starts with atom-mapped forward reaction SMILES, reverses suitable
reactions, fingerprints their local environments, removes duplicate local
reaction signatures, and applies selected representatives to target molecules.
It generates possible precursors; it does not plan multistep routes or establish
that a proposed synthesis will work experimentally.

The commands assume LillyMol executables are on `PATH`. Use the C++
`rxn_reverse`, not the older Go program with the same name. Work in a new directory
and keep the original reaction data unchanged.

## Input and a small example

Use one reaction per line, followed by a **unique, whitespace-free identifier**:

```text
mapped_reactants>agents>mapped_products reaction_id
```

The maps must identify corresponding atoms across the reaction. These commands
do not provide a general atom-mapping service. Unmapped or inconsistent reactions
need separate investigation. Plain reaction SMILES are assumed; normalise any
supplier-specific annotations and retain the original metadata separately.

Here is a small input that exercises duplicate detection. The second record is
the same transformation as the first, with different atom order and map numbers.

```bash
cat > forward.rsmi <<'RXNS'
[CH3:1][CH2:2][OH:3]>>[CH3:1][CH:2]=[O:3] ethanol_oxidation
[OH:13][CH2:12][CH3:11]>>[O:13]=[CH:12][CH3:11] duplicate_ethanol
[CH3:1][CH2:2][CH2:3][OH:4]>>[CH3:1][CH2:2][CH:3]=[O:4] propanol_oxidation
RXNS
```

For a real collection, replace this file with the mapped forward reactions.
Assign unique short IDs first if the source identifiers are missing, repeated or
contain whitespace. Retain a separate ID-to-source-metadata table.

## Optional cleanup of forward reactions

`rxn_standardize` can remove agents, unmapped components and nonparticipating
reactants/fragments before reversal:

```bash
rxn_standardize -v -d p \
  -D rmaa -D rmnmap -D rmrnp -D rmfnp -D rmdup \
  -X rmdmap -X rmncma \
  forward.rsmi > cleaned_forward.rsmi 2> cleanup.log
```

`-d p` writes `+` between components. This distinguishes separate reactants from
`.`-separated fragments belonging to one component. Charges inside brackets,
such as `[K+]`, are not component separators.

The removal policy matters. `rmnmap` removes whole components with no mapping;
`rmdup` removes unchanged whole components present on both sides. These are not
a blanket instruction to delete every metal atom. For example, unmapped K+ or
Ca2+ spectators can be removed, while a mapped unchanged ion inside a larger
component may survive this step. The reverse tool additionally removes unchanged
fragments. Preserve participating organometallic material when needed.

The main example below uses `forward.rsmi` directly. If using the cleaned output,
substitute `cleaned_forward.rsmi` and add `-p` to `rxn_reverse` because its
components are now `+` separated. Avoid independently standardising each side
without checking the effect on atom correspondence and the inferred changes.

## Reverse the reactions

```bash
rxn_reverse -i rsmi -v -S reverse.rsmi forward.rsmi 2> reverse.log
```

For forward input that already uses `+` component grouping:

```bash
rxn_reverse -i rsmi -p -v -S reverse.rsmi cleaned_forward.rsmi \
  2> reverse.log
```

Run **one** of these commands. The first produces three reversed records for the
small example. Their left side is now the molecule to deconstruct; their right
side contains the prospective precursors.

Reversal also removes nonparticipating material and cis/trans bond information.
It currently discards reactions with multiple remaining product components or a
disconnected remaining product. Such records cannot supply its single connected
retrosynthetic starting structure. Review the discard counts in `reverse.log`;
parse errors are fatal rather than silently skipped.

## Shared context completion

Fingerprinting, signatures and retrosynthesis use the same unconditional rule
when completing a radius-selected atom set: include any otherwise excluded atom
connected to an included atom by a nonaromatic double or triple bond. This adds
carbonyl oxygens, nitrile nitrogens, both oxygens of LillyMol's neutral `O=N=O`
nitro group, and the other end of alkene, alkyne or imine linkages. The added atom
does not need to be terminal. Input is assumed to have been standardised; this
rule does not accommodate alternative charge-separated nitro representations.

Completion is one step, independent of atom order. All additions are collected
before updating the atom set. Added atoms are context, not new radius origins,
and do not trigger recursive expansion through conjugated systems or cumulenes.
The radius is still measured from the original reacting core. Multiple-bonded
neighbours can therefore be included beyond the nominal radius boundary,
including at radius zero. Singly bonded amide/ester neighbours are not
automatically included.

This consolidates the nonaromatic multiple-bond expansion previously used by
`rxn_signature` and `retrosynthesis`. In `rxn_fingerprint`, completion previously
required `-d`; it now happens without that option. `-d` remains accepted for
compatibility and has no additional effect. Regenerate saved fingerprints,
signatures and extracted templates when changing completion policies, and use a
consistent LillyMol version throughout the workflow.

The shared C++ `reaction_context::CompleteContext` helper also supports an
optional second step (`complete_functional_groups=true`), disabled by default.
After multiple-bond completion, it adds excluded N/O atoms singly bonded to an
included centre that has an included terminal `=O`, `=N` or `=S`. Ring bonds
qualify, so this covers lactams/lactones as well as acyclic amides/esters and
related amidine/thioamide groups. It does not add singly bonded sulfur or extend
into substituents beyond the added N/O atoms. Additions are simultaneous, and
multiple-bond completion is not rerun afterward. The command-line tools currently
use the default (disabled); command-line controls for this second step have not
yet been introduced.

## Fingerprint the reversed reaction environments

Start with radius 1 and a fixed atom-typing specification:

```bash
rxn_fingerprint -i -r 1 -K NC -K MD5 -K sep=tab \
  -P UST:AZUCORS -h -M cbc -M ebch -M aromb \
  reverse.rsmi > fingerprints_r1.tsv 2> fingerprint.log
```

There is no header. The three tab-separated fields are reaction SMILES,
identifier and fingerprint MD5. Here `-i` is a switch selecting reaction-SMILES
input; it does not take the `rsmi` argument used by `rxn_reverse`.

- `-r 1` selects the changing atoms and nearby context.
- `-K NC` selects sparse circular fingerprint output; `-K MD5` writes a compact
  digest of its feature counts.
- `-h -M cbc` enables neighbour/bond-change considerations when identifying the
  reacting core.
- `-M ebch` adds features distinguishing changing atoms.
- `-M aromb` avoids treating aromatic Kekule bond assignments as reaction changes.

The two ethanol records have the same fingerprint; propanol differs at this
radius. To inspect fingerprint-group populations:

```bash
cut -f3 fingerprints_r1.tsv | sort | uniq -c | sort -nr
```

This is useful for comparing or clustering environments, but **fingerprint
identity is not proof of reaction identity**. Different transformations can share
features, even without an MD5 collision. The principal fingerprint describes the
reversed left-side environment, not a complete encoding of both sides. Do not
silently use `-m first` to handle unexpected multireactant input: that deliberately
ignores other reactants. Properly reversed records should have one left-side
component.

## Deduplicate using both-sided local signatures

Compute a structural signature with all components on both sides:

```bash
rxn_signature -a -O b -r 1 -P UST:AZUCORS \
  -F signature_rejected.rsmi reverse.rsmi \
  > signatures_r1.txt 2> signature.log
```

`-a` includes all components; `-O b` includes both sides. Without these options,
the default only describes the first reactant. `-F` records failed reactions and
continues; inspect that file rather than assuming every reversed record acquired
a signature.

Each output line contains reaction SMILES, changing-atom count, reaction ID and
one signature. Signature generation uses internal isotope annotations: **retain
the original mapped record from `reverse.rsmi`**, rather than using the reaction
SMILES printed in this diagnostic output as the representative.

The following script groups by signature, retains the first input representative,
and writes support counts and group membership. Fingerprints remain available
as a separate diagnostic; they are not required to make the grouping decision.

```bash
cat > group_reactions.py <<'PY'
import csv

classes = {}
representatives = set()
with open('signatures_r1.txt') as source, open('members_r1.tsv', 'w', newline='') as output:
    members = csv.writer(output, delimiter='\t', lineterminator='\n')
    members.writerow(['reaction_id', 'representative_id'])
    for line in source:
        fields = line.split()
        reaction, changed, identifier = fields[:3]
        if int(changed) == 0:
            continue
        if len(fields) != 4:
            raise ValueError(f'Expected one signature for {identifier}')
        signature = fields[3]
        if signature not in classes:
            classes[signature] = [identifier, 0]
            representatives.add(identifier)
        group = classes[signature]
        group[1] += 1
        members.writerow([identifier, group[0]])

with open('templates_r1.tsv', 'w', newline='') as output:
    table = csv.writer(output, delimiter='\t', lineterminator='\n')
    table.writerow(['representative_id', 'support', 'signature'])
    for signature, (identifier, count) in sorted(
            classes.items(), key=lambda item: (-item[1][1], item[1][0])):
        table.writerow([identifier, count, signature])

with open('reverse.rsmi') as source, open('unique_r1.rsmi', 'w') as output:
    for line in source:
        reaction, identifier = line.split()
        if identifier in representatives:
            output.write(line)
PY
python3 group_reactions.py
```

The example produces two representatives, with support counts 2 and 1.
Zero-changing-atom records are excluded from grouping.
Support counts are counts of input records, not independent experiments: repeated
publications, database duplicates or replicated measurements can inflate them.
The grouping script holds one entry per distinct signature in memory.

These are **radius-specific signature classes**, not guaranteed identical
whole reactions or exact mapped graph-edit templates. The signatures canonicalise
each side separately; validate their suitability for the intended chemistry.
This scheme deliberately groups reactions despite differences outside the chosen
local context. It does not merge a forward signature with its reverse.

## Choose a subset

For this demonstration, retain templates with at least two supporting records,
up to a maximum of 1000, ordered by support and then representative ID:

```bash
python3 - <<'PY'
import csv

minimum_support = 2
maximum_templates = 1000
with open('templates_r1.tsv') as source:
    eligible = [row for row in csv.DictReader(source, delimiter='\t')
                if int(row['support']) >= minimum_support]
selected = {row['representative_id'] for row in eligible[:maximum_templates]}
with open('unique_r1.rsmi') as source, open('selected_r1.rsmi', 'w') as output:
    for line in source:
        reaction, identifier = line.split()
        if identifier in selected:
            output.write(line)
print(f'Selected {len(selected)} templates')
PY
```

This selects the ethanol representative. Change the limits for the real data;
frequency alone does not establish reaction quality or applicability. Inspect
representatives, mapping and inferred bond changes before large-scale use.

## Apply the selected reverse reactions

```bash
cat > targets.smi <<'TARGETS'
CC=O acetaldehyde
CCC=O propanal
TARGETS

retrosynthesis -R 1 -P UST:AZUCORS -I selected_r1.rsmi -X proto \
  -U unmatched_r1.smi targets.smi \
  > decompositions_r1.textproto 2> retrosynthesis.log
```

`-I` reads the selected reversed reaction SMILES and constructs executable
transformations. `-R 1` sets the surrounding query context. Use the **same radius**
that defined the deduplication classes: deduplicating at radius 1 and then
building at radius 2 would arbitrarily retain just one of several larger contexts.
The tools share a radius concept, but do not assume every detail of query
construction and signature construction is identical.

For this example, acetaldehyde gives ethanol. The selected radius-1 ethanol
template does not deconstruct propanal; it is written to `unmatched_r1.smi`.
Using minimum support 1 also retains the propanol template, which deconstructs
propanal to propanol.

`-X proto` writes single-line textproto records described by
[`retrosynthesis.proto`](../../src/Molecule_Tools/retrosynthesis.proto).
Results identify the starting molecule, reaction, family, radius and precursor
SMILES. These are text records, not a TFDataRecord binary stream. Default output
without `-X proto` is human-readable SMILES-based output.

A reaction can have several embeddings, and different templates can generate the
same precursor structures. Do not interpret the number of generated records as
the number of independent synthetic routes. The `-m` options can discard or
record targets with multiple scaffold embeddings; `-b` limits a target to one
successful reaction. Neither should be enabled silently in an exploratory run.

## Repeat at other radii and validate recovery

Repeat fingerprinting, signature grouping, selection and application separately
for each radius. Keep radius-specific filenames and counts. Smaller contexts
usually generalise more broadly; larger contexts preserve more of the recorded
chemistry and tend to produce more distinct classes.

Before processing the full collection:

1. Apply each reverse template to its original product and check recovery of the
   expected precursors. Compare structures under an explicit salt, stereochemistry
   and standardisation policy, rather than literal SMILES text.
2. Check invariance to atom order, map-number relabelling and component order.
3. Include substitutions, couplings, bond-order changes, cyclisations and spectator
   ions in the validation set. Separate chemistry unsupported by reversal.
4. Track input, rejected, reversed, signed, unique and selected record counts.
   Keep each log and rejection file.
5. For predictive evaluation, separate related source reactions before selecting
   templates; duplicate records on both sides of an evaluation split inflate
   apparent performance.

The existing `rxn_signature_test` checks radius independence and invalid mapping;
`rxn_reverse_test` checks reversal, rejection, output failures and input-file
preservation. These tests are infrastructure checks, not validation of a new
reaction collection's chemical coverage.
