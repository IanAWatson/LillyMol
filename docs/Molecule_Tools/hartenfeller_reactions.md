# Hartenfeller reactions

The complete set of **58 native LillyMol textproto reactions** is available in
[`data/hartenfeller/native`](../../data/hartenfeller/native), indexed in the
[collection README](../../data/hartenfeller/README.md). No download, Python binding
or spreadsheet dependency is needed to use those files:

```shell
trxn -P "$LILLYMOL_HOME/data/hartenfeller/native/47_amide_coupling.textproto" \
  -m each -M all -z i -V . -o usmi -S - acids.smi amines.smi > amides.smi
```

All 58 supplied examples have reference-product regression checks. The optional
collection retains its upstream attribution and noncommercial conditions, detailed
in [NOTICE.md](../../data/hartenfeller/NOTICE.md), and is not enabled in Medchem
Wizard's default reaction list. Most reactions take two external reagent files;
9 and 17 take one. Fixed fragments inside some files encode added atoms in a
**net transformation**, not complete experimental synthesis protocols.

## Optional acquisition of original supporting information

Acquire the original collection of **58 forward reaction templates**, together
with their example reactants, and try them using LillyMol's `trxn`:

```shell
uv pip install xlrd
python contrib/bin/fetch_hartenfeller_reactions.py \
  --output "$HOME/hartenfeller_reactions" --include-pdf
```

Run this from the LillyMol repository root, using an environment with `xlrd`.
Alternatively install that acquisition-only dependency with `python -m pip install xlrd`.
No LillyMol Python bindings or RDKit are required. Network access is required to
download the original files. The output directory must be new or empty.

The source is Hartenfeller, Eberle, Meier, Nieto-Oberhuber, Altmann, Schneider,
Jacoby and Renner, **A Collection of Robust Organic Synthesis Reactions for In
Silico Molecule Design**, *JCIM* 2011, 51, 3093–3098,
[DOI: 10.1021/ci200379p](https://doi.org/10.1021/ci200379p).
The [publisher-hosted spreadsheet](https://acs.figshare.com/articles/dataset/2568199)
and [explanatory PDF](https://acs.figshare.com/articles/journal_contribution/2568208)
are available through Figshare. Its metadata labels the files **CC BY-NC 4.0**;
the downloaded collection retains that information in `SOURCE.json` and
`README.txt`. These third-party definitions are not included in LillyMol's default
reaction distribution. The optional PDF has its own source metadata.

## Downloaded files

- The original `ci200379p_si_003.xls`, unchanged, with a recorded SHA-256 checksum.
  Downloads are also checked against Figshare's supplied MD5 checksum.
- `reactions.json` and `reactions.tsv`: all 58 definitions, original names,
  original reaction SMARTS, and original example reactants. IDs 1–58 follow the
  spreadsheet order. No templates are rewritten or merged.
- A numbered directory for each reaction, containing `reaction.smirks`,
  `scaffold.smi`, an optional `sidechain.smi`, and an executable `example.sh`.
- With `--include-pdf`, the original explanatory PDF.

To extract an already downloaded spreadsheet without accessing the network:

```shell
python contrib/bin/fetch_hartenfeller_reactions.py \
  --spreadsheet /path/to/ci200379p_si_003.xls \
  --output "$HOME/hartenfeller_local"
```

Local spreadsheets are checked for the expected columns and 58 reactions, but
their source identity and licensing metadata are not authenticated online.

## Running examples and your own molecules

For example, run the supplied Williamson ether reaction:

```shell
TRXN="$LILLYMOL_HOME/bin/$(uname)/trxn" \
  "$HOME/hartenfeller_reactions/29_williamson_ether/example.sh" > ether.smi
```

`TRXN` defaults to `trxn` on `PATH`. Paths containing spaces are supported.
The generated script changes into its own directory and runs its supplied examples.
Each nonempty second-reactant column becomes a sidechain reagent file. The two
unimolecular templates need only a scaffold file.

Use your own reagent files with the original template:

```shell
trxn -K "F:$HOME/hartenfeller_reactions/29_williamson_ether/reaction.smirks" \
  -J rmsmkele -m each -M all -V . -o usmi -S - alcohols.smi halides.smi > ethers.smi
```

`-J rmsmkele` handles leaving atoms present on the left but missing from the
product specification. `-m each` and `-M all` request scaffold and reagent match
enumeration; `-V .` discards valence-invalid products. Generated example scripts
also use `-z i` to tolerate an example that does not match. They do not run chemical
standardisation: the original templates include charge-separated nitro groups.
Do not assume these source templates match LillyMol-standardised representations.

## Native LillyMol reactions

All 58 native adaptations are available in the optional
[`data/hartenfeller/native`](../../data/hartenfeller/native) collection:

| Original ID | Transformation |
|---:|---|
| 2 | [Benzimidazole from a carboxylic acid or methyl ester](../../data/hartenfeller/native/02_benzimidazole_carboxylic_acid_or_methyl_ester.textproto) |
| 3 | [Benzimidazole from an aldehyde](../../data/hartenfeller/native/03_benzimidazole_aldehyde.textproto) |

Reactions 2 and 3 retain the original requirement for adjacent primary and N-carbon-substituted
secondary amines on a six-membered aromatic ring. The acid/ester reaction accepts
carboxylic acids and **methyl** esters, preserving the original scope. The aldehyde
must have a carbon substituent; formaldehyde is excluded. Unsubstituted
ortho-phenylenediamine (two primary amines) is also outside these particular
queries. Net transformations are represented; conditions and auxiliary reagents
are not modelled.

For example:

```shell
printf 'c1c(NC)c(N)ccc1 diamine\n' > diamines.smi
printf 'CC(=O)O acetic_acid\n' > acids.smi
trxn -P "$LILLYMOL_HOME/data/hartenfeller/native/02_benzimidazole_carboxylic_acid_or_methyl_ester.textproto" \
  -m each -M all -z i -V . -o usmi -S - diamines.smi acids.smi > benzimidazoles.smi
```

The product is 1,2-dimethylbenzimidazole, represented by `Cn1c(C)nc2ccccc21`
(the emitted unique SMILES can use another equivalent ordering). For reaction 3,
use its textproto file and an aldehyde file such as `CC=O acetaldehyde`.

Each SMARTS has **atom-map annotations** matching the original map labels where
available. These are human-readable labels: native reaction directive indices
still refer to **zero-based matched-atom positions**, not atom-map numbers. The
comments at the top of each file give the mapping between the two systems.

Both adaptations use `toggle_kekule_form` to place a double bond at the shared
aryl edge. They form a single bond from the secondary amine to the reagent carbon
and a double bond from the primary amine to that carbon. Removing the reacting
carbonyl oxygen and, for reaction 2, the entire departing hydroxyl/methoxy fragment
completes the ring. Other carbonyls and unrelated functional groups are retained.

Regression tests compare independently specified expected structures for the
original examples, methyl esters, aryl reagents, substituted benzene, pyridine and
naphthalene substrates, both starting Kekule arrangements, explicit hydrogens and
remote stereochemistry. Negative cases check scaffold and reagent selectivity.
Run them with:

```shell
ruby src/test/run_all_test.rb -bindir "$LILLYMOL_HOME/bin/$(uname)" hartenfeller_reactions
```

The test also needs `fileconv` in the selected binary directory. These tests cover
specific structures, not general experimental substrate compatibility.

### Additional native families

The [collection index](../../data/hartenfeller/README.md) links to every file.
The following families required explicit adaptations or chemical corrections:

| IDs | Transformations and scope |
|---|---|
| 4–6 | Benzothiazole and benzoxazole cyclisations. The aldehyde in 5 must be aromatic; 6 accepts carboxylic acids, not esters. The shared aryl edge uses `toggle_kekule_form`. |
| 7 | Thiazole from an alpha-Cl/Br/I ketone and primary thioamide. The source requires a CH1 alpha carbon, excluding alpha-CH2 haloketones. Explicit orders give C=C and C=N bonds and reduce C=S to a single C–S bond. |
| 16 | 1,2,4-Triazole from a carbon-substituted nitrile and acid, methyl ester or ethyl ester. A fixed NN fragment supplies the two additional nitrogens. Only the two external reagent files are required. |
| 17 | Hydroxynicotinonitrile from a 1,3-diketone. It needs only a scaffold input; a fixed `NC(O)=CC#N` fragment describes the additional product atoms. Asymmetric diketones generate both regioisomers; symmetry-equivalent orientations are suppressed. |
| 24 | Friedländer quinoline from an ortho-aminobenzaldehyde and a ketone with a qualifying alpha CH2. Kekule adjustment and explicit double-bond joins preserve the fused aromatic product. |
| 25–27 | Benzofuran, benzothiophene and indole annulations from ortho-Br/I substrates and carbon-substituted terminal alkynes. Chlorides and internal alkynes are outside the source scope. Reaction 26 removes the original S-methyl group. |
| 28 | Aromatic oxadiazole from a nitrile and carboxylic acid, correcting the saturated ring previously produced by LillyMol SMIRKS processing. |
| 34–40 | Mitsunobu substitutions, with inversion of specified alcohol stereochemistry. IDs 37–40 are tetrazole alkylations. IDs 37/38 match the original 1H form and 39/40 the 2H form. IDs 37/39 produce N1 substitution; 38/40 produce N2 substitution. |
| 53 | Activated decarboxylative biaryl coupling. Explicit environments require an ortho carbonyl, sulfinyl/sulfonyl or nitro activator on the carboxyl-bearing benzene ring. Both neutral and charge-separated nitro are supported. |

The fixed fragments in 16 and 17 describe **net transformations**, not experimental
reagent recommendations. In 17, both original carbonyl oxygens are removed and
the product hydroxyl oxygen comes from the fixed fragment. Carbonyl oxygen isotope
labels therefore do not transfer to the product hydroxyl. This explicit convention
resolves the original unmapped-oxygen ambiguity; it is not a mechanistic isotope
mapping claim. The hydroxypyridine tautomer is retained as in the source template;
subsequent chemical standardisation may change it.

All native Mitsunobu adaptations (34–40) explicitly invert an existing alcohol
stereocentre; the original templates did not specify that stereochemical change.
Unspecified chirality remains unspecified. Concrete tetrazole bond orders and
hydrogen recalculation accommodate the two starting tautomers. The four tetrazole source IDs
are retained even though there are only two final substitution patterns, so
combining their output can yield duplicates.

Reaction 53 also corrects the source's ambiguous `!OH1` condition: the intended
non-hydroxyl substituent is expressed as `R0 AND (not O OR O with H0)`. This permits
non-oxygen substituents regardless of hydrogen count while excluding an OH group.
Activation atoms are retained, as are unrelated functional groups in all files.

### Scaffold and reagent match control

The reaction files do not force individual-hit or combination enumeration. Use
`trxn -m` to choose how scaffold hits are applied:

- `-m each`: one product per scaffold embedding.
- `-m do=0`: use just the first embedding (indices start at zero).
- `-m 1`: process at most one scaffold hit; a larger number permits more.
- `-m comb`: enumerate hit combinations.
- `-m RMX`: skip scaffolds with multiple hits.
- Without `-m`, retain the tool's normal successive-hit processing.

For example, reaction 29 with ethylene glycol (`OCCO`) and ethyl bromide (`CCBr`)
gives two equivalent monoethyl products with `-m each`, a monoethyl product with
`-m do=0` or `-m 1`, and the diethyl product by default or with `-m 2`.
`-m comb` gives the monoethyl and diethyl structures; equivalent combinations are
deduplicated by that mode. The regression tests exercise these behaviours.

`-M all` and `-M do=0` similarly control external sidechain-reagent matches.
Query-level embedding uniqueness and symmetry determine which hits are available;
`-m` determines how those hits are processed. Exported templates retain distinct
orientations instead of silently dropping potential regioisomers. Consequently
some symmetric examples emit duplicate products with `-m each`.
Use `unique_molecules` downstream when unique structures are wanted; `-u` and `-k`
can also reduce embeddings, with the usual risk of omitting different products.

### Conversion compatibility and deliberate differences

[`compatibility.tsv`](../../data/hartenfeller/compatibility.tsv) records the
original SMIRKS status, native product counts and product-set agreement for each
supplied example, using `-m each -M all`. Of the 41 examples with valid original
LillyMol SMIRKS products, 39 retain the same native product set. Two are corrected:

- **28:** concrete C=N bonds produce the intended aromatic oxadiazole instead of
  the previously saturated ring.
- **42:** aliphatic `C` alkene atoms exclude aromatic Kekule double bonds. The
  erroneous extra aryl-coupling product is no longer generated.

An independent RDKit execution of the original templates agreed with the native
product sets for 51 supplied examples. Six original RDKit examples had no valid
products (2–6 and 53), covered instead by explicit native structure tests. The
remaining difference is **41**: the source specifies E-alkene directionality,
which neither LillyMol's existing SMIRKS processing nor this native template
imposes. Its alkene geometry remains unspecified; it must not be described as
stereochemically equivalent to that source notation.

All native Mitsunobu reactions (34–40) specify inversion at an existing alcohol
stereocentre, an explicit improvement over the source's unspecified treatment.
The suite checks this with a chiral secondary alcohol. Reactions 53, 55 and 56
accept LillyMol-standardised neutral nitro groups as well as the charge-separated
forms in the original examples.

### Complete native audit

Audit the full native collection against the original supplied examples:

```shell
python contrib/bin/fetch_hartenfeller_reactions.py \
  --spreadsheet "$HOME/hartenfeller_reactions/ci200379p_si_003.xls" \
  --output "$HOME/hartenfeller_native_audit" --validate \
  --native-dir "$LILLYMOL_HOME/data/hartenfeller/native" \
  --trxn "$LILLYMOL_HOME/bin/$(uname)/trxn"
```

The output directory must be new or empty. The report records whether each result
used SMIRKS or textproto, together with the selected reaction file's checksum.
The extracted original templates and `example.sh` scripts are unchanged;
`--native-dir` selects replacements only for the audit.

All **58 supplied examples produce valence-valid products using textproto**.
The regression suite compares each reaction's unique product set against
[`examples.json`](../../data/hartenfeller/examples.json), checks selected broader
substitution/regioisomers and rejects out-of-scope substrates. These computational
checks do not establish general experimental substrate compatibility.

The audit command supports a partial native directory by falling back to original
SMIRKS for missing IDs; the distributed directory contains every ID, and the full
catalogue regression checks that none are missing or duplicated.

The native files remain separate from unchanged source templates and are not
added to Medchem Wizard's default reactions. They retain the upstream attribution
and noncommercial conditions; see [the collection notice](../../data/hartenfeller/NOTICE.md).

## Audit the whole collection

Add `--validate` during acquisition to run every supplied example:

```shell
python contrib/bin/fetch_hartenfeller_reactions.py \
  --spreadsheet /path/to/ci200379p_si_003.xls \
  --output "$HOME/hartenfeller_audit" --validate \
  --trxn "$LILLYMOL_HOME/bin/$(uname)/trxn"
```

Each reaction runs in a separate process, with a default 30-second timeout
(adjustable with `--timeout`). Its directory receives `products.smi` and
`stderr.log`. `compatibility.tsv` and `validation.json` record reaction ID/name,
return code, product count and status; the JSON also records the executable path
and checksum. The acquisition remains available even when examples fail. The
command returns nonzero unless all 58 produce products.

The first audit of the original templates using LillyMol on 16 December 2026 found:

| Status | Templates |
|---|---:|
| Produced at least one valence-valid product | 35 |
| Completed without a product | 2 |
| Failed while reading the reaction | 21 |

The failures report `Bond::number_of_bonds:what kind of bond is this 0` and abort.
A debugger trace locates the abort during SMIRKS construction, through
`RXN_File::AdoptReagentAndProduct` into
`ISIS_RXN_FILE_Molecule::allocate_mdl_atom_array`, which calls `Atom::nbonds()`
on a zero-type bond. It happens before enumeration, not during product filtering.
The two empty examples are IDs 16 and 53. These outcomes are compatibility results,
not a judgement on the chemistry. The collection is **not yet a fully supported
LillyMol reaction library**, and a product from one example is only a smoke test.

### Zero-bond fixes

Investigation identified two separate sources of zero-order bonds:

1. The heuristic mapper used bare `AROMATIC_BOND` flags in temporary molecules.
   Invalidating perceived aromaticity cleared the flag and left zero. These
   temporary bonds now have a concrete single-bond order and permanent aromatic
   marking. The original query and real molecules are unchanged by this adapter.
2. Reaction-edit construction used `BOND_TYPE_ONLY`, which removes aromatic flags,
   on a product `:` bond. When an actual bond addition/change was needed, it could
   emit a zero-order edit. Such unsupported edits now fail construction with a
   diagnostic requesting concrete Kekule product orders. Unchanged aromatic
   bonds remain supported. No arbitrary single-bond replacement is made.

After these fixes, the original 58 examples give:

| Status | Templates |
|---|---:|
| Produced at least one valence-valid product | 41 |
| Completed without a product | 5 |
| Rejected during construction, without aborting | 12 |
| Zero-bond aborts | 0 |

Eleven rejected templates require concrete product Kekule orders: IDs
2–7, 24 and 37–40. ID 17 is rejected because an unmapped oxygen occurs on both
sides and cannot be resolved unambiguously. Empty examples are IDs 16, 25–27 and
53. These distinctions are important: preventing a crash does not itself implement
aromatic ring formation or validate a template's chemical results.

The next step is to supply or derive Kekule product orders for the affected
aromatic transformations and compare products with independently checked
expectations. Converted LillyMol reactions should be maintained separately from
the unchanged source templates, with any aromaticity, leaving-group or
charge-representation adaptations recorded.
