# Generate substitutions from observed activity effects

`substituent_activity_generate` proposes molecules by applying one substitution
supported by an exported [substituent_activity](substituent_activity.md) analysis.
It selects changes associated with increasing or decreasing the supplied numeric
endpoint, then finds applicable sites using the saved context fingerprint and
the identity of the departing fragment. No donor database is needed at runtime.

```shell
substituent_activity_generate -B activity_changes.pb -D increase \
  -u 5 -m 0.3 -f 0.8 -n 100 \
  -S suggestions.smi -O explanations.tsv candidates.smi
```

This selects transformations supported by at least five distinct measured pairs,
with an observed mean increase of at least 0.3 and at least 80% of their deltas
strictly positive. It writes at most 100 distinct products per starting molecule.
Use `-D decrease` for numerically lower values. Neither the endpoint name nor its
units determines what is desirable; choose the direction appropriate to the
scale used in the analysis.

## Inputs and evidence selection

Use `-B file.pb` for binary protobuf or `-T file.textproto` for textproto. Both
accept gzip-compressed files, including the `.gz` exports from the analysis tool.
Supply exactly one analysis file and at least one molecule input. Molecule formats
are inferred from filenames, or specified with `-i`. A molecule filename of `-`
means stdin, defaulting to SMILES. The analysis file can also be `-`, provided
molecules are read from files instead.

| Option | Meaning | Default |
| --- | --- | --- |
| `-D increase` / `-D decrease` | Desired numeric endpoint direction | Required |
| `-u N` | Minimum distinct measured pairs per transformation/context | 3 |
| `-m X` | Minimum observed mean effect magnitude in the requested direction | 0 |
| `-f X` | Minimum fraction of deltas strictly in the requested direction | 0.5 |
| `-n N` | Maximum distinct products written per parent | 100 |
| `-S file` | Product SMILES file | stdout |
| `-O file` | Detailed tab-separated explanations | Not written |
| `-v` | Report saved settings and generation counts | Off |

Unlike the donor support option of `substituent_identification`, `-u` here counts
**distinct measured pairs** in the saved analysis. It does not count how often a
fragment occurred in the donor database. Pairs can share molecules or chemical
series, so this count is not a count of independent experiments.

Both directions of every transformation are considered. Reversing swaps the
fragments and negates the observed mean and median; the standard deviation is
unchanged. Directional support is calculated from the actual positive or negative
count in the saved direction. Zero deltas support neither direction. A mean of
zero is never selected, even with `-m 0 -f 0`.

These are evidence filters, not a predictive model. Effects refer to the supplied
endpoint scale without conversion. A reported observed mean delta should not be
added to a new molecule's activity as a reliable prediction.

## Applicability and one-change generation

The tool loads and validates version 1 analyses, their observations and selection
statistics. Unsupported fingerprint configurations, inconsistent evidence and
unavailable preprocessing directives are errors. Atom typing, exact radius,
standardisation, aromaticity, largest-fragment selection and chirality policy are
replayed from the saved configuration. These settings cannot be overridden on the
command line. Use `-v` to inspect them. Referenced external standardisation files
must remain accessible. Matching these analysis settings to the original donor
database remains the analysis producer's responsibility.

The saved configuration determines treatment of chirality. Directional bond stereo
is discarded. Input isotope labels remaining after saved preprocessing are an
error, since isotope 1 identifies fragment attachment atoms. If the saved
standardisation includes `isotope`, those input labels are removed automatically.
Generated products contain no attachment isotope labels.

For each starting molecule, the library examines:

- Hydrogen growth sites: compute the rooted context and find rules whose departing
  fragment is `H`.
- Each directed side of a non-ring single bond: identify the departing fragment,
  compute the context on the retained side and find matching replacement rules.

Only the saved exact radius is used, without fallback to a smaller radius.
A context bit alone is insufficient: the departing fragment must match too,
including its attachment position. Replacement fragments are compiled once and
joined using the existing generator's attachment and valence handling. Replacing
a fragment with implicit hydrogen is supported. Ring bonds are not broken.
The context SMARTS is explanatory metadata and is not searched; generation also
works when that field is absent. Fingerprint collisions and coarse atom typing
remain limitations of the applicability model.

Every product is generated independently from its starting molecule. Products are
never fed back into generation, and multiple observed deltas are not added.
Alternative sites and substitutions produce separate products. Complete product
unique SMILES is used to remove duplicates **within each parent**; all distinct
transformation explanations for a retained product are kept. A product identical
to its preprocessed parent is discarded.

Products are emitted in deterministic discovery order, not ranked by predicted
benefit or mean effect. The `-n` limit keeps the first N distinct products.
Remaining sites are still examined so that alternative explanations for those
retained products are collected. Additional candidates are omitted and reported;
this is an output limit, not a bound on generation time. Analysis generation-cap
hits are reported separately as potentially incomplete underlying evidence.
The analysis `-M` limit describes evidence discovery, not a new restriction on
reverse substitutions; a reversed rule can add the originally departing fragment.

## Outputs

Product output is one SMILES per line, with an identifier derived from the parent
identifier and input position. The first word of the parent's name is used, or
`molecule` when unnamed. Annotations include the observed mean delta, pair support,
directional fraction and number of explanations. With multiple explanations,
these displayed statistics refer to the first explanation, not a combined effect
or the most favourable explanation.

Use `-O` to retain **every** explanation. Its TSV includes product and parent IDs,
the zero-based transformation index in the analysis, a reverse flag, radius,
context bit, directed from/to fragments, pair and molecule counts, observed mean
and median delta, standard deviation (`NA` for one pair), directional support
fraction, count of capped evidence sources, and context SMARTS. Floating point
output uses `fmt` with three decimal places; full precision remains in the source
analysis protobuf. `-S -` or `-O -` can use stdout, but both cannot do so together.
Existing input files and the analysis file are protected from output overwriting.

## Build and tests

The shared substitution library currently requires BerkeleyDB at build time,
although generation does not open donor databases.

```shell
cd src
bazel build -c opt --config=native //Molecule_Tools_Bdb:substituent_activity_generate
bazel test -c opt --config=native //Molecule_Tools_Bdb:substituent_activity_generate_test
```

Tests use actual exported analyses to check forward and reverse changes, deletion
to hydrogen, evidence thresholds, zero deltas, output limits, multiple explanations,
wrong departing fragments and contexts, preprocessing and chirality, gzip/text
input, invalid evidence and output-file protection. Library tests also exercise
compiled rule application without opening any databases.
