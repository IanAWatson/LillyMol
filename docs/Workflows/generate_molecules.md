# Running molecule generators together

`generate_molecules.sh` runs LillyMol's molecule generators against one starting
set, cleans their output, optionally filters by fingerprint distance, and writes
one deduplicated product set. It needs Python 3.8 or newer (standard library only),
Bash, Ruby and an installed LillyMol tree. No LillyMol Python bindings are needed.

```bash
source /path/to/LillyMol/activate_lillymol
generate_molecules.sh --input start.smi --run-dir experiment
```

The default generators are Medchem Wizard, Minor Changes and Random Molecular
Permutations. Other generators are enabled in a JSON configuration. Generation
can produce large numbers of molecules; start with a small input and inspect the
logs and counts. The [generator workflow](molecules_for_learning.md) explains the
different algorithms and their limits.

The final files are:

- `experiment/final/molecules.smi`: unique new molecules with sequential IDs and
  the methods that discovered them.
- `experiment/final/provenance.jsonl`: one JSON record per final molecule, linking
  that ID to its methods and, when requested and reliably available, parents.
- `experiment/final/complete.json`: output checksums and the final molecule count.

Starting molecules are excluded by default. Set `include_start` to `true` to keep
them. Sequential IDs use the configured `prefix` (`GEN` by default). They are
unique within a run, not permanent identifiers across changed runs/configurations.
The representative SMILES and output ordering can depend on partitioning.

## Local and cluster execution

Each generator runs in its own directory. All generators receive the same
prepared starting set; products are never fed into another generator.

```bash
# Sequential generator jobs; generation, cleanup and uniqueness overlap in pipes.
generate_molecules.sh --input start.smi --run-dir sequential --config options.json

# Up to four simultaneous generator jobs.
generate_molecules.sh --input start.smi --run-dir concurrent \
  --config options.json -parallel 4

# Prepare inputs, reference fingerprints and independently runnable job scripts.
generate_molecules.sh prepare --input start.smi --run-dir cluster_run --config options.json
```

The run directory may already exist and contain your configuration, input files
or notes. Preparation prints a warning and preserves them. This is supported:

```bash
mkdir experiment
cd experiment
# Create config.json here.
generate_molecules.sh --config config.json --run-dir . --input ~/start.smi prepare
```

Preparation refuses a directory containing previous-run artifacts or reserved
output names, such as `manifest.json`, `driver.py`, `prepared_start.smi`, a
generator directory or `final`. It also recognises partial preparation outputs.
The error lists the conflicting names without overwriting them. Use `execute` or
`collect` for an already prepared run; use another directory for a new one.
Concurrent preparation in the same directory is prevented by `.prepare.lock`.

Submit each `cluster_run/<generator>/run.sh` using your scheduler, or execute it
directly. The scripts change to their own directory and check pipeline exit
statuses. Submission itself is left to the user. Once all jobs finish:

```bash
generate_molecules.sh collect --run-dir cluster_run
```

Alternatively, run/resume prepared jobs locally and collect automatically:

```bash
generate_molecules.sh execute --run-dir cluster_run -parallel 4
```

Completed jobs are checked and skipped. A failed or missing job prevents
collection. A successful empty product file is allowed. Every pipeline process
must succeed; downstream success cannot hide an upstream failure. Completion
markers are written only after successful output publication. Collection is also
restartable, and incomplete final outputs do not get a completion marker.

The default local concurrency is one **job**, not one CPU. A pipeline can consume
several cores and substantial memory. The final deduplication has its own
`dedup_threads` setting, independent of generator concurrency. Avoid allocating
all available memory to concurrent uniqueness tables.

Prepared jobs require the same absolute executable/database paths and Python
interpreter to be available on the cluster. The run directory itself can move:
job scripts use relative paths inside it. `manifest.json` records the configuration,
commands, Python version, input identity and checksums for explicitly used
executables, packaged resources, supplied databases/libraries and prepared inputs.
Referenced files inside custom queries/configurations are not discovered recursively.
Keep those resources immutable during a run. Changed recorded resources or changed
completed outputs are rejected; prepare a new run after changing the installation
or configuration.

Preparation uses `.prepare.lock`, each active job has a `running.lock`, and
collection uses `collect.lock`. If a machine
or process is killed without cleanup, verify that it is no longer running before
manually removing its stale lock. Do not submit the same job twice concurrently.

## Configuration

Configuration paths in `ring_files`, `safe_libraries` and
`substituent_database` are relative to the JSON file; `${ENVIRONMENT_VARIABLES}`
and `~` are expanded there. Generator `options` and filter argument fields accept
command-line strings, tokenised with Python's `shlex.split()`. Paths inside these
strings should be absolute; quote paths containing spaces. No shell expansion or
execution is performed.
Unknown top-level settings and generator names are errors.

```json
{
  "generators": ["minor_changes", "medchem_wizard", "ring_replacement"],
  "provenance": "methods",
  "prefix": "AUG",
  "include_start": false,
  "dedup_threads": 8,
  "parallel_min_records": 10000,
  "options": {
    "minor_changes": "-l -x -M 100",
    "medchem_wizard": "-m 10 -M 50 -V . -y -l"
  },
  "filters": [
    {"make": "-FORMULA", "threshold": 0.5},
    {"make": "-EC3", "threshold": 0.25}
  ]
}
```

`options` replaces the preset arguments for that generator, while retaining its
packaged reaction/configuration/fragment resources. The driver owns the input
and stdout pipeline; do not specify output destinations or extra input files.
Use the native generator's seed option in its option string when supported.
There is no common seed interface across all generators.

The prepared `command.json` in each job directory records the generator command
and any preparation commands. Every executed pipeline is recorded in the log.
The driver invokes native executables directly, supplying the resources normally
selected by the convenience wrappers. `--bindir` can select another directory of
native binaries; otherwise `${LILLYMOL_HOME}/bin/$(uname)` is used, then PATH.

### Configuration reference

The configuration is a JSON object. Every top-level item is optional; `{}` uses
all defaults. These are the complete set of accepted top-level keys:

| Item | JSON type | Default when omitted | Meaning |
| --- | --- | --- | --- |
| `generators` | Array of strings | `["medchem_wizard", "minor_changes", "random_molecular_permutations"]` | Nonempty list of distinct generator names from the table below. Only listed generators run. |
| `options` | Object mapping generator names to option strings (or argument arrays) | `{}` | Replace the preset argument list for each named generator. Names must be supported, but can refer to disabled generators. An entry does not enable a generator. |
| `filters` | Array of filter objects | `[]` | Ordered proximity-filter stages. Every stage must pass; both ring-replacement generators bypass all stages. Filter object fields are listed below. |
| `provenance` | String | `"methods"` | `"none"`, `"methods"` or `"parents"`; controls the names and provenance records described in [Provenance](#provenance). |
| `prefix` | String | `"GEN"` | Prefix for sequential product IDs, for example `GEN000000001`. Must be nonempty and contain only letters `A–Z`/`a–z`, digits, `_`, `.` or `-`. |
| `include_start` | Boolean | `false` | Include the prepared starting molecules in the final set. Otherwise exclude them, even if a generator rediscovers them. |
| `remove_chirality` | Boolean | `false` | Remove atom-centred chirality from starting molecules using `fileconv -s remove`, before initial deduplication. `--remove-chirality` and `--keep-chirality` override the JSON setting during prepare/run. |
| `max_formula_difference` | Nonnegative integer up to 4294967295, or `null` | `null` | Apply a common native formula cutoff to supported generators. `--max-formula-difference N` overrides this field; the common value overrides per-generator cutoff flags. See [Maximum formula difference](#maximum-formula-difference). |
| `dedup_threads` | Integer greater than zero | `8` | Worker count for final parallel grouping/deduplication. Set to `1` for serial grouping. This is independent of local generator-job concurrency. |
| `parallel_min_records` | Integer greater than zero | `10000` | Minimum number of combined records before using parallel final grouping. Parallel grouping also requires at least twice `dedup_threads` records. This counts records before final deduplication, including provenance/acceptance records. |
| `ring_files` | Array of filename strings, or `null` | All installed `data/ring_replacement/rings_*.smi` files | Replacement-ring files pooled into one library shared by both ring generators. An explicit list replaces the installed collection. `null` also selects the installed collection; an empty list is an error when a ring generator is enabled. |
| `substituent_database` | Filename string, or `null` | Build from the prepared starting set | Existing BerkeleyDB library for `substituent_identification`. `--substituent-database` takes precedence. See [Substituent databases](#substituent-databases). Used only when that generator is enabled. |
| `safe_libraries` | Array of filename strings | `[]` | Additional SAFE-compatible fragment libraries. The library built from the starting set is always supplied as well. Used only when `safe_generate` is enabled. |

When a ring generator is enabled, preparation writes a checksummed
`ring_files.list` in the run directory. Both ring generators receive one
`-R F:../ring_files.list` option. A preinstalled list file is not required: the
list is built from `ring_files` or the installed `rings_*.smi` files.

This distinction matters for exact `ring_replacement`: repeated `-R` options
are sequential stages, with later stages also processing earlier products.
Passing the whole collection that way can produce combinatorial growth and
retain many intermediate molecules. One `-R F:` option pools the collection
into a single stage, applying alternatives to the starting molecule. Do not
add `-R` through `options`; select libraries through `ring_files` instead.
The support floor remains `-n 10` (minimum examples supporting a replacement,
not a product-count limit). Larger support floors can be set through the
existing generator option strings.

Previously prepared runs retain their saved driver and commands. Prepare a new
run directory to use this pooled-library behaviour.

Resource filename fields use the path-expansion rules at the start of this
section. Each `options.<generator>`, `filters[].make` and
`filters[].distance_options` value can be a command-line string. Single or double
quotes group arguments and are removed during tokenisation:

```json
{
  "options": {
    "sidechain_switcheroo": "-s '[R]!@-*' -z i -x 1 -X 50 -I -V"
  }
}
```

For a filename containing spaces, write for example
`"-C '/shared/project data/generator.textproto'"`. Dollar signs, backticks, `*`
and shell operators remain literal arguments; they are not evaluated. SMARTS
containing `#` are retained: comment parsing is disabled. Unmatched quotes are
reported with the configuration field name before any job is prepared.

Pre-tokenised arrays of strings are also accepted for existing configurations,
for example `["-M", "100"]`. These arrays are passed through without splitting
their individual elements. JSON numeric arguments must be strings in an array.
Internally, both forms are converted to argument lists and saved that way in the
manifest; worker jobs do not split them again.

An empty generator option string (`""`), or an empty argument array, removes the
preset arguments, but keeps the
resources and input arguments supplied by the driver. That may not be a valid
native invocation for every generator. Native `-S` and `-o` flags are prohibited
in `options`; for `substituent_identification`, `-d` and `-B` are also prohibited.
Use the dedicated database setting instead. Do not add positional input files.
All other native options are described by the linked generator documentation.

### Filter object reference

Each object in `filters` accepts exactly these fields:

| Item | JSON type | Default | Meaning |
| --- | --- | --- | --- |
| `threshold` | Finite number in `(0, 1]` | **Required** | Keep a candidate when at least one starting molecule has distance strictly less than this threshold. |
| `make` | Option string, or array of strings | `""` | Arguments to [gfp_make.sh](../GFP/gfp_make.md), used identically for starting molecules and candidates. An empty value uses its default fingerprint configuration. Examples: `"-FORMULA"` or `"-EC3"`. |
| `distance_options` | Option string, or array of strings | `""` | Additional arguments to `gfp_distance_filter`, such as component selection and weights via `-F`. The driver supplies the reference file, threshold, required neighbour count and SMILES output. |

`distance_options` cannot contain `-p`, `-T`, `-t`, `-N`, `-n`, `-f`, `-h` or
`-z`, which would alter the driver's acceptance/output semantics. Different
stages can match different starting molecules; see
[Modular proximity filters](#modular-proximity-filters) for the full behaviour.

### Maximum formula difference

Apply a common cutoff to every enabled generator that supports one:

```shell
generate_molecules.sh --input start.smi --run-dir generated --config config.json \
  --max-formula-difference 4
```

Alternatively set `"max_formula_difference": 4` in the JSON configuration.
The CLI value takes precedence over JSON. Either common setting overrides native
cutoff flags in `options`, including duplicate cutoff flags. Other native options
and presets are retained. Zero is a real cutoff, not a request to disable the
check. Omission or JSON `null` leaves existing native cutoff settings unchanged.

| Generator | Native option | Reference used by the native check |
| --- | --- | --- |
| `medchem_wizard` | `-f N` | Preprocessed starting parent, including recursive generation |
| `minor_changes` | `-f N` | Preprocessed starting parent |
| `sidechain_switcheroo` | `-f N` | Any preprocessed starting molecule in the collection |
| `substituent_identification` | `-Y maxfdiff=N` | Preprocessed starting parent |
| `ring_replacement` | `-f N` | Ring/region being replaced versus its replacement |
| `safe_generate` | `-f N` | Fragment pair being swapped, including breeding comparisons |

These retain the tools' native `MFormula::Diff` semantics, including aromatic
atom distinctions and additional molecular properties; the value is not simply
an atom-count difference. Fragment-pair checks and each tool's recursion rules
retain their native scope rather than imposing a common whole-product filter.
A cutoff of 1 is valid, including when atoms are added or removed.

`random_molecular_permutations` and `ring_replacement_inexact` have no supported
native formula cutoff and remain unchanged. This option does not enable a
generator or a proximity filter. Both ring generators still bypass proximity
filters, while exact ring replacement receives this formula cutoff.

The resolved setting and generated arguments are saved during `prepare`/`run`,
so local execution and cluster jobs use the same limit. To change the limit for
an already prepared run, prepare a new run; `execute` and `collect` reject this
CLI option. SAFE's `-f` overrides its `-C` textproto field without modifying the
user's configuration file. `substituent_identification` retains its unrelated
native `-f` fingerprint option; its formula cutoff is passed only to lookup,
not to the automatic database-building stage.

### Execution settings are command-line options

The input file (`--input`), run directory (`--run-dir`), configuration filename
(`--config`), installation (`--home`), binary directory (`--bindir`), execution
mode and local job concurrency (`-parallel` / `--parallel`) are not JSON fields.
They are supplied on the command line. An existing library can additionally be
selected with `--substituent-database`; that is the command-line override for the
JSON `substituent_database` field. Preparing a new configuration creates a new
run; editing a prepared run's manifest is not a supported way to change options.

### Generator presets

Supported generator names and presets:

| Name | Preset / resource |
| --- | --- |
| [`medchem_wizard`](../Molecule_Tools/medchemwizard.md) | Packaged `REACTIONS`; 10–60 atoms, product standardisation and valence filtering |
| [`minor_changes`](../Molecule_Tools/minor_changes.md) | Packaged configuration/fragments and `UST:AY`; soft limit of 1,000 variants per parent |
| [`random_molecular_permutations`](../Molecule_Tools/random_molecular_permutations.md) | Packaged transformation probabilities and libraries; 10–60 atoms, 1–6 rings, six-membered new rings, at most one ring added/lost |
| [`sidechain_switcheroo`](../Molecule_Tools/sidechain_switcheroo.md) | `[R]!@-*`, one exchange site, up to 100 smallest sidechains; entire input collection kept together |
| [`safe_generate`](../Molecule_Tools/SAFE.md) | Automatic [mol2SAFE](../Molecule_Tools/SAFE.md) `-I 1` preparation; starting-set fragment library, 100 random replacements and 100 breeding attempts |
| [`substituent_identification`](../Molecule_Tools/substituent_identification.md) | Supplied database, or one built from the starting set; ring-to-exocyclic substitution and `maxgen=100` |
| [`ring_replacement`](../Molecule_Tools/ring_replacement.md) | Installed ring collection, minimum 10 exemplars, relaxed substitution patterns |
| [`ring_replacement_inexact`](../Molecule_Tools/ring_replacement.md) | Same library/support floor; maximum 100 products per parent |

Limits retain native tool semantics; some are approximate or count attempts, and
preset bounds do not provide a global product-count limit. Chirality is retained
by shared cleanup; individual transformations may destroy or change stereochemistry.

To enable all eight, list all eight names under `generators`. A supplied
`substituent_database` is optional. For example:

```json
{
  "generators": [
    "medchem_wizard", "minor_changes", "random_molecular_permutations",
    "sidechain_switcheroo", "safe_generate", "substituent_identification",
    "ring_replacement", "ring_replacement_inexact"
  ],
  "substituent_database": "/shared/libraries/substituent.5.bdb",
  "provenance": "methods",
  "dedup_threads": 8
}
```

Ring generators use installed `rings_*.smi` files by default. Install the
[ring collection](../../data/ring_replacement/README.md) first, or specify a
`ring_files` array. Optional `safe_libraries` are additional SAFE-compatible
fragment libraries, such as collated DicerFragment textprotos. The driver does not install/uncompress libraries automatically.

## Substituent databases

When `substituent_identification` is enabled, supply an existing database with:

```bash
generate_molecules.sh --input start.smi --run-dir experiment --config options.json \
  --substituent-database /shared/libraries/substituent.5.bdb
```

The command-line option takes precedence over `substituent_database` in the JSON
configuration. Command-line paths are relative to the current directory; JSON
paths are relative to the configuration file. Supplying a database does not itself
enable the generator: include `substituent_identification` in `generators`.

If neither specifies a database, that job first builds
`substituent_identification/start.bdb` from `prepared_start.smi`, then uses it for
lookup. This preparation runs on the same machine as the job, so it also works
with cluster scripts. The build uses:

```bash
substituent_identification -B -R 5 -w 1 -M 12 -Y dbproto \
  -d start.bdb ../prepared_start.smi
```

A requested lookup atom type (`-P`) or imprecise fingerprint mode (`-f`) is also
applied to the automatic build. Other build settings use the recipe above.
`-w 1` allows fragments from small starting molecules. Native build mode removes
chirality, as it normally does for this tool. Its database and build log are
retained in the job directory; a failed job rebuilds its private database on retry
rather than appending to a partial build. A supplied database is never rebuilt.

A starting-set database is convenient, but a small starting set offers relatively
few substituents and may generate few or no new molecules after deduplication.
**Larger, relevant database-building collections generally provide more fragments
and more opportunities to generate molecules.** For production work, prefer a
database built from ChEMBL or an appropriate corporate collection. Additional
source molecules do not guarantee additional retained products: matching contexts,
fragment diversity, support and generation limits, and downstream filters all
matter. See [substituent identification](../Molecule_Tools/substituent_identification.md)
for building and tuning those libraries. Use the dedicated driver setting for the
database; do not put native `-d` or `-B` flags in the generator's `options`.

## Cleanup and structural identity

Starting molecules and products share the following
[fileconv](../Molecule_Tools/fileconv.md) cleanup; preparation can additionally
remove chirality from the starting molecules:

```bash
fileconv -V -g all -I change -f lod -i ICTE ...
```

This discards abnormal valences, applies standardisation, removes isotopes and
keeps the largest organic fragment using `lod`. Attachment labels do not enter
structural identity. **All input isotopes are removed**, including meaningful
isotopes. Isotope-sensitive applications need a different policy. Starting-set
duplicates are collapsed, retaining the first name. Products are compared using
LillyMol unique SMILES, retaining stereochemistry.

To remove starting-molecule chirality, set `"remove_chirality": true` in the
configuration or use:

```bash
generate_molecules.sh --remove-chirality --config config.json \
  --input start.smi --run-dir generated_achiral prepare
```

The command-line setting takes precedence. `--keep-chirality` overrides a true
JSON setting. Without either setting, starting chirality is retained. Removal
adds `-s remove` only to starting-set preparation, before deduplication, parent
ID assignment and reference fingerprint generation. This can merge enantiomers
or other stereoisomers; the first input name is retained. Generators see the
resulting prepared molecules. The shared product cleanup retains any chirality
present in their output.

The resolved setting is saved in `manifest.json`. These switches apply to
`prepare`/`run`; prepare a fresh run to change chirality handling after preparation.

Generation, cleanup and per-job deduplication form a pipeline. Exact
`ring_replacement` bypasses the immediate `unique_molecules` step to avoid an
additional in-memory uniqueness table. Its products are still cleaned, tagged
when requested, and deduplicated during final cross-generator grouping.
Other jobs use [common_names](../Molecule_Tools/common_names.md) for parent
tracking where needed; otherwise
[unique_molecules](../Molecule_Tools/unique_molecules.md) suppresses duplicates.
Names are converted to unambiguous internal tokens before cross-job grouping;
original names containing spaces or punctuation cannot collide with provenance
delimiters.

Shared cleanup and every workflow uniqueness invocation use `-i ICTE`, including
starting-set preparation, serial final grouping, and parallel workers. The
parallel sorting stage receives it through `-msort -i ICTE -msort`. Invalid
connection tables, including unparseable chirality, are reported in the stage's
log and skipped while processing continues. This does not suppress failures such
as missing input files or an executable exiting unsuccessfully. `common_names`
workers use the same input-error policy. Existing prepared runs retain their
saved driver; prepare a fresh run to use these defaults.

Large final sets use
[unique_molecules_parallel.sh](../Molecule_Tools/unique_molecules_parallel.md),
with `common_names` as its
worker when provenance is retained. That wrapper partitions by molecular formula,
which keeps structurally identical molecules together, and processes partitions
independently. Small sets use the corresponding serial tool. The threshold is
`parallel_min_records` (default 10,000), with an additional small-input guard.
Working partitions use a separate temporary directory per invocation.

## Provenance

- `none`: final names are sequential IDs only. Job deduplication skips provenance
  tagging; final grouping uses `unique_molecules`.
- `methods` (default): final names append the distinct generator names; the JSONL
  file records each method.
- `parents`: additionally records original parent names for Minor Changes and
  Medchem Wizard, whose output-name conventions have been checked. Other adapters
  omit unknown parent fields rather than guessing. Parent names are in the JSONL file,
  not used as product IDs.

Internally the prepared starting set gets unique `LMSTART...` names;
`parents.json` maps these back to the retained original names. The JSONL output
includes both the internal `parent_id` and the original `parent` name when known, so duplicate
input names do not make different starting structures indistinguishable. This avoids
confusing starting names with generator-added suffixes. A generator option that
changes its naming convention can make the parent unavailable. Multi-parent
lineage is not inferred for fragment exchange or breeding.

Provenance records **discovery**, not which generator qualified the product for
acceptance. If Minor Changes produces a molecule that fails the distance filters,
but ring replacement produces the same molecule, the molecule survives and both
methods are recorded. Detailed reaction names and generator-specific raw product
names are not preserved in the final provenance table.

### Provenance diagnostics

Collection automatically writes three tab-separated reports in `final/` when
provenance is enabled:

- `provenance_summary.tsv`: unique final products attributed to each method,
  exclusive products, shared products, and percentage of the final collection.
  Enabled methods with no products are included.
- `provenance_overlap.tsv`: each pair of generators, their intersection count,
  percentage of each generator's products in that intersection, and Jaccard
  similarity (intersection divided by union).
- `provenance_combinations.tsv`: exact method combinations and their counts,
  including combinations involving three or more methods.

Repeated discoveries by the same method, including different parents, count once
per final molecule. These reports describe **retained final molecules**, not all
products before filtering. As with the JSONL, attribution records discovery:
a method may receive credit even when another method qualified that molecule
for acceptance.

`starting_set` has its own summary row when present and appears explicitly in
exact combinations; it is excluded from generator-pair comparisons. An exclusive
product has only that one provenance source, including starting-set membership.
Percentages use the entire final collection as denominator, including any
starting-only molecules. Zero denominators produce zero. Counts in the exact
combination report sum to the number of final molecules; method counts can overlap.

To produce or regenerate reports for a completed run, including runs prepared
with an older driver:

```shell
generate_molecules.sh --run-dir generated report
```

This streams `final/provenance.jsonl`, retaining only counters for method
combinations, so memory use does not grow with the number of molecules. It checks
the completed output checksums and record count, needs no chemistry executables,
and does not rerun generators. Each JSONL record represents one unique final
molecule. Reports are unavailable with `provenance: "none"`; collection omits
them and the explicit `report` command gives an error.

### Compact provenance and checksums

Intermediate SMILES names use short, lossless provenance codes, not hashes. For
example `mc:42:1` means Minor Changes, parent `LMSTART000000042`, and accepted;
`mc:0:0` means Minor Changes, unknown parent, and not yet accepted. Stable method
codes are `mw`, `mc`, `rp`, `ss`, `sg`, `si`, `rr`, `ri`, and `st` (starting set).
Multiple discoveries are joined with `|`. The parent names remain in
`parents.json`; they are not repeated in intermediate tokens. These tokens have
no hash-collision risk, and molecular deduplication still uses LillyMol's
structural comparison, not a shortened hash.

Final `provenance.jsonl` keeps full method names for readability, uses compact
JSON, and omits `parent_id`/`parent` when unknown rather than repeating nulls:

```json
{"id":"GEN000000001","origins":[{"method":"minor_changes"}]}
```

Consumers should treat missing parent fields as unknown (for example,
`origin.get("parent")` in Python). Known parents retain both fields.

File-change checks in manifests and completion markers use 64-bit BLAKE2b
checksums (`checksum_algorithm: "blake2b-64"`), represented by 16 hexadecimal
characters instead of SHA-256's 64. The small collision risk is accepted for these
file-change checks; these checksums are not molecular identity keys. The reader
also recognises earlier SHA-256 metadata and base64 provenance tokens.

Newly prepared runs use the compact format. Existing prepared runs continue to
use their saved driver; their files are not rewritten automatically. In a
four-product smoke test with identical final molecules, job product/intermediate
SMILES files became approximately 63–64% smaller and final provenance JSONL 35%
smaller. Savings depend on names, generator mix and parent tracking.

## Modular proximity filters

`filters` is an ordered list. Each stage generates fingerprints with
[gfp_make.sh](../GFP/gfp_make.md), then runs `gfp_distance_filter` against a cached fingerprint file
of the prepared starting set:

```bash
gfp_make.sh <make arguments> candidates.smi |
  gfp_distance_filter <distance_options> -p reference.gfp -T <threshold> -N 1 -f -
```

A stage keeps a product if its distance is **strictly less than** the threshold
for at least one starting molecule, following the current implementation. Each
stage must pass, but it may match a different starting molecule at each stage.
No distance stages means no proximity restriction. Thresholds must be in `(0,1]`.
`make` may specify one fingerprint or a composite; `distance_options` can specify
GFP component selection/weights (for example repeated `-F` arguments). The driver
owns the reference, threshold, acceptance-count and output options.

The example applies a fast
[formula fingerprint](../Molecule_Tools/formula_fingerprint.md) first, followed by EC3. The formula
filter is an independent selection criterion, **not** a guaranteed lossless bound
on EC distance. Choose thresholds empirically. Counts after every stage are saved
in each job's `complete.json` alongside elapsed time and product counts.
`counts.clean_products` counts records after cleanup and optional per-job
uniqueness; `counts.clean_unique` is also supplied for jobs that perform that
uniqueness step. Exact ring replacement omits `clean_unique`, since duplicates
may remain until final grouping.

**Both ring-replacement generators bypass all distance stages.** Acceptance is
resolved before final structural deduplication, so their exemption is not lost
when another generator also discovers the same structure.

## Testing

From `src`:

```bash
python3 test/generate_molecules/driver_test.py
python3 test/generate_molecules/parallel_test.py
```

These tests cover discovery/acceptance separation, exclusion of starting
molecules, missing/altered outputs, parent extraction, empty outputs, failed
upstream processes, worker/sorter failures, shell-sensitive arguments and empty
sort partitions. The `test/msort_parallel/chunks` executable regression covers
indivisible formula groups, more partitions than records, and output failures. Real smoke tests additionally exercised all eight native
adapters on a two-molecule set, including an independently executed job script,
local concurrency, both deduplication workers, and formula-then-EC filtering.
