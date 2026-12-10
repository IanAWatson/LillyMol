# dicer_fragments_collate

This tool aggregates multiple `dicer_data::DicerFragment` protos
into an aggregated form. This problem might arise in a situation
where dicer has been run across multiple sets of molecules, each
of which generated its own set of protos, which need to be
aggregated across those multiple results.

The tool is `bin/Linux/dicer_fragments_collate`, built from
`src/Utilities/General/dicer_fragments_collate.cc`. A separate Python
script, `contrib/bin/dicer_fragments_collate.py`, has a different
interface and is not described here.

For example if one file contained
```
iso: ATT smi: "O[1CH]=O" par: "CHEMBL1213530" nat: 3 n: 100 
```
and another contained
```
iso: ATT smi: "O[1CH]=O" par: "SIGMA28760326" nat: 3 n: 50 
```
these records have no leading SMILES, so `-nosmi` is required. Without it
the first token is read as a SMILES and the tool stops with
`cannot process line 1`. With the records saved as `chembl.txt` and
`sigma.txt`, the command is
```
dicer_fragments_collate -nosmi chembl.txt sigma.txt
```
which writes the aggregated records to stdout. The aggregated result
for these two records would be
```
iso: ATT smi: "O[1CH]=O" par: "CHEMBL1213530" nat: 3 n: 150 
```
where the `n` attribute is the sum of the individual values,
and the `par` value is that of the first one encountered as
the files are scanned.

## Scalability
When run on large collections, with few restrictions on what fragments
get formed, this tool can consume large amounts of RAM, since the
data is loaded into internal hashes.

## Arguments
The arguments are
```
Aggregates multiple dicer_data::DicerFragment text proto files
 -p <support>        minimum support level (n: value) for inclusion
 -nosmi              each record does not contain a leading non-unique smiles
 -maxat <n>          discard input that contains more than <maxat> atoms
 -r <n>              report progress every <n> items read
 -minimal            extract only the essential information from the protos (may save memory)
 -tfdata             data is TFDataRecord serialized protos
 -sort               sort the output by prevalence, n: value in textproto
 -v                  verbose output
```

### -p <support>
Impose a support requirement for output. If the sum of all values is less
than <support> the result will not be written.

### -nosmi
The input is textproto form, and does **not** contain a leading smiles string.

### -maxat <n>
Discard any input record with more than <n> atoms (its `nat` value). The number of
records discarded is reported in the summary written with `-v`. Records are discarded before aggregation,
so they do not contribute to `n` values.

### -r <n>
Report progress every <n> items processed. This can be a long running task and
knowing how it is progressing can be helpful.

### -minimal
The default mode is to store the protos in memory. With this option, only the minimal
amount of data is extracted from the protos. This can help with memory consumption.

Two output differences result from this mode. The `iso: ATT` field is not written,
and the fields are written in the order `smi`, `par`, `n`, `nat`. The default output
has `nat` before `n`, for example
```
iso: ATT smi: "O[1CH]=O" par: "CHEMBL1213530" nat: 3 n: 150
```
whereas `-minimal` writes
```
 smi: "O[1CH]=O" par: "CHEMBL1213530" n: 150 nat: 3
```
(note the leading space). `-minimal` cannot be combined with `-sort`; the tool
reports an error and does not run.

### -sort
Write the aggregated records in decreasing order of `n`. Records with the same `n`
are written with fewer atoms (`nat`) first. Without `-sort` the records are written
in no particular order. `-sort` is not available with `-minimal`.

### -tfdata
The input data is TFDataRecord serialized protos. The output is always textproto form.
