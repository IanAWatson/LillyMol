# Common Infrastructure for Developers

This is the developer-facing counterpart to [CommonTasks.md](CommonTasks.md)
(which covers command-line usage). It lists internal library primitives that
are easy to miss and easy to accidentally reimplement, each as a short
pointer to where the real thing lives - not a tutorial. Search the indicated
file(s) and their tests before writing new infrastructure in the same area.
This list grows as gaps are found; add to it rather than letting the
knowledge live only in a chat transcript.

## CSV fields

`Foundational/iwstring/csv.h` provides `iwstring::CsvCursor` for scanning one
field at a time without allocating field storage. `Next(std::string_view&)`
returns false at end or on error; inspect `status()` for the `CsvParseResult`.
Callers can stop after the columns they need. Unvisited trailing columns are not
validated. `ParseCsvRecord` scans and validates the whole record and collects
`std::vector<std::string_view>` fields; errors clear that vector.

Both APIs exclude surrounding quotes from field views and leave doubled quotes
escaped. **The source record must remain alive and unchanged while any view or
cursor is used.** `AppendDecodedCsvField` appends a validated field's decoded
contents into an `IWString`, replacing doubled quotes. Only decode fields that
are actually needed. For example:

```cpp
iwstring::CsvCursor cursor(record, ',');
std::string_view field;
IWString selected;
for (int column = 0; cursor.Next(field); ++column) {
  if (column == desired_column) {
    iwstring::AppendDecodedCsvField(field, selected);
    break;
  }
}
if (cursor.status() != iwstring::CsvParseResult::kSuccess) {
  // Report iwstring::CsvParseError(cursor.status()).
}
```

The parser handles quoted separators, doubled quotes, empty fields and a trailing
CR. Whitespace is data, and quotes must enclose the whole field.
`AppendCsvField` performs output escaping; delimiters and record terminators are
supplied by the caller.

Both APIs consume one complete logical record, without reading a stream. They
can scan embedded newlines inside quoted fields when supplied with a complete
record. Line-oriented callers should reject `kUnclosedQuote` with a clear
message, or assemble records if multiline input is required.
`Molecule_Lib/csv.cc` rejects multiline fields encountered before it has the
required columns. A blank string has one empty field; callers decide whether to
skip blank records. UTF-8 BOM removal is a caller responsibility at the beginning
of a file. See `Foundational/iwstring/csv_test.cc` for examples. The cursor and record APIs are also used by
`tcount`, `iwcut`, `average`, and `unique_rows` in `src/Utilities/General`. The older
`TokeniseWithQuotes` supplies token boundaries but does not unescape CSV.

## Hash-based containers keyed by `IWString`

`IWString` is directly usable as a hash key - no need to convert to
`std::string` first.

- `absl::flat_hash_map`/`flat_hash_set`: include
  `Foundational/iwstring/absl_hash.h` (defines `AbslHashValue` for
  `IWString`). Real example: `absl::flat_hash_map<IWString, ...>` in
  `Molecule_Tools/dicer_mcs.cc`.
- `std::unordered_map`/`unordered_set`: `Foundational/iwstring/iw_stl_hash_map.h`
  and `iw_stl_hash_set.h` provide `IW_STL_Hash_Map<IWString, V>` /
  `IW_STL_Hash_Set<IWString>` with the hash already wired up. Real example:
  `Molecule_Tools/unique_molecules.cc`.

## Atom typing

`Molecule_Lib/atom_typing.h`/`.cc`, class `Atom_Typing_Specification` - a
mature, widely-used system for assigning each atom a `uint32_t` type,
exposed on the command line as `-P` (e.g. `-P UST:ACHPY`) in dozens of
tools. Build with `.build(const_IWSubstring&)`, then fill a type array with
`.assign_atom_types(Molecule&, T*)`. Named built-in schemes (`bs`, `complex`,
`nox`, `pp`, `sb`, `sf`, `tt`, ...) and the compositional `UST:` letter-code
system (atomic number, hcount, pi electrons, aromaticity, ring membership,
formal charge, ...) are documented in `docs/Molecule_Lib/atom_typing.md`.
External, SMARTS-query-driven typing is also supported (`-P EXT:<file>`,
`atom_type_ext.proto`). See `Molecule_Tools/atomic_distance_fingerprint.cc`
for a complete, simple usage example (per-atom typing feeding a distance
calculation - structurally similar to most tools that need atom classes for
a 3D or graph computation).

## 3D coordinates, alignment, and superposition

- Per-atom 3D coordinates: `Molecule::x(atom_number_t)`, `y(...)`, `z(...)`
  (read), `setxyz(...)` (write); `Molecule_Lib/coordinates.h`'s `Coordinates`
  class for a 3-vector with `.x()/.y()/.z()`.
- `Molecule_Tools/align_molecule.cc` - aligns a molecule into a frame defined
  by 3 substructure-matched atoms (one at the origin, one along a fixed
  axis, one toward a second axis). This is the tool of record for "anchor a
  reagent/molecule by a reactive-group query" - do not reimplement the
  alignment math; call this tool and read its already-aligned output.
- `Molecule_Lib/kabsch.hpp`/`.cpp` (Eigen-based) and `Molecule_Lib/u3b.h` -
  least-squares best-fit rigid-body rotation given **known point
  correspondences** (minimize RMS between two matched point sets). Used by
  `Molecule_Tools/superimpose_by_matched_atoms.cc`. Note this solves a
  different problem than shape-overlap scoring between two independently-
  positioned, non-corresponding atom sets - check which one a task actually
  needs before reaching for either.
- `Molecule_Tools/shape_overlap_lib.h`/`.cc` - plain pairwise atom-atom
  Gaussian shape-overlap scoring (a ROCS-style similarity approximation),
  independent of any `Molecule`/alignment code - reusable for any two
  already-positioned point sets.

## Storing similarity/distance results

`Utilities/GFP_Tools/nearneighbours.proto` (package `nnbr`) - generic
`NearNeighbours { name, nbr { id, dist } }` records, textproto or binary.
Not specific to 2D fingerprint distances - already reused for an unrelated
3D-overlap tool (`Utilities/General/grid_overlap.cc`) and for 3D
shape-overlap results (`Molecule_Tools/reagent_shape_similarity.cc`). Prefer
this over inventing a new result format when the result is fundamentally
"for each of N things, a ranked/scored list of other things." Single-line
textproto output pattern: `google::protobuf::TextFormat::Printer` with
`SetSingleLineMode(true)`, then `PrintToString`.

## GFP / nearest-neighbour / clustering tools

`src/Utilities/GFP_Tools/` and `bin/<platform>/gfp_*` - `gfp_nearneighbours`
(query-against-haystack NN search), `gfp_leader` (sphere-exclusion
clustering), `gfp_spread` (max-dissimilarity/diverse selection),
`gfp_distance_matrix`/`gfp_pairwise_distances`. All consume the plain-text
GFP format (produced by `gfp_make`) or (for the newer `_tbb` variants) the
binary `nnbr::NearNeighbours` proto. See `docs/GFP/*.md`, one page per tool.
Worth checking before writing new clustering/NN logic on top of a custom
distance - some of these tools may generalize to a non-fingerprint distance
source with little or no modification.
