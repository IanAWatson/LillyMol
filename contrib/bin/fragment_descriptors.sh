#!/usr/bin/env bash
# Query-count descriptors using the distributed LillyMol fragment catalog.

usage() {
  cat <<'HELP'
Usage: fragment_descriptors.sh [tsubstructure options] input...

Write a descriptor table using data/queries/fragment_descriptors/queries.smt.
Defaults: -g all -u -M nokekule -a
  -g all       apply LillyMol chemical standardization
  -u           count unique embeddings
  -M nokekule  match aromatic bonds only as aromatic bonds
  -a           write one named count column per query

Examples:
  fragment_descriptors.sh molecules.smi > fragments.w
  fragment_descriptors.sh -l -i sdf molecules.sdf > fragments.w
  cat molecules.smi | fragment_descriptors.sh - > fragments.w

Other options and input filenames are passed unchanged to tsubstructure.
Additional -s or -q options add queries to the distributed set.
LILLYMOL_HOME is inferred from this script's location when not set.
HELP
}

if [[ $# -eq 0 ]]; then
  usage >&2
  exit 1
fi
if [[ $# -eq 1 && ( $1 == --help || $1 == -h ) ]]; then
  usage
  exit 0
fi

if [[ -z ${LILLYMOL_HOME:-} ]]; then
  script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P) || exit 1
  LILLYMOL_HOME=$(cd -- "${script_dir}/../.." && pwd -P) || exit 1
  export LILLYMOL_HOME
fi

query_file="${LILLYMOL_HOME}/data/queries/fragment_descriptors/queries.smt"
executable="${LILLYMOL_HOME}/bin/$(uname)/tsubstructure"
if [[ ! -r ${query_file} ]]; then
  echo "fragment_descriptors.sh: cannot read query file '${query_file}'" >&2
  exit 1
fi
if [[ ! -x ${executable} ]]; then
  echo "fragment_descriptors.sh: cannot execute '${executable}'; check LILLYMOL_HOME and the installation" >&2
  exit 1
fi

exec "${executable}" -g all -u -M nokekule -a -q "S:${query_file}" "$@"
