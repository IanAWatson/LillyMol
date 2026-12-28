#!/usr/bin/env bash
# Run scripts or a REPL using the Julia package built in this checkout.
set -euo pipefail
repo_home=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)
package_dir="${repo_home}/src/julia"
julia_command=${JULIA:-julia}
if ! command -v "${julia_command}" >/dev/null 2>&1; then
  echo "Cannot find Julia: ${julia_command}. Set JULIA to a working executable." >&2
  exit 1
fi
for required in lib/lillymol_minimal.so lib/julia.version Manifest.toml .depot/artifacts/Overrides.toml; do
  if [[ ! -s "${package_dir}/${required}" ]]; then
    echo "LillyMol Julia setup is incomplete: missing ${package_dir}/${required}" >&2
    echo "Run ${package_dir}/build_julia.sh first (using the intended JULIA executable)." >&2
    exit 1
  fi
done
export LILLYMOL_HOME="${repo_home}"
export JULIA_DEPOT_PATH="${package_dir}/.depot"
export JULIA_LOAD_PATH="@:@stdlib"
exec "${julia_command}" --startup-file=no --project="${package_dir}" \
  -L "${package_dir}/runtime_check.jl" "$@"
