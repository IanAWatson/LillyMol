#!/usr/bin/env bash
# Rebuild only the Julia interface. First run BUILD_JULIA=1 build_third_party.sh.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd -P)
repo_home=$(cd "${here}/../.." && pwd -P)
julia_command=${JULIA:-julia}
export LILLYMOL_JULIA_PREFIX
LILLYMOL_JULIA_PREFIX=$("${julia_command}" --startup-file=no -e \
  'VERSION >= v"1.10" || error("Julia >= 1.10 required"); print(dirname(Sys.BINDIR))')
julia_executable="${LILLYMOL_JULIA_PREFIX}/bin/julia"
export LILLYMOL_CXXWRAP_PREFIX="${repo_home}/third_party"
if [[ ! -f "${LILLYMOL_CXXWRAP_PREFIX}/include/jlcxx/jlcxx.hpp" ]]; then
  echo 'First run BUILD_JULIA=1 bash src/build_third_party.sh from the repository root' >&2
  exit 1
fi
# No changes to ~/.julia or the user's default package environment.
export JULIA_DEPOT_PATH="${here}/.depot"
"${julia_executable}" --startup-file=no --project="${here}" "${here}/setup.jl" "${LILLYMOL_CXXWRAP_PREFIX}"
cd "${here}/.."
bazel_command=${BAZEL:-bazelisk}
# output_user_root.sh emits a single optional Bazel startup argument.
read -r -a bazel_startup <<< "$(./output_user_root.sh)"
build_config=(-c opt)
if [[ ${BUILD_NATIVE:-1} != 0 ]]; then
  build_config+=(--config=native)
fi
"${bazel_command}" "${bazel_startup[@]}" build "${build_config[@]}" "$@" //julia:lillymol_minimal.so
bazel_bin=$("${bazel_command}" "${bazel_startup[@]}" info "${build_config[@]}" "$@" bazel-bin)
mkdir -p "${here}/lib"
install -m 755 "${bazel_bin}/julia/lillymol_minimal.so" "${here}/lib/lillymol_minimal.so"
"${julia_executable}" --startup-file=no -e \
  'print(VERSION.major, ".", VERSION.minor)' > "${here}/lib/julia.version"
"${julia_executable}" --startup-file=no --project="${here}" "${here}/test/runtests.jl"
