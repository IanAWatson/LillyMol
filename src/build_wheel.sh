#!/usr/bin/env bash
# Build only Python targets, stage their runtime dependencies, then package a wheel.
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
repo_home=$(cd "${here}/.." && pwd)
python=${PYTHON:-python3}

if ! command -v "${python}" >/dev/null 2>&1 ; then
  echo "Python interpreter not found: ${python}" >&2
  exit 1
fi
if "${python}" -c 'import build' >/dev/null 2>&1 ; then
  frontend=build
elif command -v uv >/dev/null 2>&1 ; then
  frontend=uv
else
  echo "Install the build frontend: uv pip install --python ${python} build" >&2
  echo "or: ${python} -m pip install build" >&2
  exit 1
fi

export PYTHON="${python}"
export BUILD_PYTHON_VERSION
BUILD_PYTHON_VERSION=$("${python}" -c 'import sys; print(f"{sys.version_info.major}.{sys.version_info.minor}")')
# Wheels require hardware popcount, but not every feature of the build CPU.
# Native tuning remains an explicit opt-in.
export BUILD_NATIVE=${BUILD_NATIVE:-0}
export BUILD_HARDWARE_POPCOUNT=1
# CLI-only optional dependencies are not part of a Python wheel.
unset BUILD_XGBOOST BUILD_NLOPT BUILD_LIGHTGBM BUILD_VENDOR BUILD_GO BUILD_LIBRARY_ONLY
export PYTHON_ONLY=1
export REPO_HOME="${repo_home}"

# Isolate staging from lib/, which may contain binaries from earlier Python/BDB
# builds. copy_shared_libraries.sh and the wheel dependency collector use this.
work=$(mktemp -d "${TMPDIR:-/tmp}/lillymol-wheel.XXXXXX")
trap 'rm -rf "${work}"' EXIT
export PYTHON_LIB_DIR="${work}/lib"
export LILLYMOL_LIB_DIR="${PYTHON_LIB_DIR}"

cd "${here}"
./build_linux.sh
cd "${repo_home}/python"
./scripts/stage_wheel_files.sh

# Refuse to tag a wheel for an interpreter different from its native extensions.
actual=$("${python}" -c 'import sysconfig; print(sysconfig.get_config_var("SOABI"))')
expected=$(cat prebuilt/lillymol.so.soabi)
if [[ "${actual}" != "${expected}" ]] ; then
  echo "Python ABI mismatch: ${python} is ${actual}, extensions are ${expected}" >&2
  exit 1
fi
if [[ "${frontend}" == build ]] ; then
  "${python}" -m build --wheel
else
  uv build --wheel --python "${python}"
fi
