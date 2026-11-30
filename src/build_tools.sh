#!/usr/bin/env bash

# Build selected LillyMol executables and copy them to $REPO_HOME/bin/<platform>.
#
# Usage, from the top level of the repo:
#   make tools TOOLS="tp_first_pass iwdemerit tsubstructure"
# or directly from src:
#   ./build_tools.sh tp_first_pass iwdemerit tsubstructure
#   ./build_tools.sh //Molecule_Tools:jwdip           (full label)
#
# A bare name means //Molecule_Tools:<name>. Bazel builds only what each target needs,
# including the library code it links, so run `make library` first or let this build it.
# If a target needs a third party library that has not been built (f2c for jwdip and
# jwsadb), build it with: BUILD_F2C=1 make third_party

if [[ ! -v REPO_HOME ]] ; then
    REPO_HOME=$(dirname $(dirname  "$(realpath "$0")"))
fi

if [[ $# -eq 0 ]] ; then
    echo "Usage: build_tools.sh NAME [NAME ...]   (or make tools TOOLS=\"NAME ...\")" >&2
    exit 1
fi

# Same bazel selection as build_linux.sh.
if [[ ! -z "$(type -p bazelisk)" ]] ; then
    bazel='bazelisk'
elif [[ ! -z "$(type -p bazel)" ]] ; then
    bazel='bazel'
else
    echo "No bazel/bazelisk, see README.md" >&2
    exit 1
fi

pushd "$REPO_HOME/src" > /dev/null || exit 1

if [[ ! -s 'MODULE.bazel' ]] ; then
    echo "Must be invoked in the directory with MODULE.bazel" >&2
    exit 1
fi

if [[ ! -v THREADS ]] ; then
    THREADS=$(./compute_build_threads.sh)
fi

# Options as in build_linux.sh.
bazel_options=$(./output_user_root.sh)

build_options=(
    "--cxxopt=-DGIT_HASH=\"$(git rev-parse --short --verify HEAD)\""
    "--cxxopt=-DTODAY=\"$(date +%Y-%b-%d)\""
    "--jobs=${THREADS}"
    -c opt
)

if [[ ! -v BUILD_NATIVE ]] ; then
    BUILD_NATIVE=1
fi
if [[ ${BUILD_NATIVE} -ne 0 ]] ; then
    build_options+=(--config=native)
fi

if [[ -v BUILD_INCHI ]] ; then
    build_options+=(--config=inchi --define 'BUILD_INCHI=1')
fi

# Turn names into labels.
labels=()
for name in "$@" ; do
    if [[ "${name}" == *:* ]] ; then
        labels+=("${name}")
    else
        labels+=("//Molecule_Tools:${name}")
    fi
done

echo "Building: ${labels[*]}"
${bazel} ${bazel_options} build "${build_options[@]}" "${labels[@]}" || exit 1

# bazel-bin depends on the configuration (-c opt, --config=native), so ask with the same options.
bazel_bin=$(${bazel} ${bazel_options} info bazel-bin "${build_options[@]}" 2>/dev/null)

destination="${REPO_HOME}/bin/$(uname)"
mkdir -p "${destination}"

for label in "${labels[@]}" ; do
    pkg=${label#//}
    pkg=${pkg%%:*}
    target=${label##*:}
    built="${bazel_bin}/${pkg}/${target}"
    if [[ ! -x "${built}" ]] ; then
        echo "Expected executable not found: ${built}" >&2
        exit 1
    fi
    cp -f "${built}" "${destination}/"
    echo "Installed ${destination}/${target}"
done

popd > /dev/null
