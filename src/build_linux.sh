#!/usr/bin/env bash

# check if REPO_HOME is set from Makefile
# if directly calling this script, set it
if [[ ! -v REPO_HOME ]] ; then
    echo "REPO_HOME is not set, initializing..."
    REPO_HOME=$(dirname $(dirname  "$(realpath "$0")"))
fi

echo "REPO_HOME is: $REPO_HOME"

# If bazelisk is available use it, otherwise try bazel, otherwise fail.
if [[ ! -z "$(type -p bazelisk)" ]] ; then
    bazel='bazelisk'
elif [[ ! -z "$(type -p bazel)" ]] ; then
    bazel='bazel'
else
    echo "No bazel/bazelisk, see README.md" && exit 1
fi

# Must be invoked from the src directory /path/to/LillyMol/src
pushd "$REPO_HOME/src"

if [[ ! -s 'MODULE.bazel' ]] ; then
    echo "Must be invoked in the directory with MODULE.bazel" && exit 1
fi

# Homebrew openmp
if [[ $(uname) == 'Darwin' ]] ; then
  grep -q 'homebrew.*openmp' MODULE.bazel
  if [[ $? -ne 0 ]] ; then
    python3 ./add_homebrew_to_module_bazel.py >> MODULE.bazel
  else
    echo "Homebrew openmp already added to MODULE.bazel"
  fi
fi

# Build only the Python bindings and their shared-library dependencies.
# This is intended for container builds that do not need LillyMol executables.
if [[ -v PYTHON_ONLY ]] ; then
  BUILD_PYTHON=1
fi

# BerkeleyDB is opt-in for all builds, including Python-only builds. An explicit
# zero is equivalent to leaving BUILD_BDB unset.
if [[ ${BUILD_BDB:-0} == 0 ]] ; then
  unset BUILD_BDB
fi
if [[ ${BUILD_JULIA:-0} == 0 ]] ; then
  unset BUILD_JULIA
fi
if [[ ${BUILD_SCHRODINGER_2D:-0} == 0 ]] ; then
  unset BUILD_SCHRODINGER_2D
fi

# Create bindir if not already present
bindir=$REPO_HOME/bin/$(uname)
if [[ ! -d ${bindir} ]] ; then
  mkdir -p ${bindir}
fi

# Step 2: build third party dependencies
# Download and built pre-requisites for LillyMol.
# Deliberately no robust error checking.

# Some third party dependencies can be built in parallel, and THREADS is
# also passed to bazel as --jobs. Things will likely go badly if you
# request 12 cores, but are restricted to 1, so size THREADS to the
# machine actually running the build rather than hardcoding it - this
# matters especially for small/constrained CI and container builds.
#
# Allow an external override (eg a container build that wants to be
# conservative) to take precedence.
if [[ ! -v THREADS ]] ; then
    THREADS=$(./compute_build_threads.sh)
fi

echo "Using THREADS=${THREADS}"

# Step 2: third party dependencies, built by build_third_party.sh.
# Pass optional dependency settings to build_third_party.sh.
# Unset variables stay unset.
export REPO_HOME THREADS BUILD_BDB BUILD_XGBOOST BUILD_INCHI
export BUILD_NLOPT BUILD_LIGHTGBM BUILD_SCHRODINGER_2D BUILD_JULIA JULIA
./build_third_party.sh || exit 1

# Step 3: build LillyMol executables
echo "Builds and installs LillyMol executables"
echo ""
echo "First task is to build and run C++ unit tests."

# note that we do not check return codes from any of the invocations.
pushd "$REPO_HOME/src"

declare -i inside_lilly
if [[ $(hostname -d) =~ 'lilly.com' ]] ; then
    inside_lilly=1
else
    inside_lilly=0
fi

# The script returns --output_user_root=<dir> if a suitable
# directory can be found
bazel_options=$(./output_user_root.sh)

build_options="--cxxopt=-DGIT_HASH=\"$(git rev-parse --short --verify HEAD)\" --cxxopt=-DTODAY=\"$(date +%Y-%b-%d)\" --jobs=${THREADS} -c opt"

# Enable partial builds.
build_options="${build_options} -k"

# Compile for the build machine by default. This has historically made LillyMol
# about 5% faster. Set BUILD_NATIVE=0 if the resulting binaries must run across
# multiple CPU generations or otherwise need a generic architecture.
if [[ ! -v BUILD_NATIVE ]] ; then
  BUILD_NATIVE=1
fi

if [[ ${BUILD_NATIVE} -ne 0 ]] ; then
  build_options="${build_options} --config=native"
fi

# A wheel baseline must not fall back to software bit counting. POPCNT is an
# explicit x86 requirement, without enabling AVX or other native CPU features.
# ARM64 provides population count through its baseline SIMD instructions.
if [[ ${BUILD_HARDWARE_POPCOUNT:-0} != 0 ]] ; then
  case "$(uname -m)" in
    x86_64|amd64) build_options="${build_options} --copt=-mpopcnt" ;;
    arm64|aarch64) ;;
    *) echo "Unsupported hardware-popcount baseline: $(uname -m)" >&2; exit 1 ;;
  esac
fi

if [[ -v BUILD_PYTHON_VERSION ]] ; then
  build_options="${build_options} --@rules_python//python/config_settings:python_version=${BUILD_PYTHON_VERSION}"
fi

if [[ -v BUILD_INCHI ]] ; then
  # Note that this config also sets the variable BUILD_INCHI 
  build_options+=' --config=inchi'
fi

# For things not being built, assemble an array of tag filters.
declare -a build_tag_filters

# All BerkeleyDB things are now isolated, so this probably makes no difference.
if [[ ! -v BUILD_BDB ]] ; then
    build_tag_filters+=('-berkeleydb')
fi

# Acknowledge that this is not the best way to handle something like this.
if [[ -v BUILD_INCHI ]] ; then
  build_options="${build_options} --define 'BUILD_INCHI=1'"
fi

if [[ ! -v BUILD_XGBOOST ]] ; then
    build_tag_filters+=('-xgboost')
fi

if [[ ! -v BUILD_NLOPT ]] ; then
    build_tag_filters+=('-nlopt')
fi

if [[ ${inside_lilly} -eq 0 ]] ; then
  build_tag_filters+=('-vendor')
fi

if [[ "${#build_tag_filters[@]}" -gt 0 ]] ; then
  tmp=$(IFS=,;printf '%s' "${build_tag_filters[*]}")
  build_options="${build_options} --build_tag_filters=${tmp}"
fi

echo "build_options ${build_options}"

# Python-only builds do not need CLI/test protos or unrelated executables.
if [[ -v PYTHON_ONLY ]] ; then
    echo "Building Python bindings only"
    python_only_targets=(//nanobind:lillymol //nanobind:lillymol_gfp_server //nanobind:lillymol_soabi)
    if [[ -v BUILD_BDB ]] ; then
        python_only_targets+=(//nanobind:lillymol_bdb)
    fi
    if [[ -v BUILD_SCHRODINGER_2D ]] ; then
        python_only_targets+=(//nanobind:lillymol_depict)
    fi
    # Python protos packaged with the bindings, including their imported protos.
    python_only_targets+=(
        //Molecule_Lib:atom_type_ext_py_proto
        //Molecule_Lib:mol2graph_py_proto
        //Molecule_Lib:pharmacophore_py_proto
        //Molecule_Lib:standardise_py_proto
        //Molecule_Lib:substructure_py_proto
        //Molecule_Lib:reaction_py_proto
        //Molecule_Tools:dicer_fragments_py_proto
        //Molecule_Tools:iwdescr_py_proto
        //Molecule_Tools:xlogp_py_proto
        //Utilities/GFP_Tools:nearneighbours_py_proto
        //Utilities/GFP_Tools:nn_request_py_proto
    )
    ${bazel} ${bazel_options} build ${build_options} "${python_only_targets[@]}" || exit 1
    ./copy_shared_libraries.sh "${PYTHON_LIB_DIR:-$REPO_HOME/lib}" || exit 1
    if [[ -v RUN_PYTHON_TESTS ]] ; then
        python_tests=(//nanobind:lillymol_test //nanobind:gfp_http_server_test)
        if [[ -v BUILD_BDB ]] ; then
            python_tests+=(//nanobind:lillymol_bdb_test)
        fi
        if [[ -v BUILD_SCHRODINGER_2D ]] ; then
            python_tests+=(//nanobind:lillymol_nb_depict_test)
        fi
        ${bazel} ${bazel_options} test ${build_options} "${python_tests[@]}" || exit 1
    fi
    popd
    popd
    exit 0
fi

# Standalone-script and executable-test protos are needed for ordinary builds.
${bazel} ${bazel_options} build ${build_options} //test:generated_protos //lillymol_protos:generated_protos || exit 1
./copy_test_protos.sh || exit 1
./copy_script_protos.sh || exit 1

# Library only: build and test Foundational and Molecule_Lib, which need none of the
# third party dependencies unless BUILD_INCHI is set. BerkeleyDB is built only when
# BUILD_BDB is set. No tools, Vendor or install step. Executables are built separately
# with `make tools TOOLS="..."`, which runs build_tools.sh.
if [[ -v BUILD_LIBRARY_ONLY ]] ; then
    echo "Library only: building and testing Foundational and Molecule_Lib"
    ${bazel} ${bazel_options} build ${build_options} Foundational/...:all Molecule_Lib:all || exit 1
    ${bazel} ${bazel_options} test ${build_options} Foundational/...:all Molecule_Lib:all || exit 1
    if [[ -v BUILD_BDB ]] ; then
        ${bazel} ${bazel_options} build ${build_options} BerkeleyDB:all || exit 1
    fi
    echo "Library build complete. Build the executables you need with: make tools TOOLS=\"...\""
    exit 0
fi

# First task is unit tests

set -x

${bazel} ${bazel_options} test ${build_options} Foundational/...:all

${bazel} ${bazel_options} test ${build_options} Molecule_Lib:all
${bazel} ${bazel_options} test ${build_options} Molecule_Tools:all

# Depiction links the coordgen library, which is only built above when asked for.
if [[ -v BUILD_SCHRODINGER_2D ]] ; then
    ${bazel} ${bazel_options} test ${build_options} Depict:all
fi

${bazel} ${bazel_options} test ${build_options} Utilities/...:all

# Currently no tests in these.
if [[ -v BUILD_BDB ]] ; then
    # ${bazel} ${bazel_options} test ${build_options} BerkeleyDB:all
    # ${bazel} ${bazel_options} test ${build_options} Molecule_Tools_Bdb:all
    echo ""
fi

# Once the tests run, then executables can be built.

if [[ -v BUILD_INCHI ]] ; then
  tmp_build_options="${build_options} --config=inchi"
  ${bazel} ${bazel_options} build ${tmp_build_options} Molecule_Tools:fileconv
  ${bazel} ${bazel_options} build ${tmp_build_options} Molecule_Tools:unique_molecules
  ${bazel} ${bazel_options} build ${tmp_build_options} Molecule_Tools:common_names
  echo "InChI build of fileconv, unique_molecules and common_names in bazel-bin/Molecule_Tools"
  echo "Copy these files and then rebuild everything else without BUILD_INCHI"
  exit 0
fi

echo "Building tools"
${bazel} ${bazel_options} build ${build_options} Molecule_Tools:all
if [[ -v BUILD_SCHRODINGER_2D ]] ; then
    ${bazel} ${bazel_options} build ${build_options} Depict:all
fi
${bazel} ${bazel_options} build ${build_options} Obsolete:all
${bazel} ${bazel_options} build ${build_options} Obsolete/Descriptor_Similarity:all
${bazel} ${bazel_options} build ${build_options} Foundational/iw_tdt:all
${bazel} ${bazel_options} build ${build_options} Utilities/...:all

# Build the Vendor directory only when explicitly requested or when inside Lilly.
# Executables that link to vendor supplied libraries are tagged with "vendor" and
# those will not be built outside Lilly unless BUILD_VENDOR is set. What will be
# built are pure LillyMol tools that parse the output from Vendor tools.
if [[ ${inside_lilly} -eq 1 || -v BUILD_VENDOR ]] ; then
    echo "Building Vendor target"
    ${bazel} ${bazel_options} build ${build_options} Vendor/...:all
else
  echo "Vendor target not built"
fi

if [[ -v BUILD_BDB ]] ; then
    ${bazel} ${bazel_options} build ${build_options} BerkeleyDB:all
    ${bazel} ${bazel_options} build ${build_options} Molecule_Tools_Bdb:all
fi

if [[ -v BUILD_GO ]] ; then
    ${bazel} ${bazel_options} build ${build_options} go:all
fi

if [[ -v BUILD_XGBOOST ]] ; then
    ${bazel} ${bazel_options} build ${build_options} xgboost:all
fi

# Now install the targets

./install.sh

# uninstall executables not currently being used within Lilly.
if [[ ${inside_lilly} -eq 1 ]] ; then
    ./uninstall.sh
fi

#if [[ -v BUILD_BDB ]] ; then
#    ${bazel} ${bazel_options} run ${build_options} BerkeleyDB:install
#    ${bazel} ${bazel_options} run ${build_options} Molecule_Tools_Bdb:install
#fi

#if [[ -v BUILD_XGBOOST ]] ; then
#    ${bazel} ${bazel_options} run ${build_options} xgboost:install
#fi

# Deal with compressed files and hidden file names
LILLYMOL_HOME=${REPO_HOME} ./uncompress_and_install.sh

# Python if requested, build, install and test.
# Note that PYTHONPATH will need to be adjusted, or copy the shared
# libraries from LillyMol/lib to your default PYTHONPATH.

if [[ -v BUILD_PYTHON ]] ; then
    python_targets=(//nanobind:lillymol //nanobind:lillymol_gfp_server //nanobind:lillymol_soabi)
    if [[ -v BUILD_BDB ]] ; then
        python_targets+=(//nanobind:lillymol_bdb)
    fi
    if [[ -v BUILD_SCHRODINGER_2D ]] ; then
        python_targets+=(//nanobind:lillymol_depict)
    fi
    ${bazel} ${bazel_options} build ${build_options} "${python_targets[@]}"
    ${bazel} ${bazel_options} test ${build_options} --test_tag_filters="${tmp:-}" --test_env=LILLYMOL_HOME=${LILLYMOL_HOME:-$REPO_HOME} //nanobind:all
    if [[ -v BUILD_SCHRODINGER_2D ]] ; then
        ${bazel} ${bazel_options} test ${build_options} //nanobind:lillymol_nb_depict_test
    fi
    ./copy_shared_libraries.sh $REPO_HOME/lib 

    # This is really not needed, the unit tests are run via Bazel.
    ./run_python_unit_tests.sh
fi

# Julia if requested: configure its private environment, build, stage and test.
# Dependency setup was handled by build_third_party.sh above. Special-purpose
# Python-only and library-only builds return before reaching this step.
if [[ -v BUILD_JULIA ]] ; then
    echo "Building Julia bindings"
    BAZEL="${bazel}" BUILD_NATIVE="${BUILD_NATIVE}" \
        ./julia/build_julia.sh --jobs="${THREADS}" || exit 1
fi
