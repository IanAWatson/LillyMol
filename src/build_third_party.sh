#!/usr/bin/env bash

# Build the third party dependencies that LillyMol needs.
#
# Normally called from build_linux.sh (or `make third_party` / `make library`).
# Each dependency is opt-in:
#   BUILD_BDB        BerkeleyDB, needed by BerkeleyDB and Molecule_Tools_Bdb.
#   BUILD_INCHI, BUILD_XGBOOST, BUILD_NLOPT, BUILD_LIGHTGBM,
#   BUILD_JULIA      libcxxwrap-julia for the optional Julia bindings.
#                    JULIA selects the Julia executable (default: julia).
#   BUILD_SCHRODINGER_2D
#                    as described in build_linux.sh.
# Molecule_Lib itself needs none of these unless BUILD_INCHI is set.

# check if REPO_HOME is set from Makefile
# if directly calling this script, set it
if [[ ! -v REPO_HOME ]] ; then
    REPO_HOME=$(dirname $(dirname  "$(realpath "$0")"))
fi
here=$(cd "$(dirname "$0")" && pwd -P)

echo "REPO_HOME is: $REPO_HOME"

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
    THREADS=$("${here}/compute_build_threads.sh")
fi

echo "Using THREADS=${THREADS}"

# We expect to be invoked from either the top level directory of
# the repo, or src. We want third party to be at the same level
# as src.
third_party=$REPO_HOME/third_party
echo "third_party in ${third_party}"

if [[ ! -d "${third_party}" ]] ; then
  mkdir -p "${third_party}"
fi

# Shared library components for python go here.
lib=$REPO_HOME/lib
echo "lib in ${lib}"

if [[ ! -d "${lib}" ]] ; then
  mkdir -p "${lib}"
fi

# The general stragegy here is that if the source directory does not exist, fetch it.
# Then, if some artifact of the build/install is absent, go into that directory, and re/build,
# and re/install.
pushd $third_party

if [[ ! -d ${third_party}/bin ]] ; then
  mkdir -p ${third_party}/bin
fi

# If we clone the repo we must build it, even if the
# file being checked is still present.
declare -i must_build

# Planarity support proved problematic in many ways. Originally made part of
# iwdescr and molecule_filter, but it does not really perceive the kinds of
# things we think of as non-planar. Not worth the complexity.

#if [[ ! -d 'dragonbox' ]] ; then
#  git clone https://github.com/jk-jeon/dragonbox
#  # We fix a specific version because third_party/BUILD.bazel needs the full path
#  # of the inlcude directory.
#  # We could do something clever with links...
#  (cd dragonbox && git -c advice.detachedHead=false checkout 1.1.3)
#  (cd dragonbox && mkdir build)
#  (cd dragonbox/build && cmake -DCMAKE_INSTALL_PREFIX=${third_party} ..)
#  (cd dragonbox/build && make install)
#fi

# You should examine the BerkeleyDB license terms, it is not necessarily free.
if [[ -v BUILD_BDB ]] ; then
    must_build=0
    bdb_version='18.1.40'
    tarfile="db-${bdb_version}.tar.gz"
    if [[ ! -s "${tarfile}" ]] ; then
        wget http://download.oracle.com/berkeley-db/${tarfile}
        tar zxf ${tarfile}
        must_build=1
    fi
    if [[ $(uname) == "Linux" ]] ; then
      suffix='so'
    elif [[ $(uname) == "Darwin" ]] ; then
      suffix='dylib'
    fi
    if [[ ${must_build} -eq 1 || ! -s "${third_party}/BDB/include/db.h" ]] ; then
        (cd "db-${bdb_version}/build_unix" && make realclean)
        (cd "db-${bdb_version}/build_unix" && ../dist/configure --prefix=${third_party}/BDB --enable-cxx --enable-shared=yes --with-repmgr-ssl=no)
        (cd "db-${bdb_version}/build_unix" && make -j ${THREADS})
        # fails on some items not installed, but installs what we need.
        (cd "db-${bdb_version}/build_unix" && make -j ${THREADS} install)

        echo ""
        echo "Ignore error messages from BerkeleyDB install, it is for components we do not use"
        # Copy shared libraries to our lib folder so python bindings work.
        (cp BDB/lib/lib*.${suffix} ${lib}) || echo "Did not copy BerkeleyDB shared libraries"
    fi
fi

if [[ -v BUILD_XGBOOST ]] ; then
  if [[ ! -d 'xgboost' ]] ; then
    git clone --recursive https://github.com/dmlc/xgboost
    mkdir xgboost/build
    (cd xgboost/build && cmake -DCMAKE_INSTALL_PREFIX=${third_party} -DCMAKE_INSTALL_LIBDIR=${third_party}/lib ..)
    (cd xgboost/build && make -j${THREADS})
    (cd xgboost/build && make install)
  fi
fi

if [[ -v BUILD_INCHI ]] ; then
  if [[ ! -d 'InChI' ]] ; then
    git clone https://github.com/IUPAC-InChI/InChI || exit 1
  fi
  # Reconfigure existing checkouts too, including those previously built shared.
  # The separate build directory leaves any old upstream build untouched.
  cmake -S "${third_party}/inchi_static" -B "${third_party}/InChI/build-static" \
    -DCMAKE_BUILD_TYPE=Release || exit 1
  cmake --build "${third_party}/InChI/build-static" --target inchi_static \
    --parallel "${THREADS}" || exit 1
  # Bazel links the archive directly; there is no runtime library to install.
  BUILD_INCHI=1
fi

if [[ -v BUILD_NLOPT ]] ; then
  git clone https://github.com/stevengj/nlopt/
  (cd nlopt && mkdir build)
  (cd nlopt/build && cmake -DBUILD_SHARED_LIBS=NO -DCMAKE_INSTALL_PREFIX=${REPO_HOME}/third_party)
  (cd nlopt/build && make -j ${THREADS})
  (cd nlopt/build && make install)
  BUILD_NLOPT=1
fi

if [[ -v BUILD_LIGHTGBM ]] ; then
  git clone --recursive https://github.com/microsoft/LightGBM
  (cd LightGBM && cmake -B build -DBUILD_STATIC_LIB=ON -DCMAKE_INSTALL_PREFIX=${REPO_HOME}/third_party/ -S .)
  (cd LightGBM && cmake --build build -j 4)
  (cd LightGBM && cmake --install build --prefix=${REPO_HOME}/third_party)
  BUILD_LIGHTGBM=1
fi

# Optional 2D coordinate generation support. Build a static library so future
# LillyMol targets can link it without adding a runtime shared-library dependency.
if [[ -v BUILD_SCHRODINGER_2D ]] ; then
  must_build=0
  if [[ ! -d 'coordgenlibs' ]] ; then
    git clone https://github.com/schrodinger/coordgenlibs.git
    must_build=1
  fi
  if [[ ${must_build} -eq 1 || ! -s "${third_party}/lib/libcoordgen.a" ]] ; then
    cmake -S coordgenlibs -B coordgenlibs/build \
      -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_INSTALL_PREFIX=${third_party} \
      -DCMAKE_INSTALL_LIBDIR=lib \
      -DCMAKE_POSITION_INDEPENDENT_CODE=ON \
      -DCOORDGEN_BUILD_EXAMPLE=OFF \
      -DCOORDGEN_BUILD_SHARED_LIBS=OFF \
      -DCOORDGEN_BUILD_TESTS=OFF \
      -DCOORDGEN_RIGOROUS_BUILD=OFF \
      -DCOORDGEN_USE_MAEPARSER=OFF
    cmake --build coordgenlibs/build --parallel ${THREADS}
    cmake --install coordgenlibs/build
  fi
fi

# CxxWrap 0.17.5 supports libcxxwrap-julia 0.14.8 and later 0.14 releases.
# Keep the source version pinned; Julia's CxxWrap package must use a compatible
# libcxxwrap_julia_jll artifact override before loading LillyMol bindings.
if [[ ${BUILD_JULIA:-0} != 0 ]] ; then
  julia_command=${JULIA:-julia}
  # Resolve the actual executable via Julia itself (PATH may contain a launcher).
  if ! julia_executable=$("${julia_command}" --startup-file=no -e \
      'VERSION >= v"1.10" || error("LillyMol Julia bindings require Julia >= 1.10"); print(joinpath(Sys.BINDIR, Base.julia_exename()))'); then
    echo "Cannot run Julia >= 1.10; set JULIA to a working Julia executable" >&2
    exit 1
  fi
  cxxwrap_version=0.14.11
  cxxwrap_source="${third_party}/libcxxwrap-julia-${cxxwrap_version}"
  if [[ ! -d "${cxxwrap_source}" ]] ; then
    git clone --depth 1 --branch "v${cxxwrap_version}" \
      https://github.com/JuliaInterop/libcxxwrap-julia.git \
      "${cxxwrap_source}" || exit 1
  fi
  cmake -S "${cxxwrap_source}" -B "${cxxwrap_source}/build" \
    -DCMAKE_POLICY_VERSION_MINIMUM=3.5 \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX="${third_party}" \
    -DJulia_EXECUTABLE="${julia_executable}" \
    -DJLCXX_BUILD_EXAMPLES=OFF \
    -DJLCXX_BUILD_TESTS=OFF || exit 1
  cmake --build "${cxxwrap_source}/build" --parallel "${THREADS}" || exit 1
  cmake --install "${cxxwrap_source}/build" || exit 1
fi
