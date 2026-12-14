# Building LillyMol

## Table of Contents

* [Quick Start (Ubuntu)](#quick-start-ubuntu)
* [Minimal Builds](#minimal-builds)
* [System Requirements](#system-requirements)

  * [macOS](#macos)
  * [Python](#python)
  * [Ruby](#ruby)
* [Detailed Instructions](#detailed-instructions)

  * [Configuring for Bazel](#configuring-for-bazel)
  * [C++ Dependencies](#c-dependencies)
* [Build](#build)
* [Troubleshooting](#troubleshooting)

  * [Bazel](#bazel)
  * [Protocol Buffers](#protocol-buffers)
  * [cmake](#cmake)


# Quick Start (Ubuntu)

```bash
sudo apt install git gcc-12 g++-12 wget unzip xz-utils zlib1g-dev npm
sudo npm install -g @bazel/bazelisk

git clone https://github.com/EliLillyCo/LillyMol
cd LillyMol

make
```
A successful build should result in executables appearing in `LillyMol/bin/Linux`.

A typical build may take 15 minutes, more if optional functionality is enabled.
The first build may take longer because Bazel downloads and compiles several
third-party dependencies.
A full build with third-party dependencies may require 5-10GB of free disk space.

> WARNING
> Bazel performs poorly or may fail entirely when its cache is located on NFS.
> If needed, configure `--output_user_root` to use local disk storage. See below

The following platforms are supported

| Platform | Status | Notes |
|---|---|---|
| Ubuntu 24+ | Fully supported | Primary development platform |
| RHEL/Rocky 8+ | Fully supported | Internal development platform |
| macOS | Experimental | First successful builds Sep 2025 |
| Windows | Unsupported | WSL may work |

In addition LillyMol can build in [Docker](/Dockerfile).

## System Requirements.

The primary build system used for LillyMol is [Bazel](https://bazel.build/).
You might also choose to use [Bazelisk](https://github.com/bazelbuild/bazelisk)
which makes keeping Bazel up to date easier. That is strongly encouraged.

Within a GitHub CodeSpace, this worked to install Bazelisk.
```
sudo apt install npm
sudo npm install -g @bazel/bazelisk
```
If you use the module system
```
module load bazelisk
```
If you are NOT building the python bindings, Bazel or Bazelisk is equivalent.

LillyMol requires a recent C++ compiler (GCC 12 or newer for GCC builds).
Linux builds have been tested with GCC 15 and Clang 21 using libstdc++.
See [Building with Clang on Linux](#building-with-clang-on-linux) for compiler
selection; Mac builds already use Clang.

If you use the module system
```
module load gcc12
module load bazelisk
module load git
```
Other system components that are needed

* wget
* unzip
* libz-dev
* xz

If you update your O/S version you will almost certainly need to discard the
bazel cache
```
bazel clean --expunge
```

## macOS
LillyMol runs under [macOS](docs/macOS.md).

### Python
If you build LillyMol with 'make all' or by setting shell variable BUILD_PYTHON,
python bindings will be built. See [python](docs/python/Build.md).

### Ruby
Many scripts in the contrib directory are written in ruby. When protocol
buffers are involved there may be extra complications. See [ruby](docs/ruby/Build.md).

# Minimal Builds

A full `make` builds every tool and every third-party dependency. For most uses you
need only part of that. Two targets build a smaller set:

```
git clone https://github.com/EliLillyCo/LillyMol
cd LillyMol
make library
make tools TOOLS="tp_first_pass iwdemerit tsubstructure"
```

`make library` builds the C++ library, `Foundational` and `Molecule_Lib`, and runs
their tests. It needs no third-party dependencies by default. Add `BUILD_BDB=1` to
also build BerkeleyDB:

```
BUILD_BDB=1 make library
```

`make tools` builds the executables you name and copies them to `bin/$(uname)`.
A bare name means `//Molecule_Tools:<name>`. A full label such as
`//nanobind:tsubstructure` also works. Bazel builds only what those targets need.

`make third_party` builds only the third-party dependencies, using the same
opt-in variables described below. For example, `BUILD_BDB=1 make third_party`
builds BerkeleyDB.

### What each target needs

Targets not listed need nothing beyond the library. The `jwdip` and `jwsadb`
[surface/volume calculations](docs/Molecule_Tools/smolvol.md) and
[u3b alignment](docs/Molecule_Lib/u3b.md) now use native C++.

| Target | Needs beyond the library | Set this |
|---|---|---|
| `Molecule_Lib`, InChI support | InChI | `BUILD_INCHI=1` |
| `Utilities/General`: `interpolate_qualified` | xgboost | `BUILD_XGBOOST=1` |
| `Utilities/GFP_Tools`: `nndata2bdb` | BerkeleyDB (static) | `BUILD_BDB=1` |
| `Molecule_Tools_Bdb`, `BerkeleyDB` | BerkeleyDB (static) | `BUILD_BDB=1` |
| `nanobind`: `lillymol_bdb` | BerkeleyDB (shared) | `BUILD_BDB=1` |
| `nanobind`: `lillymol_depict` | coordgen | `BUILD_SCHRODINGER_2D=1` |

The `nanobind` core targets (`lillymol`, `lillymol_gfp_server`) and `tsubstructure`
need no third-party dependencies. `Foundational` and `Utilities/General` are
otherwise free of them.

Build a Python wheel with `make wheel PYTHON=/path/to/venv/bin/python`.
Add `BUILD_BDB=1` for BerkeleyDB bindings; unset or zero omits them. Wheel builds
use a hardware-popcount CPU baseline, not build-machine-wide native tuning.
See [Python wheel packaging](docs/python/Build.md#wheel-packaging).

The Python bindings are not part of `make library`. Build them with `BUILD_PYTHON=1`,
or with `make advance`. `PYTHON_ONLY=1` in `build_linux.sh` builds only the Python
bindings and their shared-library dependencies.

# Detailed Instructions

If you have Bazelisk and gcc installed, there is a reasonable possibility that
issuing `make` in the top level directory will work (but see note above
about NFS filesystems).

```
# Inside Lilly use the private repo
git clone https://github.com/EliLillyCo/LillyMolPrivate

cd /path/to/LillyMol
make
```
Executables will be in `bin/$(uname)` and libraries in `lib`. More details
below. There is no concept of installation prefix, everything remains
in the repo, although the 'install.sh' script will copy binaries to
${LILLYMOL_HOME}/bin/Linux.

*Note* by default neither Python bindings nor Berkeley DB dependencies
are built. To build them, use
```
make advance
```
(BerkeleyDB and Python bindings) or
```
make all
```
(everything, including Vendor and Go targets).

If you look at [Makefile](Makefile) you will see that most targets invoke
src/build_linux.sh with different shell variables set. The `library` and `tools`
targets are described in [Minimal Builds](#minimal-builds).

### Configuring for Bazel
Within the src directory, the file `MODULE.bazel` configures the build environment
for `Bazel`. If you are building python bindings, see [BUILD](docs/python/Build.md),
[MODULE.bazel](src/MODULE.bazel) and 
[.bazelrc](src/.bazelrc) for information about configuring different versions of python.

### C++ Dependencies.
The preferred way of using third party software is via the Bazel
Module system. Most of the external dependencies needed are handled
via that mechanism. Today that includes

- **absl**: Google's c++ library - we use crc32c and some data structures.
- **benchmark**: Google's c++ benchmarking tool suite.
- **eigen**: matrix operations
- **fmt**: consistent number formatting
- **googletest**: Google's c++ unit tests
- **protobuf**: Google's Protocol Buffers
- **highwayhash**: Google's fast fingerprint hash.
- **onetbb**: Threaded Building Blocks for multi-threading
- **nanobind_bazel**: c++ interface to python.
- **re2**: Google's regular expression library.
- **tomlplusplus**: a TOML library.
- **zlib**: compression
- **zstd**: compression - in development.

The complete listing is in the file [MODULE.bazel](src/MODULE.bazel).

There are several other dependencies which could be installed on the system,
which would considerably simplify the build configuration, but during
development we have frequently encountered machines that either lacked
needed software, or could
not be updated to the versions needed: lack of privileges, compatibility...
Several external dependencies are therefore downloaded and managed explicitly.

These third party dependencies are downloaded and built by the
[build_third_party.sh](src/build_third_party.sh) script. `build_linux.sh` calls it, and
`make third_party` runs it alone. It populates the `third_party` directory (next to src).
Each dependency is built only if its shell variable is set:

- **BerkeleyDb** (`BUILD_BDB`): used for key/value database.
- **xgboost** (`BUILD_XGBOOST`): used for XGBoost models.
- **InChi** (`BUILD_INCHI`): optional InChI bindings.
- **nlopt** (`BUILD_NLOPT`): optional optimisation library.
- **coordgen** (`BUILD_SCHRODINGER_2D`): optional 2d structure depiction.

Note that BerkeleyDB and Python bindings are only built if requested. 
In [Makefile](/Makefile) you will see use of the shell variables
'BUILD_PYTHON' and 'BUILD_BDB' which if set, enables building of
these optional features. These can be set any time.

Several utilities use 'omp' for parallel processing. That is only
supported as a system install.

Running `build_linux.sh` may be a lengthy process. 

# Build
Once third party dependencies are built, the install_linux.sh script will
begin compiling LillyMol with Bazel. The first phase usually involves building
the dependencies specified in MODULE.bazel.

Bazel needs to be able to store its cache on a local disk, *not* NFS. When building
inside Lilly, I have used `--output_user_root=/node/scratch/${USER}` to
use local scratch storage for Bazel's cache. Note that if there is a
recycling policy in place for the cache, you may see unexpected outcomes.
Purge the cache completely to start afresh. Shell variable OUTPUT_USER_ROOT
can also be used to designate the location of bazel's cache - this is
detected by the script `output_user_root.sh` in the src directory. Inside
Lilly, a common operation is
```
export OUTPUT_USER_ROOT=/node/scratch/${USER}/bazel<some number>
bazelisk $(output_user_root.sh) ...
```
where 'some number' is adjusted once per day.


If outside Lilly, the 'build_linux.sh' script will check to
see if your HOME directory is on an NFS mounted file system, and if so, will
specify /tmp for Bazel's cache. This is almost certainly not what you want,
so edit 'build_linux.sh' to specify a local directory for
`--output_user_root`. Again, only needed if you are on an NFS file system.
You can also enter this value in Bazel's configuration file `.bazelrc`.

If you have a custom location where you wish to store the bazel cache
see the script output_user_root.sh which can be used as
```
bazelisk $(./output_user_root.sh) build ...
```
See the script for details.

By default, Bazel will use all cores available on the local machine.
If needed, limit the number of cores with the `--jobs` option inside
'build_linux.sh'

That script also attempts to determine how many cores are available for
building. In most cases, that should be sufficient.

Optionally set shell variables BUILD_BDB, BUILD_XGBOOST and BUILD_PYTHON to enable
building of optional features, or just use `make all`.

Once the Bazel preconditions are set, do the build, test and installs
```
cd src                 # you might already be here
./build_linux.sh       # takes a while
```

The script will

1. run the C++ unit tests,
2. build all executables
3. build the python bindings
4. install executables into the `/path/to/LillyMol/bin/$(uname)` directory
5. copy python related shared libraries to /path/to/LillyMol/lib (if BUILD_PYTHON)
6. copy compiled protocol buffers to required locations
7. run python unit tests (if BUILD_PYTHON)

Step 5 is done via the [copy_shared_libraries.sh](/src/copy_shared_libraries.sh)
script. It also copies some python compiled protos. Adjust as needed.

The script [output_user_root.sh](/src/output_user_root.sh) prints the
`--output_user_root` option appropriate for the current host (empty if the
default is fine), and is what `build_linux.sh` uses. For hand-run Bazel commands
from `src` you can use it directly, for example
`bazelisk $(./output_user_root.sh) build -c opt Molecule_Tools:all`.

For anyone interested in doing their own development, a typical build
inside Lilly might be (change the path for test_env)

```
bazelisk --output_user_root=/node/scratch/${USER}
         build
         --jobs=8
         -c opt
         --config=native
         --cxxopt=-DGIT_HASH=\"$(git rev-parse --short --verify HEAD)\"
         --cxxopt=-DTODAY=\"$(date +%Y-%b-%d)\"
         Molecule_Tools:all     <-  or some other target
```

Most will want to put this in a small shell script, and/or add to .bazelrc where
possible.

When building for release, it is convenient to include the git hash and
the date of the build in the executables. That is not necessary, omit those if not needed.
Note that because the date is included with cxxopt, this _will_ cause a daily
recompile. While this is hardly desirable, the benefits are many.

## Building with Clang on Linux

Use `--config=clang` to select installed `clang`/`clang++` via Bazel's local
compiler detection. No custom CROSSTOOL definitions or compiler-toolchain BUILD
files are needed. To select a particular installed version, override the paths:

```shell
cd src
bazelisk $(./output_user_root.sh) --output_base=/tmp/lillymol-clang-bazel build \
  -c opt --config=native --config=clang \
  --repo_env=CC=/usr/bin/clang-21 \
  --repo_env=CXX=/usr/bin/clang++-21 \
  //Molecule_Tools:fileconv //Molecule_Tools:tsubstructure \
  //Molecule_Tools:dicer //Utilities/GFP_Tools:gfp_leader_standard
```

The separate output base preserves the default GCC build for comparison. Its
first build must compile dependencies again. `--config=native` is appropriate
for local benchmarks; omit it for portable binaries. Keep Linux's libstdc++ for
an initial trial rather than also switching the C++ standard library.

OpenMP tools additionally need an OpenMP development package suitable for the
selected Clang, including `omp.h` and a linkable LLVM runtime. For example,
distributions may provide `libomp-21-dev` for Clang 21. Linux OpenMP targets pass
`-fopenmp` at both compile and link time, allowing GCC to select libgomp and
Clang to select libomp. The Mac/Homebrew handling is unchanged.

If only another compatible LLVM OpenMP installation is available, tell Bazel
about its system include directory and library directory. The local Clang 21
trial used the installed LLVM 18 OpenMP development files with these additional
flags:

```shell
--repo_env=BAZEL_CXXOPTS=-idirafter:/usr/lib/llvm-18/lib/clang/18/include \
--linkopt=-L/usr/lib/llvm-18/lib
```

These paths are examples, not repository defaults. `BAZEL_CXXOPTS` uses colon
separators between arguments. Supplying the directory through compiler
configuration lets Bazel recognize it as a system-header directory; an arbitrary
absolute `-I`/`-isystem` in a target's options can instead fail header validation.
Prefer the matching development package when available. Third-party GCC-specific
warning flags can produce harmless unknown-warning-option messages from Clang.

Compare outputs and run regressions before comparing runtime. Compiler and
OpenMP runtime changes can affect performance and floating-point rounding;
Clang-built binaries are not assumed to produce identical last digits on every
workload. See [the compiler comparison](docs/benchmarks/clang_gcc_2026-12-12.md)
for the tested workloads, results and reproduction instructions.

## Troubleshooting

### Bazel
Bazel is updated regularly. LillyMol attempts to follow the Google philosophy
of "live at head", staying as close as possible to new versions. Bazel
introduces breaking changes which can cause problems for LillyMol. You can
freeze the Bazel version by adding a file '.bazelversion' to the 'LillyMol/src'
directory with the version of Bazel to use.

### Protocol Buffers
While protos are now foundational to LillyMol, they can introduce build
difficulties.

If only C++ tools are built, Bazel usually takes care of compilation of
protocol buffers. It does this by downloading and building the protobuf version specified
in [MODULE.bazel](src/MODULE.bazel). This means that if there is an older
/usr/bin/protoc on the system it will be ignored and not interfere.

If building the python bindings there is the possibility of incompatibilities
between the python version used by Bazel and the installed python protobuf package.
This will show up at run-time.
Experiment with changing the 'protobuf' version specified in [MODULE.bazel](src/MODULE.bazel).
See also [protobuf](https://protobuf.dev/support/version-support/) for more information.

### cmake
The distribution contains `cmake` infrastructure, that is currently
not functional.  We have not been able to make it work,
usually as a result of conflicting protocol buffer versions on the
system (see previous).  Work is ongoing to get cmake working for the public release.

The 'cmake' branch also contains a non-working cmake attempt, this time
guided by ChatGPT. The main problem again seems to be systems with obsolete
protoc system installs and the difficulty of having cmake use an alternate.
