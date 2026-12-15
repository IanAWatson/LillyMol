# Building LillyMol

Most users can follow the quick start and use `make`. The development sections
are for people changing C++ code or running Bazel repeatedly.

## Table of Contents

- [Quick Start (Ubuntu)](#quick-start-ubuntu)
- [System Requirements](#system-requirements)
  - [macOS](#macos)
  - [Python](#python)
  - [Ruby](#ruby)
- [Minimal Builds](#minimal-builds)
- [Detailed Instructions](#detailed-instructions)
  - [C++ Dependencies](#c-dependencies)
- [Build](#build)
- [Development builds](#development-builds)
  - [Configuring for Bazel](#configuring-for-bazel)
  - [Build metadata and repeated compilation](#build-metadata-and-repeated-compilation)
- [Bazel cache location and recovery](#bazel-cache-location-and-recovery)
  - [Automatic cache selection](#automatic-cache-selection)
  - [Inside Lilly: scratch cleanup can damage the cache](#inside-lilly-scratch-cleanup-can-damage-the-cache)
  - [After an OS or compiler upgrade](#after-an-os-or-compiler-upgrade)
- [Building with Clang on Linux](#building-with-clang-on-linux)
- [Troubleshooting](#troubleshooting)
  - [Bazel](#bazel)
  - [Protocol Buffers](#protocol-buffers)
  - [cmake](#cmake)

## Quick Start (Ubuntu)

```bash
sudo apt install git gcc-12 g++-12 wget unzip xz-utils zlib1g-dev npm
sudo npm install -g @bazel/bazelisk

git clone https://github.com/EliLillyCo/LillyMol
cd LillyMol

make
```
LillyMol compiles with versions of gcc up to and including version 15.2.

A successful build should result in executables appearing in `LillyMol/bin/Linux`.

A typical build may take 15 minutes, more if optional functionality is enabled.
The first build may take longer because Bazel downloads and compiles several
third-party dependencies.
A full build with third-party dependencies may require 5-10GB of free disk space.

The build scripts select the Bazel cache automatically. Most users do not need
to configure Bazel or edit the scripts. See
[Bazel cache location and recovery](#bazel-cache-location-and-recovery) to choose
a particular local directory.

> **Inside Lilly:** the available local scratch storage is periodically cleaned.
> This can leave a partially deleted Bazel cache and cause misleading build
> failures. There is currently no reliable storage workaround. Start with a fresh
> cache before investigating the build itself; see
> [the Lilly scratch warning and recovery instructions](#inside-lilly-scratch-cleanup-can-damage-the-cache).

The following platforms are supported

| Platform | Status | Notes |
|---|---|---|
| Ubuntu 24+ | Fully supported | Primary development platform |
| RHEL/Rocky 8+ | Fully supported | Internal development platform |
| macOS | Experimental | First successful builds Sep 2025 |
| Windows | Unsupported | WSL may work |

In addition LillyMol can build in [Docker](/Dockerfile).

## System Requirements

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

After an OS or compiler upgrade, unexpected build failures may be resolved by
purging the existing cache. See
[After an OS or compiler upgrade](#after-an-os-or-compiler-upgrade) for the command
that uses the same cache as the build scripts.

## macOS
LillyMol runs under [macOS](docs/macOS.md).

### Python
If you build LillyMol with 'make all' or by setting shell variable BUILD_PYTHON,
python bindings will be built. See [python](docs/python/Build.md).

### Ruby
Many scripts in the contrib directory are written in ruby. When protocol
buffers are involved there may be extra complications. See [ruby](docs/ruby/Build.md).

## Minimal Builds

The default `make` builds the standard command-line tools; optional components
such as Python bindings and BerkeleyDB tools are not included unless requested.
For a smaller build, use one of these targets:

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

## Detailed Instructions

For normal use, run `make` from the repository root. Inside Lilly, use the private
repository if required by your environment:

```bash
# Inside Lilly, if using the private repository:
git clone https://github.com/EliLillyCo/LillyMolPrivate
cd LillyMolPrivate
make
```

Build outputs remain in the checkout: executables in `bin/$(uname)` and shared
libraries in `lib`. There is no separate installation prefix.

| Command | Builds |
| --- | --- |
| `make` | Standard command-line tools, without Python bindings or BerkeleyDB tools by default |
| `make advance` | Standard tools plus BerkeleyDB and Python bindings |
| `make all` | Broad optional build, including Vendor, Go, XGBoost and depiction targets; some require additional resources |
| `make library` / `make tools TOOLS="..."` | Selected components; see [Minimal Builds](#minimal-builds) |
| `make wheel PYTHON=/path/to/python` | Python wheel; see [Python build instructions](docs/python/Build.md) |

The [Makefile](Makefile) invokes [src/build_linux.sh](src/build_linux.sh) for most
builds, with variables selecting optional features. To limit build parallelism,
set `THREADS` rather than editing the script:

```bash
THREADS=8 make
```

Otherwise the scripts choose a thread count using
[compute_build_threads.sh](src/compute_build_threads.sh). Direct Bazel builds and
cache recovery are described below for developers.

### C++ Dependencies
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

## Build

For a normal full build, [build_linux.sh](src/build_linux.sh) orchestrates the
requested third-party dependencies, Bazel compilation and installation. `make`
runs it for you. Depending on the selected features, it:

1. builds required third-party dependencies and Bazel-managed dependencies;
2. runs the C++ unit tests and builds the selected executables;
3. installs executables in `bin/$(uname)`;
4. uncompresses/installs runtime resources;
5. builds and tests Python bindings, and stages their shared libraries and
   compiled Python protos in `lib`, **if Python was requested**.

Python library staging uses
[copy_shared_libraries.sh](src/copy_shared_libraries.sh). Reduced builds such as
`make library`, `make tools` and `make wheel` perform only their relevant steps.

## Development builds

For repeated edits, build the affected target directly rather than rebuilding
and installing every tool. Run manual Bazel commands from `src`, using the same
cache-selection helper as the build scripts:

```bash
cd src
bazelisk $(./output_user_root.sh) build -c opt --config=native \
  //Molecule_Tools:fileconv
bazelisk $(./output_user_root.sh) test -c opt --config=native \
  //Molecule_Lib:element_test --test_output=errors
```

Direct builds put executables under `src/bazel-bin`, for example
`src/bazel-bin/Molecule_Tools/fileconv`; they do not copy them into `bin/$(uname)`.
Use that binary explicitly for testing, or use `make tools TOOLS="fileconv"` to
build and install it.

Use `-c opt` for executable regression tests: their expected outputs were generated
with optimised builds, and other modes can differ in the last printed digit.
`--config=native` is appropriate for binaries used on the build machine; omit it
when portability across CPU generations is needed. Add `--jobs=8` after `build`
or `test` to limit a manual build's parallelism.

Inside Lilly, read the [scratch-cleanup warning](#inside-lilly-scratch-cleanup-can-damage-the-cache)
before investigating unexpected Bazel failures.

### Configuring for Bazel
Within the src directory, the file `MODULE.bazel` configures the build environment
for `Bazel`. If you are building python bindings, see [BUILD](docs/python/Build.md),
[MODULE.bazel](src/MODULE.bazel) and
[.bazelrc](src/.bazelrc) for information about configuring different versions of python.

### Build metadata and repeated compilation

The full build script supplies `GIT_HASH` and `TODAY` compiler definitions so
executables can report their source revision and build date. They are useful for
installed/release builds. Changing either definition changes compilation options
and can trigger recompilation across many targets; the date changes each day.

For incremental development, the focused commands above omit these definitions.
Keep compilation options and the cache location consistent between repeated
builds when possible. Switching between full-script builds and manual commands
with different options can also cause recompilation, even with the same cache.

## Bazel cache location and recovery

Bazel needs local disk storage for its cache; NFS can be slow or fail entirely.
The [output_user_root.sh](src/output_user_root.sh) helper is the single place that
selects the location. `make` uses it through the build scripts. There is no need
to edit `build_linux.sh` to change the cache directory.

### Automatic cache selection

The helper checks these choices in order:

1. If `OUTPUT_USER_ROOT` is set, use that directory.
2. On a Lilly host with `/node/scratch`, use `/node/scratch/${USER}/bazel`.
3. If `/projects` exists and is writable, use `/projects/${USER}/bazel`.
4. On Linux, if HOME is on NFS, use `/tmp/bazel_${USER}` and print a warning.
5. Otherwise leave Bazel's default location unchanged.

To select another local directory, set the variable before invoking `make`:

```bash
export OUTPUT_USER_ROOT=/path/on/local/disk/lillymol-bazel
make
```

For manual commands from `src`, use
`bazelisk $(./output_user_root.sh) build ...`, as in the development examples.
The helper prints `--output_user_root=<directory>`, or nothing if the default is
appropriate. This is a Bazel **startup option**, so it must precede `build`,
`test` or `clean`. Bazel itself does not interpret `OUTPUT_USER_ROOT`; the helper
translates that shell variable into the option.

### Inside Lilly: scratch cleanup can damage the cache

> **Important for developers and coding agents:** local scratch inside Lilly is
> periodically cleaned by infrastructure. This can remove part of Bazel's cache
> while leaving other parts behind. The resulting errors can look like build,
> dependency, sandbox or filesystem bugs. **Do not spend time trying to repair or
> debug the partially deleted cache. Switch to a fresh cache first.** There is
> currently no known reliable local-storage location that avoids this problem.

The automatic scratch location is therefore a convenience, not a guarantee that
the cache will remain intact. A dated directory is a practical convention for
Lilly development sessions:

```bash
# From the repository root, before the day's builds:
export OUTPUT_USER_ROOT="/node/scratch/${USER}/bazel-$(date +%Y-%m-%d)"
make
```

If that directory has already been affected, choose a new timestamped directory
and restart the build:

```bash
export OUTPUT_USER_ROOT="/node/scratch/${USER}/bazel-$(date +%Y%m%d-%H%M%S)"
make
```

Use the same exported value for all builds/tests in that session, including
manual commands through the helper. Changing it starts a separate cache and
requires rebuilding. A dated directory avoids reusing an already damaged cache;
it cannot prevent cleanup during a build. Recreate the build in another fresh
location if cleanup happens again. NFS is not a suitable alternative.

On systems with persistent local storage, retain a stable cache for incremental
builds; daily rotation is a workaround for the Lilly scratch policy. Old dated
caches may remain until infrastructure removes them, so account for their disk
usage.

### After an OS or compiler upgrade

An existing cache can cause build failures after an OS or compiler upgrade. A
cache purge is a reasonable first recovery step, rather than spending time
investigating stale build state. A recent Ubuntu upgrade was resolved this way;
fresh C++ compilation on the maintainer's development machine takes only a few
minutes. Initial dependency downloads and larger optional builds can take longer.

From the repository root, purge the current workspace's Bazel build state using
the same cache selection as the build:

```bash
cd src
bazelisk $(./output_user_root.sh) clean --expunge
cd ..
make
```

This removes cached build outputs, not the source checkout. If the cache is too
damaged for the clean command to work, choose a fresh `OUTPUT_USER_ROOT` directory
as above. If the failure persists with a fresh cache, then investigate compiler,
dependency or source changes.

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

For missing-cache/sandbox files, scratch-storage cleanup, or failures after an
OS/compiler upgrade, first follow
[Bazel cache location and recovery](#bazel-cache-location-and-recovery). In
particular, Lilly scratch cleanup can damage an otherwise working cache; a fresh
cache is the first recovery step, not an attempt to patch Bazel or dependencies.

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
