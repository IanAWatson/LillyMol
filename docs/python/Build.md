# Building LillyMol Python

The public LillyMol Python modules are built from the nanobind bindings. During
local development, build them with Bazel and stage the shared objects into the
repository `lib` directory used by `run_python.sh`.

## Required Python Packages

Use a recent Python 3. Development has been exercised with Python 3.13, and the
bindings are expected to work with other supported Python 3 versions.

```shell
python -m pip install nanobind absl-py protobuf numpy
```

At system level, make sure the Python headers and BLAS development libraries are
installed. Package names vary by distribution; on Debian/Ubuntu systems this is
typically:

```shell
sudo apt install python3-dev libblas-dev
```

`numpy` is needed for the array-returning fingerprint, descriptor, and coordinate
helpers. `protobuf` is needed for proto-backed configuration objects and tests.

## Optional Python Packages

If you use the xgboost QSAR model building tools in LillyMol:

```shell
python -m pip install xgboost scikit-learn matplotlib pandas optuna
```

If you use the molecular property profile tool:

```shell
python -m pip install scipy numpy matplotlib
```

Virtual environments and `uv` both work well. For example:

```shell
uv venv /path/to/lillymol_venv
uv pip install --python /path/to/lillymol_venv/bin/python numpy protobuf
```

## Local Development

From the source checkout:

```shell
cd ${LILLYMOL_HOME}/src
bazel build --config=native -c opt //nanobind:all
./copy_shared_libraries.sh ../lib
```

Then run Python through the top-level wrapper, which sets `PYTHONPATH` and
`LD_LIBRARY_PATH` for the staged extension modules and LillyMol shared libraries:

```shell
${LILLYMOL_HOME}/run_python.sh my_script.py
```

Use `-c opt` for normal testing and timing. Bazel's default `fastbuild` is much
slower and can produce tiny floating point differences from the optimised command
line tools.

### Optional 2D depiction module

The `lillymol_depict` module depends on Schrodinger's coordgen library. Build it
through the normal build script by setting both Python and depiction support:

```shell
BUILD_PYTHON=1 BUILD_SCHRODINGER_2D=1 ./build_linux.sh
```

For an existing coordgen installation in `third_party`, the focused Bazel build
and test are:

```shell
bazel build -c opt //nanobind:lillymol_depict
bazel test -c opt //nanobind:lillymol_nb_depict_test
./copy_shared_libraries.sh ../lib
```

The main `lillymol` extension does not link coordgen and remains available when
depiction support is not built.

## Wheel Packaging

From `${LILLYMOL_HOME}`, use:

```shell
make wheel PYTHON=/path/to/venv/bin/python
make wheel PYTHON=/path/to/venv/bin/python BUILD_BDB=1
```

`PYTHON` defaults to `python3` from PATH. The selected interpreter's version is
passed to Bazel, and its ABI is checked against the built extensions before the
wheel is packaged. The corresponding Python toolchain must be available in
`src/MODULE.bazel`. The packaging frontend is `python -m build`, or `uv build`
when `build` is unavailable and `uv` is installed. Otherwise install a frontend:

```shell
uv pip install --python /path/to/venv/bin/python build
# or: /path/to/venv/bin/python -m pip install build
```

The target builds only Python extension modules, their C++ dependencies and Python
protos. It does not build unrelated CLI programs or their tests. BerkeleyDB is
optional: unset `BUILD_BDB` or use `BUILD_BDB=0` to omit it; `BUILD_BDB=1` builds and
includes `lillymol_bdb`. The same policy applies to `PYTHON_ONLY=1` and ordinary
`BUILD_PYTHON=1` builds; Python no longer forces BDB on or off. `make all` and
`make advance` still explicitly enable BDB. Set `BUILD_SCHRODINGER_2D=1` to also
include the optional depiction module.

### CPU baseline and portability

A wheel is specific to an operating system, CPU architecture and Python ABI.
Within that architecture its default CPU baseline **requires hardware population
count**, since software bit counting would severely degrade fingerprint work.
On x86-64, `make wheel` explicitly uses `-mpopcnt` for C and C++ compilation; it
does not enable AVX2, AVX-512 or every instruction available on the build machine.
On ARM64, the architecture's baseline SIMD population-count support is used,
without x86 compiler flags. CPUs lacking this hardware baseline are unsupported.
Runtime-dispatched specialised fingerprint functions may still use additional
instructions after checking the CPU's capabilities.

Native CPU tuning remains optional:

```shell
make wheel PYTHON=/path/to/venv/bin/python BUILD_NATIVE=1
```

Such a wheel may require additional features of the build machine. It should not
be distributed as a general baseline wheel. The hardware-popcount baseline is
used for normal wheel builds even though `BUILD_NATIVE` defaults to zero there.

### Packaging and staging

Wheels are written to `${LILLYMOL_HOME}/python/dist`. Wheel staging is isolated
from the checkout's `lib` directory and includes only selected modules and their
native dependency closure, avoiding stale BDB binaries. Linux staging requires
`patchelf` and sets `$ORIGIN`; macOS uses `otool` and `install_name_tool` to refer
to neighbouring private libraries. System runtime libraries are not bundled.
The core, GFP server and optional BDB modules share their molecule/protobuf
runtime so they can be imported together without registering descriptors twice.

Linux distribution compatibility is still a separate concern: a locally built
wheel is not automatically a manylinux wheel. Build/repair in an appropriate
environment when distributing across Linux distributions.

For an existing compatible build, the manual packaging route remains available:

```shell
cd ${LILLYMOL_HOME}/src
./copy_shared_libraries.sh ../lib
cd ../python
BUILD_BDB=1 PYTHON=/path/to/venv/bin/python ./scripts/stage_wheel_files.sh
/path/to/venv/bin/python -m build --wheel
```

Pass the same BDB/depiction selection to staging that was used for compilation.
Packaging checks the ABI, and setuptools removes stale native payloads when
switching options. Packaging itself does not compile C++ code. The generated
`python/prebuilt`, `python/build` and `python/dist` directories are build artifacts.

The base wheel includes `lillymol`, `lillymol_gfp_server`, compatibility shims
such as `lillymol_io` and `lillymol_tools`, generated Python protos and necessary
private libraries. See [the wheel README](../../python/README.md).

## Optional Python dynamic attributes

The standard Molecule, Atom and Bond bindings do not enable arbitrary Python
attributes. Nanobind can provide this with
[`nb::dynamic_attr`](https://nanobind.readthedocs.io/en/latest/classes.html#dynamic-attributes),
for example allowing `mol.metadata = {'source': 'library_a'}`.

This is not free when unused. Every Python instance of an enabled class has
additional dictionary-pointer storage (plus possible alignment padding), and
participates in cyclic garbage-collector tracking with additional allocation,
traversal and destruction work. Using attributes also requires dictionary
storage. Exact memory and timing costs depend on the Python/nanobind build;
measure the workload rather than assuming a negligible cost. The underlying
C++ Molecule/Atom/Bond layout is unchanged, and other binding classes are
unaffected unless they also opt in.

For a local build where this tradeoff is acceptable, the Molecule registration
in `src/nanobind/lillymol_nb_molecule.cc` can be changed from:

```cpp
nb::class_<Molecule>(m, "Molecule")
```

to:

```cpp
nb::class_<Molecule>(m, "Molecule", nb::dynamic_attr())
```

A local compile-time opt-in can instead guard that registration:

```cpp
#ifdef LILLYMOL_PYTHON_DYNAMIC_ATTRIBUTES
  nb::class_<Molecule>(m, "Molecule", nb::dynamic_attr())
#else
  nb::class_<Molecule>(m, "Molecule")
#endif
      .def(nb::init<>())
      // Continue with the existing binding declarations.
```

This is a source-customisation example, **not an existing build option**.
After applying it, a Bazel build can define the symbol with
`--copt=-DLILLYMOL_PYTHON_DYNAMIC_ATTRIBUTES`. Rebuild and restage the extension
or rebuild/reinstall its wheel. Applying the change only to Molecule avoids
adding this overhead to the many temporary Atom and Bond wrappers. No dynamic
attributes are enabled by this documentation change.

Attributes belong to a Python wrapper. They are not automatically transferred
by C++ molecule copies, reactions or fragment extraction. Atom/Bond annotations
on a wrapper can disappear if the wrapper is discarded and later recreated.
Enabling attributes does not make keeping views across destructive molecular
edits safe. Test reference cycles, copy behaviour and wrapper lifetime in the
intended application.

[Python-owned annotation sidecars](AttachingPythonVariables.md) remain the
recommended default when avoiding overhead on ordinary objects matters. The
[integer user-data accessors](AttachingPythonVariables.md#general-purpose-integer-user-data)
provide an alternative for application integers using existing C++ slots,
without dynamic-attribute overhead. They do not implement a Python-object
registry; such a registry must manage Python references and key lifetimes
separately.
