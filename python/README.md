# LillyMol Python wheels

Build a wheel from the repository root:

```shell
make wheel PYTHON=/path/to/venv/bin/python
# Optional BerkeleyDB bindings:
make wheel PYTHON=/path/to/venv/bin/python BUILD_BDB=1
```

The output is in `python/dist/`. Bazel compiles only the Python targets and their
dependencies; setuptools packages the resulting binaries. `PYTHON` defaults to
`python3` from PATH. The interpreter version selects the Bazel Python toolchain,
and an ABI check prevents incorrectly tagged wheels. Install `build` in that
environment, or have `uv` available for the packaging frontend.

`BUILD_BDB=0` (or unset) excludes the BerkeleyDB module and its private libraries,
even after an earlier BDB-enabled wheel build. `BUILD_SCHRODINGER_2D=1` includes
the optional depiction module. Staging and packaging discard stale native
payloads from previous configurations.

The default CPU baseline requires **hardware popcount**: x86-64 builds use
`-mpopcnt`; ARM64 uses its baseline population-count support. Wheels remain
specific to OS, architecture and Python ABI. They do not require all the build
machine's instructions unless `BUILD_NATIVE=1` is explicitly requested. A local
Linux wheel is not automatically manylinux-compatible.

The base wheel includes the nanobind `lillymol` and `lillymol_gfp_server` modules,
legacy import shims, generated Python protos and only the required private shared
libraries. Native libraries are relocated within the wheel using `patchelf` on
Linux (required) or `install_name_tool` on macOS. Staging uses a temporary library
directory rather than modifying the checkout's normal `lib` runtime directory.

The wheel requires `numpy` and `protobuf`. Optional HTTP dependencies are available
with `pip install 'lillymol[http]'`. `prebuilt/`, `build/`, `dist/` and egg-info
are generated artifacts and should not be committed.

Full instructions, manual staging and portability details are in
[Python Build documentation](../docs/python/Build.md#wheel-packaging).
