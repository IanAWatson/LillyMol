from __future__ import annotations

from pathlib import Path
import json
import sysconfig

from setuptools import Extension, find_namespace_packages, setup
from setuptools.command.build_ext import build_ext

PREBUILT = Path(__file__).parent / "prebuilt"

NANOBIND_MODULES = [
    "lillymol",
    "lillymol_gfp_server",
]

OPTIONAL_MODULES = ["lillymol_bdb", "lillymol_depict"]
NANOBIND_MODULES += [name for name in OPTIONAL_MODULES if (PREBUILT / f"{name}.so").is_file()]
if PREBUILT.is_dir():
  marker = PREBUILT / "lillymol.so.soabi"
  expected = marker.read_text().strip() if marker.is_file() else "missing ABI marker"
  actual = sysconfig.get_config_var("SOABI")
  if expected != actual:
    raise RuntimeError(f"Python ABI mismatch: wheel interpreter {actual}, extensions {expected}")

COMPATIBILITY_MODULES = [
    "lillymol_atom",
    "lillymol_bond",
    "lillymol_fingerprint",
    "lillymol_io",
    "lillymol_query",
    "lillymol_reaction",
    "lillymol_ring",
    "lillymol_set_of_atoms",
    "lillymol_standardise",
    "lillymol_tools",
    "lillymol_tsubstructure",
]


class PrebuiltExtension(Extension):
  """A setuptools Extension whose binary is built by Bazel."""

  def __init__(self, name: str):
    super().__init__(name, sources=[])


class BuildPrebuiltExtensions(build_ext):
  """Copy staged Bazel-built extension modules into the wheel build tree."""

  def run(self):
    if not PREBUILT.is_dir():
      raise RuntimeError(
          f"{PREBUILT} does not exist. Run scripts/stage_wheel_files.sh first.")

    # setuptools reuses build/. Remove all old native payloads, including
    # optional modules and dependencies from a previous BDB/depiction wheel.
    build_lib = Path(self.build_lib)
    for pattern in ("*.so*", "*.dylib"):
      for stale in build_lib.glob(pattern):
        stale.unlink()
    super().run()
    self._copy_private_shared_libraries()

  def build_extension(self, ext):
    source = PREBUILT / f"{ext.name}.so"
    if not source.is_file():
      raise RuntimeError(f"Missing prebuilt extension module {source}")

    destination = Path(self.get_ext_fullpath(ext.name))
    destination.parent.mkdir(parents=True, exist_ok=True)
    self.copy_file(str(source), str(destination))

  def _copy_private_shared_libraries(self):
    build_lib = Path(self.build_lib)
    build_lib.mkdir(parents=True, exist_ok=True)
    # Remove stale private dependencies too (notably libdb* after a BDB build).
    for pattern in ("lib*.so*", "lib*.dylib"):
      for stale in build_lib.glob(pattern):
        stale.unlink()
    names = json.loads((PREBUILT / "wheel_private_libraries.json").read_text())
    for name in names:
      source = PREBUILT / name
      self.copy_file(str(source), str(build_lib / name))



setup(
    packages=find_namespace_packages(where="prebuilt"),
    package_dir={"": "prebuilt"},
    py_modules=COMPATIBILITY_MODULES,
    ext_modules=[PrebuiltExtension(name) for name in NANOBIND_MODULES],
    cmdclass={"build_ext": BuildPrebuiltExtensions},
    zip_safe=False,
)
