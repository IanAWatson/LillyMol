"""Test launcher setup and argument forwarding without starting Julia."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest


class LauncherTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="lillymol julia launcher ")
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.package = self.root / "src/julia"
        self.package.mkdir(parents=True)
        self.launcher = self.root / "run_julia.sh"
        shutil.copy2(Path(__file__).resolve().parents[3] / "run_julia.sh", self.launcher)
        for name in ("lib/lillymol_minimal.so", "lib/julia.version", "Manifest.toml",
                     ".depot/artifacts/Overrides.toml"):
            path = self.package / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("fixture")
        self.fake_julia = self.root / "fake julia"
        self.fake_julia.write_text(
            f"#!{sys.executable}\nimport json, os, sys\n"
            "print(json.dumps({'args': sys.argv[1:], 'home': os.environ['LILLYMOL_HOME'], "
            "'depot': os.environ['JULIA_DEPOT_PATH'], 'load': os.environ['JULIA_LOAD_PATH']}))\n")
        self.fake_julia.chmod(0o755)
        self.env = dict(os.environ, JULIA=str(self.fake_julia), JULIA_DEPOT_PATH="wrong",
                        JULIA_LOAD_PATH="wrong", LILLYMOL_HOME="wrong")

    def run_launcher(self, *args):
        return subprocess.run([str(self.launcher), *args], env=self.env, cwd="/tmp",
                              text=True, capture_output=True, timeout=10)

    def test_arguments_and_private_environment(self):
        args = ["-e", 'println("spaces and $literal")', "input molecules.smi"]
        result = self.run_launcher(*args)
        self.assertEqual(result.returncode, 0, result.stderr)
        data = json.loads(result.stdout)
        self.assertEqual(data['args'], ["--startup-file=no", f"--project={self.package}",
                                       "-L", str(self.package / "runtime_check.jl"), *args])
        self.assertEqual(data['home'], str(self.root))
        self.assertEqual(data['depot'], str(self.package / ".depot"))
        self.assertEqual(data['load'], "@:@stdlib")

    def test_no_arguments_starts_interactive_invocation(self):
        result = self.run_launcher()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(json.loads(result.stdout)['args'][-1],
                         str(self.package / "runtime_check.jl"))

    def test_missing_build_is_actionable(self):
        (self.package / "lib/julia.version").unlink()
        result = self.run_launcher()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("build_julia.sh", result.stderr)
        self.assertEqual(result.stdout, "")

    def test_missing_julia_is_actionable(self):
        self.env['JULIA'] = str(self.root / "missing")
        result = self.run_launcher()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Set JULIA", result.stderr)


if __name__ == '__main__':
    unittest.main()
