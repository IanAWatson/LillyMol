"""CLI regressions for internal pairwise diversity."""
import csv
import io
import pathlib
import subprocess
import sys
import tempfile
import unittest

EXE = str(pathlib.Path(sys.argv.pop(1)).resolve())
FIXTURE = pathlib.Path(sys.argv.pop(1)).resolve()
A, B = [record + "|\n" for record in FIXTURE.read_text().split("|\n")[:2]]


class InternalDiversity(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.directory = pathlib.Path(self.tmp.name)
        (self.directory / "input.gfp").write_text(A + B + A)

    def run_tool(self, *args, filename="input.gfp", stdin=None):
        return subprocess.run([EXE, *args, filename], cwd=self.directory,
                              input=stdin, capture_output=True, text=True, timeout=30)

    def summary(self, result):
        self.assertEqual(result.returncode, 0, result.stderr)
        return next(csv.DictReader(io.StringIO(result.stdout)))

    def test_exact_parallel_and_histogram(self):
        a = self.summary(self.run_tool("-h", "1", "-S", "dist.csv", "-Y", "bins=100"))
        b = self.summary(self.run_tool("-h", "4"))
        self.assertEqual(a["mean"], b["mean"])
        self.assertEqual(a["comparisons"], "3")
        self.assertEqual(a["stop"], "exact")
        self.assertEqual(a["mean_error"], "0")
        with (self.directory / "dist.csv").open() as inp:
            rows = list(csv.DictReader(inp))
        self.assertEqual(sum(int(r["count"]) for r in rows), 3)
        self.assertEqual(float(rows[-1]["cumulative_fraction"]), 1)
        self.assertEqual(int(rows[0]["count"]), 1)  # duplicate records count

    def test_cap(self):
        result = self.summary(self.run_tool("-T", ".01"))
        self.assertAlmostEqual(float(result["mean"]), .02 / 3, places=7)
        self.assertAlmostEqual(float(result["capped_fraction"]), 2 / 3, places=7)

    def test_sampling_budget_and_reproducibility(self):
        args = ["-Y", "exact=0", "-n", "100", "-N", "237", "-Y", "batch=90",
                "-a", "1e-10", "-h", "4", "-Y", "seed=123"]
        a = self.run_tool(*args)
        b = self.run_tool(*args)
        self.assertEqual(a.stdout, b.stdout)
        row = self.summary(a)
        self.assertEqual(row["comparisons"], "237")
        self.assertEqual(row["stop"], "maximum")
        self.assertGreater(float(row["mean_error"]), 0)

    def test_stdin_and_quiet(self):
        result = self.run_tool("-s", "2", "-q", filename="-", stdin=A + A)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(float(result.stdout.strip()), 0)

    def test_general_fingerprint_options(self):
        # A single, non-standard 32-bit component with no molecular properties.
        a = "PCN<a>\nFPTEST<" + "1" * 16 + "0" * 16 + ">\n|\n"
        b = "PCN<b>\nFPTEST<" + "0" * 16 + "1" * 16 + ">\n|\n"
        result = self.summary(self.run_tool("-s", "2", "-F", "FPTEST,ascii", "-P", "none",
                                            filename="-", stdin=a + b))
        self.assertEqual(float(result["mean"]), 1)

    def test_property_only_fingerprints(self):
        data = "PCN<a>\nVALUES<1 2>\n|\nPCN<b>\nVALUES<1 2>\n|\n"
        result = self.summary(self.run_tool("-s", "2", "-P", "none", "-P", "VALUES,desc=all,w=1",
                                            filename="-", stdin=data))
        self.assertEqual(float(result["mean"]), 0)

    def test_small_tolerance_is_reported(self):
        result = self.summary(self.run_tool("-a", "1e-12"))
        self.assertEqual(float(result["tolerance"]), 1e-12)
        self.assertEqual(float(result["confidence"]), .95)

    def test_histogram_stdout(self):
        result = self.run_tool("-S", "-", "-Y", "bins=10")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(len(list(csv.DictReader(io.StringIO(result.stdout)))), 10)
        self.assertIn("molecules,comparisons", result.stderr)

    def test_invalid_input_and_options(self):
        for args in [("-h", "0"), ("-n", "1"), ("-T", "nan"), ("-c", "1"),
                     ("-N", "10"), ("-Y", "bins=10"), ("-M", "unknown"),
                     ("-s", "0"), ("-s", "1"), ("-s", "-1"), ("-s", "abc")]:
            result = self.run_tool(*args)
            self.assertGreater(result.returncode, 0, result.stderr)
        result = self.run_tool(filename="missing.gfp")
        self.assertGreater(result.returncode, 0)
        for content in [A, A + B.rstrip().removesuffix("|"), "", "$SMI<C>\nPCN<a>\n|\n"]:
            result = self.run_tool("-s", "10", filename="-", stdin=content)
            self.assertGreater(result.returncode, 0, result.stderr)

    def test_pool_sizing_and_limits(self):
        automatic = self.run_tool()
        for capacity in (3, 20):
            explicit = self.run_tool("-s", str(capacity))
            self.assertEqual(explicit.returncode, 0, explicit.stderr)
            self.assertEqual(explicit.stdout, automatic.stdout)
            self.assertEqual(explicit.stderr, automatic.stderr)  # no excess-capacity warning
        (self.directory / "first_two.gfp").write_text(A + B)
        limited = self.run_tool("-s", "2")
        reference = self.run_tool(filename="first_two.gfp")
        self.assertEqual(limited.stdout, reference.stdout)
        self.assertEqual(self.summary(limited)["molecules"], "2")

    def test_multiple_files_require_size_and_share_limit(self):
        (self.directory / "second.gfp").write_text(B + A)
        failure = self.run_tool("input.gfp", filename="second.gfp")
        self.assertGreater(failure.returncode, 0)
        self.assertIn("Must specify -s", failure.stderr)
        result = self.summary(self.run_tool("-s", "20", "input.gfp", filename="second.gfp"))
        self.assertEqual(result["molecules"], "5")
        result = self.summary(self.run_tool("-s", "4", "input.gfp", filename="second.gfp"))
        self.assertEqual(result["molecules"], "4")
        # Once full, do not even open a later input file.
        result = self.summary(self.run_tool("-s", "3", "input.gfp", filename="missing.gfp"))
        self.assertEqual(result["molecules"], "3")

    def test_stdin_requires_size(self):
        result = self.run_tool(filename="-", stdin=A + B)
        self.assertGreater(result.returncode, 0)
        self.assertIn("Must specify -s", result.stderr)

    def test_custom_identifier_tag_is_counted(self):
        (self.directory / "custom.gfp").write_text((A + B + A).replace("PCN<", "MYID<"))
        reference = self.run_tool()
        for tag in ("MYID", "MYID<"):
            result = self.run_tool("-Y", "tag=" + tag, filename="custom.gfp")
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(result.stdout, reference.stdout)

    def test_automatic_sizing_checks_trailing_records(self):
        for tail in ("unfinished", "$SMI<C>\n|\n"):
            (self.directory / "bad.gfp").write_text(A + B + A + tail)
            result = self.run_tool(filename="bad.gfp")
            self.assertGreater(result.returncode, 0)
            # An explicit limit intentionally ignores subsequent input.
            limited = self.summary(self.run_tool("-s", "3", filename="bad.gfp"))
            self.assertEqual(limited["molecules"], "3")

    def test_miscellaneous_help_precedes_validation(self):
        result = subprocess.run([EXE, "-Y", "help", "-n", "invalid"],
                                capture_output=True, text=True, timeout=30)
        self.assertEqual(result.returncode, 0, result.stderr)
        for keyword in ("tag=", "seed=", "batch=", "exact=", "bins="):
            self.assertIn(keyword, result.stderr)
        self.assertEqual(result.stdout, "")

    def test_invalid_miscellaneous_settings(self):
        for setting in ("unknown=1", "seed", "seed=", "seed=-1", "seed=abc",
                        "batch=0", "batch=-1", "exact=-1", "tag=", "bins=0"):
            with self.subTest(setting=setting):
                result = self.run_tool("-Y", setting)
                self.assertGreater(result.returncode, 0, result.stderr)
        result = self.run_tool("-S", "dist.csv", "-Y", "bins=0")
        self.assertGreater(result.returncode, 0)

    def test_seed_zero_is_allowed(self):
        row = self.summary(self.run_tool("-Y", "seed=0"))
        self.assertEqual(row["seed"], "0")

    def test_does_not_overwrite_input(self):
        before = (self.directory / "input.gfp").read_bytes()
        result = self.run_tool("-S", "input.gfp")
        self.assertGreater(result.returncode, 0)
        self.assertEqual(before, (self.directory / "input.gfp").read_bytes())


if __name__ == "__main__":
    unittest.main()
