"""Input, sampling, and output regressions for gfp_compare_collections."""

import csv
import io
import math
import pathlib
import re
import subprocess
import sys
import tempfile
import unittest


_EXECUTABLE = str(pathlib.Path(sys.argv.pop(1)).resolve())
_FIXTURE = pathlib.Path(sys.argv.pop(1)).resolve()
_A, _B = [record + "|\n" for record in _FIXTURE.read_text().split("|\n")[:2]]


def remove_tag(record, tag):
    return "".join(line + "\n" for line in record.splitlines()
                   if not line.startswith(tag + "<"))


def zero_fingerprint(tag, nbits):
    nbytes = nbits // 8
    encoded = "." * (((nbytes + 2) // 3) * 4) + str(nbytes % 3 or 3)
    return f"{tag}<{encoded};{nbits};0;{nbits};0;1>\n"


class CompareCollections(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self._directory = pathlib.Path(self._tmp.name)

    def run_tool(self, reference=_A, queries=_A, *options, stem="out", stdin=False, threads=1):
        (self._directory / "reference.gfp").write_text(reference)
        (self._directory / "query.gfp").write_text(queries)
        return subprocess.run(
            [_EXECUTABLE, "-h", str(threads), "-v", "-p", "reference.gfp", "-S", stem,
             *options, "-" if stdin else "query.gfp"],
            cwd=self._directory, input=queries if stdin else None,
            capture_output=True, text=True, timeout=20)

    def distribution(self, name="out0.csv"):
        with (self._directory / name).open() as inp:
            return {float(row["Dist"]): float(row["Fraction"])
                    for row in csv.DictReader(inp)}

    def assert_success(self, result):
        self.assertEqual(result.returncode, 0, result.stderr)

    def assert_failure(self, result):
        # An ordinary failure, not SIGABRT or SIGSEGV.
        self.assertGreater(result.returncode, 0, result.stderr)

    def test_short_stream_writes_normalised_final_distribution(self):
        result = self.run_tool(_A, _A + _B)
        self.assert_success(result)
        dist = self.distribution()
        self.assertAlmostEqual(dist[0], 0.5)
        self.assertAlmostEqual(sum(dist.values()), 1.0)
        self.assertEqual(len([value for value in dist.values() if value]), 2)
        mean = float(re.search(r"Average (\S+)", result.stderr).group(1))
        upper_edge_mean = sum(d * f for d, f in dist.items())
        self.assertGreaterEqual(upper_edge_mean, mean)
        self.assertLessEqual(upper_edge_mean - mean, .001)
        single = self.summary(self.run_tool(_A, _B, stem="single"))
        self.assertAlmostEqual(mean, float(single["mean"]) / 2, places=7)

    def test_final_partial_batch_is_included(self):
        result = self.run_tool(_A, _A * 10 + _B, "-f", "10", "-n", "100", "-Y", "batch=7")
        self.assert_success(result)
        self.assertEqual(self.distribution()[0], 1)
        self.assertAlmostEqual(self.distribution("out1.csv")[0], 10 / 11, places=5)
        self.assertEqual(self.summary(result)["stop"], "exact")

    def test_exact_sample_boundary_is_not_written_twice(self):
        result = self.run_tool(_A, _A * 10, "-f", "10")
        self.assert_success(result)
        self.assertTrue((self._directory / "out0.csv").exists())
        self.assertFalse((self._directory / "out1.csv").exists())

    def test_sampling_counts_do_not_depend_on_batch_size(self):
        for batch in (1, 7, 100):
            with self.subTest(batch=batch):
                result = self.run_tool(_A, _A * 30, "-f", "10", "-n", "3", "-M", "mean", "-a", ".5",
                                       "-Y", "batch=" + str(batch), stem=f"batch{batch}_")
                self.assert_success(result)
                self.assertEqual(re.findall(r"Sample after (\d+)", result.stderr), ["10", "13"])
                self.assertEqual(self.summary(result)["queries"], "13")
                self.assertEqual(self.summary(result)["stop"], "converged")

    def test_unchanged_profiles_do_not_imply_certainty(self):
        result = self.run_tool(_A, _A * 30, "-f", "10", "-n", "10", "-N", "20")
        row = self.summary(result)
        self.assertEqual(row["queries"], "20")
        self.assertEqual(row["stop"], "maximum")
        self.assertGreater(float(row["cdf_error"]), .5)

    def test_absolute_tolerance_converges(self):
        result = self.run_tool(_A, _A * 10 + _B * 10 + _A * 10,
                               "-f", "10", "-n", "10", "-a", "0.6")
        self.assert_success(result)
        self.assertEqual(self.summary(result)["queries"], "20")
        self.assertEqual(self.summary(result)["stop"], "converged")
        self.assertEqual(self.distribution("out1.csv")[0], 0.5)

    def test_reference_limit_equal_to_or_larger_than_file(self):
        automatic = self.run_tool(_A + _B, _A, stem="automatic")
        self.assert_success(automatic)
        for count in (2, 3):
            with self.subTest(count=count):
                result = self.run_tool(_A + _B, _A, "-s", str(count), stem="explicit")
                self.assert_success(result)
                self.assertIn("Read 2 fingerprints", result.stderr)
                self.assertEqual(self.distribution("automatic0.csv"),
                                 self.distribution("explicit0.csv"))

    def test_reference_limit_uses_only_prefix(self):
        result = self.run_tool(_A + _B, _A, "-s", "1")
        self.assert_success(result)
        self.assertIn("Read 1 fingerprints", result.stderr)
        self.assertEqual(self.distribution()[0], 1)
        self.assertEqual(sum(self.distribution().values()), 1)

    def test_reference_tail_is_not_read_after_limit(self):
        result = self.run_tool(_A + "PCN<malformed tail>\n", _A, "-s", "1")
        self.assert_success(result)
        self.assertEqual(self.distribution()[0], 1)

    def test_empty_inputs_are_errors(self):
        for reference, queries, options in (("", _A, ()), ("", _A, ("-s", "1")),
                                            (_A, "", ())):
            with self.subTest(reference=bool(reference), queries=bool(queries), options=options):
                self.assert_failure(self.run_tool(reference, queries, *options))
        self.assertFalse((self._directory / "out0.csv").exists())

    def test_distances_above_cap_are_retained(self):
        result = self.run_tool(_A, _B * 10, "-f", "10", "-T", "0.0001")
        row = self.summary(result)
        self.assertAlmostEqual(float(row["mean"]), .0001)
        self.assertEqual(float(row["capped_fraction"]), 1)
        self.assertEqual(self.distribution()[.0001], 1)
        self.assertEqual(sum(self.distribution().values()), 1)

    def test_cap_retains_zero_distance_matches(self):
        result = self.run_tool(_A, _B * 10 + _A * 10, "-f", "10", "-n", "10", "-T", "0.0001")
        row = self.summary(result)
        self.assertAlmostEqual(float(row["mean"]), .00005)
        self.assertEqual(float(row["capped_fraction"]), .5)
        self.assertEqual(self.distribution("out1.csv")[0], .5)
        self.assertEqual(self.distribution("out1.csv")[.0001], .5)

    def test_open_failure_returns_nonzero(self):
        for queries in (_A, _A * 20):
            with self.subTest(count=queries.count("|")):
                result = self.run_tool(_A, queries, "-f", "10", "-n", "10", stem="missing/out")
                self.assert_failure(result)
                self.assertIn("Cannot open", result.stderr)

    @unittest.skipUnless(pathlib.Path("/dev/full").exists(), "requires /dev/full")
    def test_buffered_write_failure_returns_nonzero(self):
        (self._directory / "out0.csv").symlink_to("/dev/full")
        result = self.run_tool()
        self.assert_failure(result)
        self.assertIn("Error writing", result.stderr)

    def test_missing_components_are_errors_without_abort(self):
        for tag in ("FPIW", "FPMK", "FPMK2", "MPR"):
            with self.subTest(tag=tag):
                self.assert_failure(self.run_tool(remove_tag(_A, tag), _A))

    def test_wrong_fingerprint_width_is_rejected(self):
        for tag, width in (("FPIW", 192), ("FPMK", 2048), ("FPMK2", 256), ("MPR", 32)):
            with self.subTest(tag=tag):
                bad = remove_tag(_A, tag).replace("|\n", zero_fingerprint(tag, width) + "|\n")
                self.assert_failure(self.run_tool(bad, bad))

    def test_reordered_tags_preserve_distances(self):
        normal = self.run_tool(_A, _B, stem="normal")
        lines = _A.splitlines()
        reordered = "\n".join(reversed(lines[:-1])) + "\n|\n"
        result = self.run_tool(reordered, _B, stem="reordered")
        self.assert_success(normal)
        self.assert_success(result)
        self.assertEqual(self.distribution("normal0.csv"), self.distribution("reordered0.csv"))

    def test_query_stdin(self):
        result = self.run_tool(_A, _A + _B, stdin=True)
        self.assert_success(result)
        self.assertEqual(self.distribution()[0], 0.5)

    def test_truncated_tdt_is_not_clean_eof(self):
        for reference, queries in ((_A + _B.removesuffix("|\n"), _A),
                                   (_A, _A + _B.removesuffix("|\n"))):
            with self.subTest(reference=reference.count("|"), queries=queries.count("|")):
                result = self.run_tool(reference, queries)
                self.assert_failure(result)
                self.assertIn("Malformed", result.stderr)

    def test_invalid_numeric_options(self):
        for option, value in (("-a", "nan"), ("-c", "inf"), ("-c", "1"), ("-T", "nan"),
                              ("-T", "0"), ("-Y", "batch=0"), ("-n", "0"), ("-f", "9"),
                              ("-k", "0"), ("-k", "-1"), ("-N", "9"), ("-M", "unknown"),
                              ("-Y", "bins=0"), ("-Y", "seed=-1"), ("-Y", "unknown=1")):
            with self.subTest(option=option, value=value):
                self.assert_failure(self.run_tool(_A, _A, option, value))

    def test_threads_give_identical_distributions(self):
        for threads in (1, 4):
            result = self.run_tool(_A + _B, _A * 11 + _B * 6,
                                   stem=f"threads{threads}_", threads=threads)
            self.assert_success(result)
        self.assertEqual(self.distribution("threads1_0.csv"), self.distribution("threads4_0.csv"))

    def summary(self, result):
        self.assert_success(result)
        return next(csv.DictReader(io.StringIO(result.stdout)))

    def test_sampled_references_are_reproducible_across_threads_and_batches(self):
        reference = _A * 150 + _B * 150
        queries = _A * 11 + _B * 6
        expected = None
        expected_distribution = None
        for threads, batch in ((1, 1), (4, 7), (4, 100)):
            stem = f"sampled{threads}_{batch}_"
            result = self.run_tool(reference, queries, "-k", "7", "-Y", "seed=123",
                                   "-Y", f"batch={batch}", stem=stem, threads=threads)
            row = self.summary(result)
            self.assertEqual(row["comparisons"], "119")
            self.assertEqual(row["reference_method"], "sampled")
            self.assertEqual(row["stop"], "eof")
            self.assertGreater(float(row["mean_error"]), 0)
            row.pop("threads")
            distribution = self.distribution(stem + "0.csv")
            if expected is None:
                expected, expected_distribution = row, distribution
            else:
                self.assertEqual(row, expected)
                self.assertEqual(distribution, expected_distribution)

    def test_query_count_controls_uncertainty_not_comparison_count(self):
        errors = []
        for sample in (1, 7):
            row = self.summary(self.run_tool(_A * 150 + _B * 150, _A * 30,
                                             "-k", str(sample), "-f", "10", "-N", "10"))
            self.assertEqual(row["queries"], "10")
            self.assertEqual(int(row["comparisons"]), 10 * sample)
            errors.append((row["mean_error"], row["cdf_error"]))
        self.assertEqual(errors[0], errors[1])
        self.assertAlmostEqual(float(errors[0][0]), math.sqrt(math.log(160) / 20), places=7)

    def test_exhaustive_reference_setting_and_small_set_fallback(self):
        for setting in ("all", "2", "256"):
            row = self.summary(self.run_tool(_A + _B, _A + _B, "-k", setting))
            self.assertEqual(row["comparisons"], "4")
            self.assertEqual(row["references_per_query"], "2")
            self.assertEqual(row["reference_method"], "all")
            self.assertEqual(row["stop"], "exact")
            self.assertEqual(float(row["mean_error"]), 0)
            self.assertEqual(float(row["cdf_error"]), 0)
            self.assertAlmostEqual(self.distribution()[0], .5)

    def test_default_reference_sample_size(self):
        row = self.summary(self.run_tool(_A * 300, _A * 3))
        self.assertEqual(row["references_per_query"], "256")
        self.assertEqual(row["comparisons"], "768")
        self.assertEqual(row["stop"], "eof")

    def test_maximum_stops_without_reading_tail(self):
        row = self.summary(self.run_tool(_A, _A * 10 + "malformed tail", "-f", "10", "-N", "10"))
        self.assertEqual(row["queries"], "10")
        self.assertEqual(row["stop"], "maximum")
        self.assertGreater(float(row["mean_error"]), 0)

    def test_histogram_counts_and_cdf_are_consistent(self):
        result = self.run_tool(_A * 150 + _B * 150, _A * 3 + _B * 8, "-k", "7",
                               "-Y", "bins=20", "-T", ".4")
        row = self.summary(result)
        with (self._directory / "out0.csv").open() as inp:
            bins = list(csv.DictReader(inp))
        self.assertEqual(len(bins), 21)
        self.assertEqual(sum(int(b["Count"]) for b in bins), int(row["comparisons"]))
        cumulative = 0
        for bin in bins:
            cumulative += int(bin["Count"])
            self.assertAlmostEqual(float(bin["CumulativeFraction"]),
                                   cumulative / int(row["comparisons"]), places=7)
        self.assertEqual(float(bins[-1]["CumulativeFraction"]), 1)

    def test_reference_sample_is_fresh_for_each_query(self):
        row = self.summary(self.run_tool(_A * 150 + _B * 150, _A * 1000, "-k", "1"))
        zero_fraction = self.distribution()[0]
        self.assertGreater(zero_fraction, .4)
        self.assertLess(zero_fraction, .6)
        self.assertEqual(row["comparisons"], "1000")

    def test_sampling_agrees_with_exact_cross_collection_distribution(self):
        reference = _A * 200 + _B * 100
        queries = _A * 40 + _B * 60
        exact = self.summary(self.run_tool(reference, queries, "-k", "all", stem="exact"))
        exact_mean = float(exact["mean"])
        exact_zero = self.distribution("exact0.csv")[0]
        for seed in range(10):
            row = self.summary(self.run_tool(reference, queries, "-k", "7",
                                             "-Y", f"seed={seed}", stem=f"seed{seed}_"))
            self.assertLessEqual(abs(float(row["mean"]) - exact_mean), float(row["mean_error"]))
            self.assertLessEqual(abs(self.distribution(f"seed{seed}_0.csv")[0] - exact_zero),
                                 float(row["cdf_error"]))

    def test_miscellaneous_help_requires_no_inputs(self):
        result = subprocess.run([_EXECUTABLE, "-Y", "help", "-a", "invalid"],
                                capture_output=True, text=True, timeout=20)
        self.assert_success(result)
        self.assertIn("seed=", result.stderr)
        self.assertIn("batch=", result.stderr)

    def test_output_cannot_overwrite_query(self):
        query = self._directory / "out0.csv"
        query.write_text(_A)
        result = subprocess.run(
            [_EXECUTABLE, "-h", "1", "-p", "out0.csv", "-S", "out", "out0.csv"],
            cwd=self._directory, capture_output=True, text=True, timeout=20)
        self.assert_failure(result)
        self.assertIn("would overwrite input", result.stderr)
        self.assertEqual(query.read_text(), _A)


if __name__ == "__main__":
    unittest.main()
