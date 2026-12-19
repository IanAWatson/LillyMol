#!/usr/bin/env python3
"""Runs retrosynthesis over a set of radius specific template files.

Usage:
  retrosynthesis_driver.py -s SET [-S MIN_SUPPORT] [-r RADII] [-t TEMPLATE_DIR]
                           [-U UNMATCHED] [-j JOBS] [-b RETROSYNTHESIS] [-v] targets.smi

Every option also has a long form: --set, --min-support, --radii,
--template-dir, --unmatched,
--jobs, --binary, --verbose, --retro-args, --matched, --min-change,
--exact-connections.

--matched=ISO labels the target atoms matched by each template with isotope
ISO in the SMIRKS records (retrosynthesis -X matched=ISO).

--min-change=N skips reactions with fewer than N changed atoms, not counting
atoms that disappear (retrosynthesis -X minchange=N). Zero, the default, uses
every reaction. On a 500 molecule ChEMBL sample, N=2 removes almost nothing,
N=3 keeps about a fifth of the decompositions and N=5 keeps a few percent.
The filter does not remove reagent-only precursors.

By default the driver relaxes the connection count of query atoms (retrosynthesis
-X relaxncon), so a template atom matches a target atom with more neighbours
than the template shows. --exact-connections restores the exact count.

--retro-args passes further options to retrosynthesis. Each value is split
the way a shell splits a command line, quotes included, so
--retro-args='-i do=5' passes -i and do=5. The option can be repeated. Write
--retro-args=VALUE (with the equals sign) when the value starts with a dash.

The targets file is passed straight through to retrosynthesis. Molecules
must already carry names; retrosynthesis reports and stops on unnamed input.
Names need not be unique.

For each radius R, the template file TEMPLATE_DIR/selected_SET_sS_rR.rsmi is
used. SET is the collection name (-s) and S the minimum support (-S, default 2).
These are the files written by contrib/admin/retrosynthesis/make_templates.sh;
see data/retrosynthesis/README.md. Radii are run in parallel, and their output is written to stdout in
radius order.

A molecule is unmatched if it produced no decomposition at any radius. If -U
is given, those molecules are written to that file as "smiles name" lines, in
input order.

If any template file is missing, the driver stops before running anything.
By default only the PARENT, SMIRKS and REACTION records are written, to stdout (-X nsmfp). -v also prints a
summary, and retrosynthesis messages, to stderr.

This driver is intended for use by the person who builds the template files.
If a template file is missing, contact Ian Watson.
"""

import argparse
import collections
import concurrent.futures
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
import time

DEFAULT_RADII = [2, 3, 4]
TEMPLATE_PATTERN = "selected_{set}_s{support}_r{radius}.rsmi"
DEFAULT_MIN_SUPPORT = 2
DEFAULT_TEMPLATE_DIR = "."
BAZEL_BINARY_PATH = os.path.join("src", "bazel-bin", "Molecule_Tools", "retrosynthesis")
ALTERNATE_BINARY = "retrosynthesis"

MISSING_TEMPLATE_MESSAGE = (
    "retrosynthesis_driver: no template file for radius {radius}: {path}\n"
    "This is a fatal error. Contact Ian Watson.")


def parse_radii(text):
  try:
    return [int(x) for x in text.split(",") if x]
  except ValueError:
    raise argparse.ArgumentTypeError("radii must be comma separated integers: %s" % text)


def parse_isotope(text):
  try:
    value = int(text)
  except ValueError:
    raise argparse.ArgumentTypeError("isotope must be a positive whole number: %s" % text)
  if value <= 0:
    raise argparse.ArgumentTypeError("isotope must be a positive whole number: %s" % text)
  return value


def parse_min_change(text):
  try:
    value = int(text)
  except ValueError:
    raise argparse.ArgumentTypeError("min-change must be a whole number, zero or more: %s"
                                     % text)
  if value < 0:
    raise argparse.ArgumentTypeError("min-change must be zero or more: %s" % text)
  return value


def parse_args(argv):
  parser = argparse.ArgumentParser(
      description="Run retrosynthesis at several radii and combine the output.")
  parser.add_argument("targets", help="SMILES file of named target molecules")
  parser.add_argument("-r", "--radii", type=parse_radii, default=DEFAULT_RADII,
                      metavar="RADII",
                      help="comma separated radii, e.g. 2,3,4; default: %(default)s")
  parser.add_argument("-t", "--template-dir", default=DEFAULT_TEMPLATE_DIR,
                      help="directory holding %s files, default: %%(default)s"
                      % TEMPLATE_PATTERN)
  parser.add_argument("-s", "--set", required=True, metavar="SET",
                      help="collection name; template files are selected_SET_sS_rR.rsmi")
  parser.add_argument("-S", "--min-support", type=int, default=DEFAULT_MIN_SUPPORT,
                      metavar="N",
                      help="minimum support of the templates used, default: %(default)s")
  parser.add_argument("-U", "--unmatched", metavar="FILE",
                      help="write molecules that matched at no radius to FILE")
  parser.add_argument("-j", "--jobs", type=int, default=None,
                      help="radii to run in parallel, default: number of radii")
  parser.add_argument("-b", "--binary", default=None,
                      help="retrosynthesis executable, default: the bazel build under "
                      "LILLYMOL_HOME, else retrosynthesis on PATH")
  parser.add_argument("-v", "--verbose", action="store_true",
                      help="print a summary and retrosynthesis messages to stderr")
  parser.add_argument("-c", "--min-change", type=parse_min_change, default=None,
                      metavar="N",
                      help="skip reactions with fewer than N changed atoms, not counting "
                      "atoms that disappear")
  parser.add_argument("-m", "--matched", type=parse_isotope, default=None, metavar="ISO",
                      help="label atoms matched by the template with isotope ISO in the "
                      "SMIRKS records")
  parser.add_argument("-E", "--exact-connections", action="store_true",
                      help="require query atoms to have exactly the connection count "
                      "of the template (retrosynthesis default); otherwise the count "
                      "is relaxed to a minimum")
  parser.add_argument("--retro-args", action="append", default=[], metavar="ARGS",
                      help="options passed to retrosynthesis, split like a shell command "
                      "line; may be repeated, e.g. --retro-args='-i do=5'")
  args = parser.parse_args(argv)
  args.retro_args = [token for value in args.retro_args
                     for token in shlex.split(value)]
  return args


def find_binary(requested):
  if requested is not None:
    return requested
  lillymol_home = os.environ.get("LILLYMOL_HOME")
  if lillymol_home:
    bazel_binary = os.path.join(lillymol_home, BAZEL_BINARY_PATH)
    if os.path.isfile(bazel_binary):
      return bazel_binary
  on_path = shutil.which(ALTERNATE_BINARY)
  if on_path is not None:
    return on_path
  return None


def template_path(template_dir, template_set, min_support, radius):
  return os.path.join(template_dir, TEMPLATE_PATTERN.format(
      set=template_set, support=min_support, radius=radius))


def check_templates(template_dir, template_set, min_support, radii):
  """Returns an error message for the first missing template, or None."""
  for radius in radii:
    path = template_path(template_dir, template_set, min_support, radius)
    if not os.path.isfile(path):
      return MISSING_TEMPLATE_MESSAGE.format(radius=radius, path=path)
  return None


RadiusResult = collections.namedtuple(
    "RadiusResult", ["radius", "rc", "out_path", "unmatched_path", "report_path", "stderr"])


def run_radius(binary, targets, radius, template_file, workdir, verbose, extra_args):
  """Runs retrosynthesis at one radius and returns a RadiusResult."""
  out_path = os.path.join(workdir, "out_r%d.txt" % radius)
  unmatched_path = os.path.join(workdir, "unmatched_r%d.smi" % radius)
  report_path = os.path.join(workdir, "report_r%d.tsv" % radius)
  err_path = os.path.join(workdir, "err_r%d.txt" % radius)

  command = [
      binary, "-S", "-s", "-R", str(radius),
      "-I", template_file,
      "-P", "UST:AZUCORS", "-u", "reac", "-X", "smirks", "-X", "nsmfp",
      "-X", "report=" + report_path,
      "-U", unmatched_path,
  ] + extra_args + [targets]
  with open(out_path, "w") as out, open(err_path, "w") as err:
    completed = subprocess.run(command, stdout=out, stderr=err, check=False)

  with open(err_path) as f:
    stderr_text = f.read()
  if verbose and stderr_text:
    sys.stderr.write(stderr_text)

  if not os.path.exists(unmatched_path):
    open(unmatched_path, "w").close()

  return RadiusResult(radius, completed.returncode, out_path, unmatched_path,
                      report_path, stderr_text)


def read_report(path):
  """Returns (molecules, matched) for each radius row of a -X report=<fname> file.

  The final "any" row is not returned.
  """
  rows = []
  with open(path) as f:
    next(f)  # header
    for line in f:
      fields = line.rstrip("\n").split("\t")
      if fields[0] == "any":
        continue
      rows.append((int(fields[0]), int(fields[1]), int(fields[2])))
  return rows


def summary_table(results, unmatched_total):
  """Lines for the -v summary: one row per radius, then a total row."""
  lines = ["%-8s %10s %10s %10s" % ("radius", "molecules", "matched", "unmatched")]
  molecules = None
  for result in results:
    for radius, read, matched in read_report(result.report_path):
      lines.append("%-8s %10d %10d %10d" % (radius, read, matched, read - matched))
      molecules = read
  if molecules is not None:
    lines.append("%-8s %10d %10d %10d" % ("total", molecules,
                                          molecules - unmatched_total, unmatched_total))
  return lines


def unmatched_molecules(unmatched_paths_in_radius_order):
  """Lines (smiles name) that appear in every radius's unmatched file.

  Counts are kept as multisets, so duplicate names and duplicate lines are
  handled without any uniqueness requirement. Output follows the input order,
  taken from the first radius's file.
  """
  counters = []
  for path in unmatched_paths_in_radius_order:
    with open(path) as f:
      counters.append(collections.Counter(line.rstrip("\n") for line in f))

  common = counters[0]
  for counter in counters[1:]:
    common = common & counter

  lines = []
  remaining = collections.Counter(common)
  with open(unmatched_paths_in_radius_order[0]) as f:
    for line in f:
      line = line.rstrip("\n")
      if remaining[line] > 0:
        remaining[line] -= 1
        lines.append(line)
  return lines


def main(argv):
  args = parse_args(argv)

  radii = sorted(set(args.radii))
  if not radii:
    sys.stderr.write("retrosynthesis_driver: no radii given\n")
    return 1

  if args.min_support < 1:
    sys.stderr.write("retrosynthesis_driver: min-support must be at least 1\n")
    return 1

  message = check_templates(args.template_dir, args.set, args.min_support, radii)
  if message is not None:
    sys.stderr.write(message + "\n")
    return 1

  binary = find_binary(args.binary)
  if binary is None:
    sys.stderr.write("retrosynthesis_driver: cannot find retrosynthesis; "
                     "use -b or set LILLYMOL_HOME\n")
    return 1

  if not os.path.isfile(args.targets):
    sys.stderr.write("retrosynthesis_driver: no targets file %s\n" % args.targets)
    return 1

  extra_args = [] if args.exact_connections else ["-X", "relaxncon"]
  extra_args += list(args.retro_args)
  if args.matched is not None:
    extra_args += ["-X", "matched=%d" % args.matched]
  if args.min_change:
    extra_args += ["-X", "minchange=%d" % args.min_change]

  jobs = args.jobs if args.jobs else len(radii)
  start = time.time()
  if args.verbose:
    sys.stderr.write("retrosynthesis_driver: searching radii %s across %d threads\n"
                     % (",".join(str(r) for r in radii), jobs))

  with tempfile.TemporaryDirectory(prefix="retro_driver_") as workdir:
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
      futures = [pool.submit(run_radius, binary, args.targets, radius,
                             template_path(args.template_dir, args.set, args.min_support,
                                           radius),
                             workdir, args.verbose,
                             extra_args)
                 for radius in radii]
      results = [future.result() for future in futures]

    failures = [(r.radius, r.rc, r.stderr) for r in results if r.rc != 0]
    if failures:
      for radius, rc, stderr in failures:
        sys.stderr.write("retrosynthesis_driver: radius %d exited with status %d\n"
                         % (radius, rc))
        if stderr:
          sys.stderr.write(stderr)
      return 1

    for result in results:
      with open(result.out_path) as f:
        shutil.copyfileobj(f, sys.stdout)
    sys.stdout.flush()

    lines = unmatched_molecules([r.unmatched_path for r in results])
    if args.unmatched is not None:
      with open(args.unmatched, "w") as f:
        for line in lines:
          f.write(line + "\n")

    if args.verbose:
      for line in summary_table(results, len(lines)):
        sys.stderr.write("retrosynthesis_driver: " + line + "\n")

  if args.verbose:
    sys.stderr.write("retrosynthesis_driver: radii %s, jobs %d, %.1f seconds\n"
                     % (" ".join(str(r) for r in radii), jobs, time.time() - start))
    if args.unmatched is not None:
      sys.stderr.write("retrosynthesis_driver: %d unmatched molecules written to %s\n"
                       % (len(lines), args.unmatched))

  return 0


if __name__ == "__main__":
  sys.exit(main(sys.argv[1:]))
