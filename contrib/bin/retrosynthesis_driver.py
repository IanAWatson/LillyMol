#!/usr/bin/env python3
"""Runs retrosynthesis over a set of radius specific template files.

Usage:
  retrosynthesis_driver.py -s SET [-S MIN_SUPPORT] [-r RADII] [-t TEMPLATE_DIR]
                           [-U UNMATCHED] [-thr N] [-tmpdir DIR] [-b RETROSYNTHESIS]
                           [-v] targets.smi

Every option also has a long form: --set, --min-support, --radii,
--template-dir, --unmatched, --threads (or -j, --jobs), --tmpdir, --binary,
--verbose, --retro-args, --matched, --min-change, --exact-connections.

The target atoms matched by each template are labelled with an isotope in the
SMIRKS records (retrosynthesis -X matched=ISO). The label is on by default,
with isotope 1. --matched=ISO uses a different isotope.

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
With -thr, each process applies --retro-args separately to its own part of the
targets file, so 'do=' limits each part, not the whole file.

The targets file is passed straight through to retrosynthesis. Molecules
must already carry names; retrosynthesis reports and stops on unnamed input.
Names need not be unique.

For each radius R, the template file TEMPLATE_DIR/selected_SET_sS_rR.rsmi is
used. SET is the collection name (-s) and S the minimum support (-S, default 2).
These are the files written by contrib/admin/retrosynthesis/make_templates.sh;
see data/retrosynthesis/README.md.

Without -thr the radii run in parallel, one process per radius. With -thr N
the work is divided among N processes:

  - If N is at most the number of radii, each radius is one task, and at
    most N tasks run at once.
  - If N is more than the number of radii, N must be a multiple of the
    number of radii. Each radius is split into N/R parts, at line starts in
    the targets file, and each part is one task. At most N tasks run at once.

The targets file must be a named file, not standard input, when -thr is used.
Output is written to stdout in radius order, and within each radius in input
order, so the output is the same as without -thr. -v prints a line as each
task finishes.

A molecule is unmatched if it produced no decomposition at any radius. If -U
is given, those molecules are written to that file as "smiles name" lines, in
input order.

Temporary files are written to the current directory, or to the directory
given by -tmpdir. They are removed when the run succeeds. If a task fails, the
other tasks are stopped, the message names the log file of the failed task,
and the temporary files are kept for inspection.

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
import threading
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


def parse_threads(text):
  try:
    value = int(text)
  except ValueError:
    raise argparse.ArgumentTypeError("threads must be a positive whole number: %s" % text)
  if value <= 0:
    raise argparse.ArgumentTypeError("threads must be a positive whole number: %s" % text)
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
  parser.add_argument("-thr", "--threads", "-j", "--jobs", dest="threads",
                      type=parse_threads, default=None, metavar="N",
                      help="number of processes to use. Without this the radii run in "
                      "parallel, one process each. If N is more than the number of radii "
                      "it must be a multiple of it. -j is an alias")
  parser.add_argument("-tmpdir", "--tmpdir", metavar="DIR",
                      help="directory for temporary files, default: the current directory")
  parser.add_argument("-b", "--binary", default=None,
                      help="retrosynthesis executable, default: the bazel build under "
                      "LILLYMOL_HOME, else retrosynthesis on PATH")
  parser.add_argument("-v", "--verbose", action="store_true",
                      help="print a summary, a line for each finished task, and "
                      "retrosynthesis messages to stderr")
  parser.add_argument("-c", "--min-change", type=parse_min_change, default=None,
                      metavar="N",
                      help="skip reactions with fewer than N changed atoms, not counting "
                      "atoms that disappear")
  parser.add_argument("-m", "--matched", type=parse_isotope, default=1, metavar="ISO",
                      help="label atoms matched by the template with isotope ISO in the "
                      "SMIRKS records; default: %(default)s")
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


def chunk_ranges(path, chunks):
  """Splits the file into at most chunks parts, each starting at a line start.

  Returns a list of (start, stop) byte offsets for -i seek= and -i stop=.
  stop is None for the last part, which runs to the end of the file. A part
  that would be empty is dropped, so a small file may give fewer parts.
  """
  if chunks <= 1:
    return [(0, None)]
  size = os.path.getsize(path)
  starts = [0]
  with open(path, "rb") as f:
    for i in range(1, chunks):
      f.seek(i * size // chunks)
      f.readline()  # Move to the start of the next line.
      position = f.tell()
      if starts[-1] < position < size:
        starts.append(position)
  ranges = []
  for k, start in enumerate(starts):
    stop = starts[k + 1] if k + 1 < len(starts) else None
    ranges.append((start, stop))
  return ranges


TaskFiles = collections.namedtuple("TaskFiles", ["out", "unmatched", "report", "err"])

TaskOutcome = collections.namedtuple(
    "TaskOutcome", ["radius", "chunk", "rc", "seconds", "files"])


def task_files(workdir, radius, chunk):
  stem = os.path.join(workdir, "r%d_c%d" % (radius, chunk))
  return TaskFiles(stem + ".out", stem + ".unmatched.smi", stem + ".report.tsv",
                   stem + ".err")


class Runner:
  """Starts retrosynthesis processes, and stops those still running on request."""

  def __init__(self):
    self._lock = threading.Lock()
    self._procs = set()
    self._aborted = False

  def run(self, command, files):
    """Returns the exit status, or None if the run was abandoned before it started."""
    with self._lock:
      if self._aborted:
        return None
      with open(files.out, "w") as out, open(files.err, "w") as err:
        proc = subprocess.Popen(command, stdout=out, stderr=err)
      self._procs.add(proc)
    rc = proc.wait()
    with self._lock:
      self._procs.discard(proc)
    return rc

  def abort(self):
    """Stops further starts, and terminates the processes that are running."""
    with self._lock:
      self._aborted = True
      for proc in self._procs:
        if proc.poll() is None:
          proc.terminate()


def run_task(runner, binary, targets, radius, chunk, template_file, byte_range,
             workdir, extra_args):
  """Runs retrosynthesis on one part of the targets file at one radius."""
  files = task_files(workdir, radius, chunk)
  start, stop = byte_range
  command = [
      binary, "-S", "-s", "-R", str(radius),
      "-I", template_file,
      "-P", "UST:AZUCORS", "-u", "reac", "-X", "smirks", "-X", "nsmfp",
      "-X", "report=" + files.report,
      "-U", files.unmatched,
  ]
  if start > 0:
    command += ["-i", "seek=%d" % start]
  if stop is not None:
    command += ["-i", "stop=%d" % stop]
  command += extra_args + [targets]

  began = time.time()
  rc = runner.run(command, files)
  if rc is not None and not os.path.exists(files.unmatched):
    open(files.unmatched, "w").close()
  return TaskOutcome(radius, chunk, rc, time.time() - began, files)


def read_report(path):
  """Returns (radius, molecules, matched) for each radius row of a -X report=<fname> file.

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


def merge_reports(paths):
  """Sums the report rows of several parts. Returns {radius: (molecules, matched)}."""
  merged = collections.OrderedDict()
  for path in paths:
    for radius, molecules, matched in read_report(path):
      old_molecules, old_matched = merged.get(radius, (0, 0))
      merged[radius] = (old_molecules + molecules, old_matched + matched)
  return merged


def summary_table(merged, unmatched_total):
  """Lines for the -v summary: one row per radius, then a total row."""
  lines = ["%-8s %10s %10s %10s" % ("radius", "molecules", "matched", "unmatched")]
  molecules = None
  for radius, (read, matched) in merged.items():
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

  if args.targets == "-":
    sys.stderr.write("retrosynthesis_driver: standard input cannot be used; "
                     "give a targets file\n")
    return 1

  if not os.path.isfile(args.targets):
    sys.stderr.write("retrosynthesis_driver: no targets file %s\n" % args.targets)
    return 1

  if args.threads is not None and args.threads > len(radii) and \
     args.threads % len(radii) != 0:
    sys.stderr.write("retrosynthesis_driver: -thr %d is more than the %d radii, so it "
                     "must be a multiple of the number of radii\n"
                     % (args.threads, len(radii)))
    return 1

  tmpdir = args.tmpdir if args.tmpdir is not None else os.getcwd()
  if not os.path.isdir(tmpdir):
    sys.stderr.write("retrosynthesis_driver: no temporary directory %s\n" % tmpdir)
    return 1

  extra_args = [] if args.exact_connections else ["-X", "relaxncon"]
  extra_args += list(args.retro_args)
  extra_args += ["-X", "matched=%d" % args.matched]
  if args.min_change:
    extra_args += ["-X", "minchange=%d" % args.min_change]

  # Without -thr each radius is one process. With -thr N and N more than the
  # radii, each radius is split into N / radii parts.
  workers = args.threads if args.threads is not None else len(radii)
  parts_per_radius = 1
  if args.threads is not None and args.threads > len(radii):
    parts_per_radius = args.threads // len(radii)
  ranges = chunk_ranges(args.targets, parts_per_radius)

  start = time.time()
  if args.verbose:
    sys.stderr.write("retrosynthesis_driver: radii %s, %d tasks, at most %d running at once\n"
                     % (",".join(str(r) for r in radii), len(radii) * len(ranges), workers))

  workdir = tempfile.mkdtemp(prefix=".retro_driver_", dir=tmpdir)
  runner = Runner()
  outcomes = {}
  failure = None
  with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
    futures = [pool.submit(run_task, runner, binary, args.targets, radius, chunk,
                           template_path(args.template_dir, args.set, args.min_support,
                                         radius),
                           byte_range, workdir, extra_args)
               for radius in radii
               for chunk, byte_range in enumerate(ranges)]
    for future in concurrent.futures.as_completed(futures):
      outcome = future.result()
      if outcome.rc is None:
        continue  # Abandoned because another task failed.
      outcomes[(outcome.radius, outcome.chunk)] = outcome
      if args.verbose:
        sys.stderr.write("retrosynthesis_driver: radius %d part %d of %d finished, "
                         "status %d, %.1f seconds\n"
                         % (outcome.radius, outcome.chunk + 1, len(ranges), outcome.rc,
                            outcome.seconds))
        with open(outcome.files.err) as f:
          sys.stderr.write(f.read())
      if outcome.rc != 0 and failure is None:
        failure = outcome
        runner.abort()

  if failure is not None:
    sys.stderr.write("retrosynthesis_driver: radius %d part %d of %d exited with status %d; "
                     "see the log file %s\n"
                     % (failure.radius, failure.chunk + 1, len(ranges), failure.rc,
                        failure.files.err))
    sys.stderr.write("retrosynthesis_driver: temporary files kept in %s\n" % workdir)
    return 1

  for radius in radii:
    for chunk in range(len(ranges)):
      with open(outcomes[(radius, chunk)].files.out) as f:
        shutil.copyfileobj(f, sys.stdout)
  sys.stdout.flush()

  # Unmatched molecules are merged per radius, then compared across radii as before.
  radius_unmatched = []
  for radius in radii:
    merged_path = os.path.join(workdir, "unmatched_r%d.smi" % radius)
    with open(merged_path, "w") as merged:
      for chunk in range(len(ranges)):
        with open(outcomes[(radius, chunk)].files.unmatched) as f:
          shutil.copyfileobj(f, merged)
    radius_unmatched.append(merged_path)
  lines = unmatched_molecules(radius_unmatched)
  if args.unmatched is not None:
    with open(args.unmatched, "w") as f:
      for line in lines:
        f.write(line + "\n")

  reports = [outcomes[(radius, chunk)].files.report
             for radius in radii for chunk in range(len(ranges))]
  if args.verbose:
    for line in summary_table(merge_reports(reports), len(lines)):
      sys.stderr.write("retrosynthesis_driver: " + line + "\n")

  shutil.rmtree(workdir, ignore_errors=True)

  if args.verbose:
    sys.stderr.write("retrosynthesis_driver: radii %s, %d tasks, %d at most at once, "
                     "%.1f seconds\n"
                     % (" ".join(str(r) for r in radii), len(radii) * len(ranges),
                        workers, time.time() - start))
    if args.unmatched is not None:
      sys.stderr.write("retrosynthesis_driver: %d unmatched molecules written to %s\n"
                       % (len(lines), args.unmatched))

  return 0


if __name__ == "__main__":
  sys.exit(main(sys.argv[1:]))
