// Estimate diversity by uniformly sampling distances between distinct records.
#include <chrono>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <memory>

#include "Foundational/cmdline/cmdline.h"
#include "Foundational/data_source/iwstring_data_source.h"
#include "Foundational/iw_tdt/iw_tdt.h"
#include "Foundational/iwmisc/misc.h"

#include "gfp.h"
#include "internal_diversity.h"

#include "fmt/format.h"

namespace {
using internal_diversity::Criterion;
using internal_diversity::Options;
using internal_diversity::Result;
using internal_diversity::Stop;
using std::cerr;
using Pool = std::unique_ptr<IW_General_Fingerprint[]>;

void
Usage(int rc) {
// clang-format off
#if defined(GIT_HASH) && defined(TODAY)
  cerr << __FILE__ << " compiled " << TODAY << " git hash " << GIT_HASH << '\n';
#else
  cerr << __FILE__ << " compiled " << __DATE__ << " " << __TIME__ << '\n';
#endif
  // clang-format on
  // clang-format off
  cerr << "Estimate internal diversity from uniform pairwise GFP distances\n"
       << "Usage: gfp_internal_diversity [options] collection.gfp ...\n"
       << " -s <n>         allocate/read up to n fingerprints; required for "
          "stdin/multiple files\n"
       << " -M mean|distribution  stopping criterion (default mean)\n"
       << " -a <tol>       absolute error tolerance (mean .001; distribution .01)\n"
       << " -c <confidence> confidence in (0,1), default .95\n"
       << " -n <n>         minimum sampled comparisons, default 10000\n"
       << " -N <n>         maximum comparisons, default 1000000\n"
       << " -T <distance>  cap distances at this value (0,1], default 1\n"
       << " -h <threads>   OpenMP threads, default 1\n"
       << " -S <file>      optional histogram CSV (- means stdout, summary to stderr)\n"
       << " -q             output just the mean (otherwise a summary CSV)\n"
       << " -F/-P/-Q       standard GFP component, property and metric options\n"
       << " -Y ...         miscellaneous options; -Y help for details\n"
       << " -v             report loading/computation times and stopping reason\n"
       << "Confidence accounts for repeated checks; maximum-budget results may\n"
       << "not have reached tolerance. Records, including duplicates, are retained.\n";
  // clang-format on

  std::exit(rc);
}

void
MiscellaneousHelp(int rc) {
  cerr << "Miscellaneous options (repeat -Y for each setting):\n"
       << " -Y tag=<tag>   identifier tag, default PCN (also used for counting)\n"
       << " -Y seed=<n>    random seed, default 5489; zero is allowed\n"
       << " -Y batch=<n>   total comparisons between checks, default 10000\n"
       << " -Y exact=<n>   enumerate all pairs if <= n and <= -N, default 1000000\n"
       << "               exact=0 forces sampling with replacement\n"
       << " -Y bins=<n>    histogram bins, default 1000; requires -S\n";
  std::exit(rc);
}

bool
MiscellaneousOptions(Command_Line& cl, Options& options, IWString& identifier_tag) {
  if (cl.option_present('S')) {
    options._bins = 1000;
  }
  const_IWSubstring setting;
  for (int i = 0; cl.value('Y', setting, i); ++i) {
    const_IWSubstring value(setting);
    const int equals = value.index('=');
    if (equals < 0) {
      cerr << "Expected -Y name=value, got '" << setting << "'; use -Y help\n";
      return false;
    }
    value.remove_leading_chars(equals + 1);
    bool valid = false;
    if (setting.starts_with("tag=")) {
      valid = !value.empty();
      if (valid) {
        identifier_tag = value;
      }
    } else if (setting.starts_with("seed=")) {
      valid = value.numeric_value(options._seed);
    } else if (setting.starts_with("batch=")) {
      valid = value.numeric_value(options._batch) && options._batch > 0;
    } else if (setting.starts_with("exact=")) {
      valid = value.numeric_value(options._exact_limit);
    } else if (setting.starts_with("bins=")) {
      if (!cl.option_present('S')) {
        cerr << "-Y bins requires histogram output (-S)\n";
        return false;
      }
      valid = value.numeric_value(options._bins) && options._bins > 0;
    } else {
      cerr << "Unknown -Y setting '" << setting << "'; use -Y help\n";
      return false;
    }
    if (!valid) {
      cerr << "Invalid -Y setting '" << setting << "'; use -Y help\n";
      return false;
    }
  }
  return true;
}

template <typename T>
bool
ReadOption(Command_Line& cl, char flag, T& destination) {
  if (!cl.option_present(flag) || cl.value(flag, destination)) {
    return true;
  }
  cerr << "Invalid value for -" << flag << '\n';
  return false;
}

bool
Configure(Command_Line& cl, Options& options, IWString& identifier_tag) {
  if (cl.option_present('M')) {
    const_IWSubstring mode = cl.string_value('M');
    if (mode == "distribution") {
      options._criterion = Criterion::kDistribution;
      options._tolerance = 0.01;
    } else if (mode != "mean") {
      cerr << "-M must be mean or distribution\n";
      return false;
    }
  }
  if (!ReadOption(cl, 'a', options._tolerance) ||
      !ReadOption(cl, 'c', options._confidence) ||
      !ReadOption(cl, 'n', options._minimum) || !ReadOption(cl, 'N', options._maximum) ||
      !ReadOption(cl, 'T', options._cap) || !ReadOption(cl, 'h', options._threads)) {
    return false;
  }
  if (!MiscellaneousOptions(cl, options, identifier_tag)) {
    return false;
  }
  if (!options.Valid()) {
    cerr << "Require 2 <= minimum <= maximum, positive batch/threads/tolerance,\n"
         << "0 < confidence < 1, and 0 < cap <= 1\n";
    return false;
  }
  return true;
}

bool
ReadFingerprints(iwstring_data_source& input, IW_General_Fingerprint* pool,
                 uint32_t capacity, uint32_t& size, bool limit_specified) {
  IW_TDT tdt;
  // An explicit -s is a reading limit. With automatic sizing, also read through
  // EOF so that an incomplete trailing record cannot be silently ignored.
  while (!limit_specified || size < capacity) {
    if (!tdt.next(input)) {
      if (tdt.rawdata().length() != 0 || (!input.good() && !input.eof())) {
        cerr << "Incomplete or unreadable fingerprint record\n";
        return false;
      }
      return true;
    }
    if (size == capacity) [[unlikely]] {
      cerr << "More fingerprints than counted in the input file\n";
      return false;
    }
    IW_General_Fingerprint& fp = pool[size];
    int fatal = 0;
    if (!fp.construct_from_tdt(tdt, fatal)) {
      cerr << "Invalid fingerprint at line " << input.lines_read() << '\n';
      return false;
    }
    // Check the inferred layout once; subsequent records are expected to have
    // the same components, as in other GFP tools.
    if (size == 0 && !fp.HasComponents()) {
      cerr << "No fingerprint components found\n";
      return false;
    }
    ++size;
  }
  return true;
}

bool
ReadPool(Command_Line& cl, const IWString& identifier_tag, Pool& pool, uint32_t& size) {
  const bool limit_specified = cl.option_present('s');
  uint32_t capacity = 0;
  if (limit_specified) {
    if (!cl.value('s', capacity) || capacity < 2) {
      cerr << "-s must specify at least two fingerprints\n";
      return false;
    }
  } else if (cl.number_elements() > 1 || IWString(cl[0]) == "-") {
    cerr << "Must specify -s <n> for multiple input files or standard input\n";
    return false;
  }

  iwstring_data_source input(cl[0]);
  if (!input.good()) {
    cerr << "Cannot open fingerprint file '" << cl[0] << "'\n";
    return false;
  }
  if (!limit_specified) {
    const uint64_t count = input.count_records_starting_with(identifier_tag);
    if (count < 2 || count > std::numeric_limits<uint32_t>::max()) {
      cerr << "Cannot size the pool from '" << cl[0]
           << "': need at least two fingerprints; specify -s for non-seekable input\n";
      return false;
    }
    capacity = count;
  }

  pool = std::make_unique<IW_General_Fingerprint[]>(capacity);
  if (!ReadFingerprints(input, pool.get(), capacity, size, limit_specified)) {
    cerr << "Cannot read fingerprints from '" << cl[0] << "'\n";
    return false;
  }
  for (int i = 1; i < cl.number_elements() && size < capacity; ++i) {
    iwstring_data_source next_input(cl[i]);
    if (!next_input.good()) {
      cerr << "Cannot open fingerprint file '" << cl[i] << "'\n";
      return false;
    }
    if (!ReadFingerprints(next_input, pool.get(), capacity, size, limit_specified)) {
      cerr << "Cannot read fingerprints from '" << cl[i] << "'\n";
      return false;
    }
  }
  return true;
}

const char*
StopName(Stop stop) {
  switch (stop) {
    case Stop::kExact:
      return "exact";
    case Stop::kConverged:
      return "converged";
    case Stop::kMaximum:
      return "maximum";
    default:
      return "invalid";
  }
}

// All floating output uses the same platform-independent decimal formatter.
void
AppendNumber(double value, IWString& buffer) {
  // fmt uses the same portable formatter as Fraction_as_String, retaining double
  // precision and scientific notation for very small tolerances/error bounds.
  buffer << fmt::format("{:.8g}", value);
}

bool
WriteHistogram(IWString filename, const Options& options, const Result& result) {
  IWString_and_File_Descriptor output;
  if (!output.open(filename)) {
    cerr << "Cannot open histogram '" << filename << "'\n";
    return false;
  }
  output << "upper_distance,count,fraction,cumulative_fraction\n";
  uint64_t cumulative = 0;
  const double n = result._stats._distances.n();
  for (int i = 0; i < options._bins; ++i) {
    const uint64_t count = result._stats._histogram[i];
    cumulative += count;
    IWString line;
    AppendNumber(options._cap * (i + 1) / options._bins, line);
    line << ',' << count << ',';
    AppendNumber(count / n, line);
    line << ',';
    AppendNumber(cumulative / n, line);
    output << line << '\n';
    if (!output.write_if_buffer_holds_more_than(32768)) {
      return false;
    }
  }
  return output.flush();
}

void
WriteSummary(uint32_t n, const Options& options, const Result& result, bool quiet,
             bool histogram_stdout) {
  std::ostream& output = histogram_stdout ? cerr : std::cout;
  IWString line;
  if (quiet) {
    AppendNumber(result._stats._distances.average(), line);
    output << line << '\n';
    output.flush();
    return;
  }
  output << "molecules,comparisons,mean,mean_error,cdf_error,capped_fraction,"
            "method,stop,threads,seed,cap,tolerance,confidence,checks\n";
  line << n << ',' << result._stats._distances.n() << ',';
  AppendNumber(result._stats._distances.average(), line);
  line << ',';
  AppendNumber(result._mean_error, line);
  line << ',';
  AppendNumber(result._cdf_error, line);
  line << ',';
  AppendNumber(static_cast<double>(result._stats._capped) / result._stats._distances.n(),
               line);
  line << ',' << (result._stop == Stop::kExact ? "exact" : "sampled") << ','
       << StopName(result._stop) << ',' << result._threads << ',' << options._seed << ',';
  AppendNumber(options._cap, line);
  line << ',';
  AppendNumber(options._tolerance, line);
  line << ',';
  AppendNumber(options._confidence, line);
  line << ',' << result._checks;
  output << line << '\n';
  output.flush();
}

int
Main(int argc, char** argv) {
  Command_Line cl(argc, argv, "vs:M:a:c:n:N:T:h:S:qF:P:Q:Y:");
  DisplayDashHelpIfRequested(cl, 'Y', MiscellaneousHelp);
  if (cl.unrecognised_options_encountered() || cl.empty()) {
    Usage(1);
  }
  Options options;
  IWString identifier_tag("PCN<");
  if (!Configure(cl, options, identifier_tag)) {
    return 1;
  }
  const int verbose = cl.option_count('v');
  if (!initialise_fingerprints(cl, verbose)) {
    return 1;
  }
  if (!identifier_tag.ends_with('<')) {
    identifier_tag += '<';
  }
  set_identifier_tag(identifier_tag);
  IWString histogram;
  if (cl.option_present('S')) {
    cl.value('S', histogram);
    if (histogram.empty()) {
      cerr << "Histogram filename cannot be empty\n";
      return 1;
    }
    if (histogram != "-") {
      for (const char* input : cl) {
        if (IWString(input) == "-") {
          continue;
        }
        const auto same = iwmisc::SameFile(histogram, IWString(input));
        if (!same || *same) {
          cerr << "Histogram would overwrite input, or comparison failed: '" << input
               << "'\n";
          return 1;
        }
      }
    }
  }
  const auto start = std::chrono::steady_clock::now();
  Pool pool;
  uint32_t pool_size = 0;
  if (!ReadPool(cl, identifier_tag, pool, pool_size)) {
    return 1;
  }
  if (pool_size < 2) {
    cerr << "Need at least two fingerprints\n";
    return 1;
  }
  const auto loaded = std::chrono::steady_clock::now();
  omp_set_dynamic(0);
  Result result = internal_diversity::Compute(
      pool_size, options,
      [&pool](uint32_t i, uint32_t j) { return 1.0 - pool[i].tanimoto(pool[j]); });
  const auto finished = std::chrono::steady_clock::now();
  if (result._stop == Stop::kInvalid) {
    cerr << "Invalid distance: require a symmetric GFP similarity in [0,1]\n";
    return 1;
  }
  if (result._stop == Stop::kMaximum) {
    cerr << "Maximum comparison budget reached before the requested tolerance\n";
  }
  if (!histogram.empty() && !WriteHistogram(histogram, options, result)) {
    cerr << "Failed writing histogram\n";
    return 1;
  }
  WriteSummary(pool_size, options, result, cl.option_present('q'), histogram == "-");
  if (verbose) {
    cerr << "Read " << pool_size << " fingerprints in "
         << std::chrono::duration<double>(loaded - start).count() << " seconds; "
         << result._stats._distances.n() << " comparisons in "
         << std::chrono::duration<double>(finished - loaded).count() << " seconds\n"
         << "Stopped: " << StopName(result._stop) << ", " << result._threads
         << " threads, seed " << options._seed << '\n';
  }
  return (histogram == "-" ? std::cout.good() && cerr.good() : std::cout.good()) ? 0 : 1;
}
}  // namespace

int
main(int argc, char** argv) {
  return Main(argc, argv);
}
