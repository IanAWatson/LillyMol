// Compare a streamed query collection with a stored reference collection.
// Stop using query-level uncertainty, never treating shared-query distances as
// independent evidence about the query population.
#include <omp.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <memory>
#include <random>
#include <vector>

#include "Foundational/accumulator/accumulator.h"
#include "Foundational/cmdline/cmdline.h"
#include "Foundational/data_source/iwstring_data_source.h"
#include "Foundational/iw_tdt/iw_tdt.h"
#include "Foundational/iwmisc/misc.h"

#include "diversity_sampling.h"
#include "gfp_standard.h"

#include "fmt/format.h"
#include "re2/re2.h"

namespace gfp_compare_collections {
using std::cerr;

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
  cerr << R"(Compare a streamed query collection with stored reference fingerprints.
Requires standard MPR/FPIW/FPMK/FPMK2 fingerprints and randomised query order.
Stops when query-level uncertainty reaches tolerance, at EOF, or at -N queries.

 -p <file>      reference fingerprint file
 -s <n>         read at most the first n references; excess capacity is harmless
 -k <n|all>     references compared per query, default 256; small sets use all
 -M mean|distribution  stopping criterion, default distribution
 -a <tol>       absolute error tolerance (mean .001; distribution .01)
 -c <level>     confidence level in (0,1), default .95
 -f <n>         first check/minimum queries, at least 10, default 1000
 -n <n>         queries between checks, default 1000
 -N <n>         optional maximum queries, at least -f
 -T <distance>  cap distances at this value in (0,1], default 1
 -S <stem>      histogram snapshots <stem>0.csv, <stem>1.csv, ...
 -h <threads>   OpenMP threads, default 1
 -Y ...         miscellaneous options; -Y help for details
 -v             timing and checkpoint diagnostics
A final summary CSV is written to stdout. EOF/maximum need not mean convergence.
)";
  // clang-format on

  std::exit(rc);
}

void
MiscellaneousHelp(int rc) {
  cerr << "Miscellaneous settings (repeat -Y for each):\n"
       << " -Y seed=<n>    random seed, default 5489; zero is allowed\n"
       << " -Y batch=<n>   query batch size, default 256; positive\n"
       << " -Y bins=<n>    histogram intervals plus a zero-distance bin, default 1000\n";
  std::exit(rc);
}

enum class Stop { kRunning, kConverged, kMaximum, kEof, kExact };

const char*
StopName(Stop stop) {
  switch (stop) {
    case Stop::kConverged:
      return "converged";
    case Stop::kMaximum:
      return "maximum";
    case Stop::kEof:
      return "eof";
    case Stop::kExact:
      return "exact";
    default:
      return "running";
  }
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

class Options {
 private:
  int _verbose = 0;
  int _threads = 1;
  uint64_t _fingerprints_read = 0;
  uint64_t _comparisons = 0;
  uint64_t _capped = 0;
  double _max_distance = 1.0;
  uint64_t _next_sample = 1000;
  uint64_t _sample_interval = 1000;
  uint64_t _maximum_queries = std::numeric_limits<uint64_t>::max();
  uint64_t _checks = 0;
  uint64_t _last_checked = 0;
  double _mean_error = 1.0;
  double _cdf_error = 1.0;
  double _tolerance = .01;
  double _confidence = .95;
  bool _mean_mode = false;
  bool _exhaustive = false;
  uint32_t _references_per_query = 256;
  uint64_t _seed = 5489;
  uint32_t _batch_size = 256;
  int _bins = 1000;
  std::unique_ptr<GFP_Standard[]> _fp;
  uint32_t _number_fingerprints = 0;
  int _iw_index = -1;
  int _mk_index = -1;
  int _mk2_index = -1;
  IWString _stem;
  IWString _reference_fname;
  IWString _query_fname;
  uint64_t _next_fname_index = 0;
  uint64_t _last_written_fingerprints = 0;
  std::vector<uint64_t> _histogram;
  Accumulator<double> _query_means;
  Stop _stop = Stop::kRunning;
  double _read_seconds = 0;
  double _process_seconds = 0;

  int InitialiseFingerprintLayout(const IW_General_Fingerprint& gfp);
  int ReadFingerprint(IW_TDT& tdt, GFP_Standard& destination,
                      bool initialise_layout = false);
  int ReadComparisonSet(IWString& fname);
  int ReadComparisonSet(iwstring_data_source& input, bool limited);
  int Process(iwstring_data_source& input);
  int ProcessBatch(const GFP_Standard* queries, uint32_t n);
  int MiscellaneousOptions(Command_Line& cl);
  int WriteDistribution();
  int CheckUncertainty(bool allow_stop);

 public:
  int Initialise(Command_Line& cl);
  int Process(const char* fname);
  int Report(std::ostream& output) const;
};

int
Options::MiscellaneousOptions(Command_Line& cl) {
  const_IWSubstring setting;
  for (int i = 0; cl.value('Y', setting, i); ++i) {
    const int equals = setting.index('=');
    if (equals < 0) {
      cerr << "Expected -Y name=value; use -Y help\n";
      return 0;
    }
    const_IWSubstring value(setting);
    value.remove_leading_chars(equals + 1);
    bool valid = false;
    if (setting.starts_with("seed=")) {
      valid = value.numeric_value(_seed);
    } else if (setting.starts_with("batch=")) {
      valid = value.numeric_value(_batch_size) && _batch_size > 0;
    } else if (setting.starts_with("bins=")) {
      valid = value.numeric_value(_bins) && _bins > 0 &&
              _bins < std::numeric_limits<int>::max();
    }
    if (!valid) {
      cerr << "Invalid miscellaneous setting '" << setting << "'; use -Y help\n";
      return 0;
    }
  }
  return 1;
}

int
Options::Initialise(Command_Line& cl) {
  _verbose = cl.option_count('v');
  if (cl.option_present('M')) {
    const_IWSubstring mode = cl.string_value('M');
    if (mode == "mean") {
      _mean_mode = true;
      _tolerance = .001;
    } else if (mode != "distribution") {
      cerr << "-M must be mean or distribution\n";
      return 0;
    }
  }
  if (!ReadOption(cl, 'a', _tolerance) || !ReadOption(cl, 'c', _confidence) ||
      !ReadOption(cl, 'f', _next_sample) || !ReadOption(cl, 'n', _sample_interval) ||
      !ReadOption(cl, 'N', _maximum_queries) || !ReadOption(cl, 'T', _max_distance) ||
      !ReadOption(cl, 'h', _threads) || !MiscellaneousOptions(cl)) {
    return 0;
  }
  if (!(_tolerance > 0 && _confidence > 0 && _confidence < 1 && _next_sample >= 10 &&
        _sample_interval > 0 && _maximum_queries >= _next_sample && _max_distance > 0 &&
        _max_distance <= 1 && _threads > 0)) {
    cerr << "Require positive tolerance/interval/threads, 0 < confidence < 1,\n"
         << "0 < cap <= 1, and 10 <= minimum queries <= maximum queries\n";
    return 0;
  }
  if (cl.option_present('k')) {
    const_IWSubstring k = cl.string_value('k');
    if (k == "all") {
      _references_per_query = 0;
    } else if (!k.numeric_value(_references_per_query) || _references_per_query == 0) {
      cerr << "-k must be a positive number or 'all'\n";
      return 0;
    }
  }
  if (cl.option_present('s') &&
      (!cl.value('s', _number_fingerprints) || _number_fingerprints == 0)) {
    cerr << "Reference count (-s) must be positive\n";
    return 0;
  }
  cl.value('S', _stem);
  if (_stem.empty()) {
    cerr << "Output stem cannot be empty\n";
    return 0;
  }
  if (_number_fingerprints == 0 && IWString(cl.string_value('p')) == "-") {
    cerr << "Reading reference fingerprints from stdin requires -s\n";
    return 0;
  }
  const auto start = std::chrono::steady_clock::now();
  IWString fname = cl.string_value('p');
  if (!ReadComparisonSet(fname)) {
    return 0;
  }
  _read_seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  _exhaustive =
      _references_per_query == 0 || _number_fingerprints <= _references_per_query;
  if (_exhaustive) {
    _references_per_query = _number_fingerprints;
  }
  _histogram.assign(_bins + 1, 0);
  omp_set_dynamic(0);
  omp_set_num_threads(_threads);
  return 1;
}

int
Options::ReadComparisonSet(IWString& fname) {
  _reference_fname = fname;
  iwstring_data_source input(fname);
  if (!input.good()) {
    cerr << "Cannot open reference fingerprints '" << fname << "'\n";
    return 0;
  }
  const bool limited = _number_fingerprints != 0;
  if (!limited) {
    RE2 vbar("^\\|$");
    const uint64_t count = input.grep(vbar);
    if (count == 0 || count > std::numeric_limits<uint32_t>::max()) {
      cerr << "Invalid or empty reference fingerprint set\n";
      return 0;
    }
    _number_fingerprints = count;
  }
  _fp = std::make_unique<GFP_Standard[]>(_number_fingerprints);
  return ReadComparisonSet(input, limited);
}

// Validate the complete layout once. As in other standard GFP tools, all
// subsequent reference and query fingerprints are assumed to use this layout.
int
Options::InitialiseFingerprintLayout(const IW_General_Fingerprint& gfp) {
  if (!standard_fingerprints_present()) {
    return 0;
  }
  for (int i = 0; i < number_fingerprints(); ++i) {
    const IWString& tag = fixed_fingerprint_tag(i);
    if (tag.starts_with("FPIW")) {
      _iw_index = i;
    } else if (tag.starts_with("FPMK2")) {
      _mk2_index = i;
    } else if (tag.starts_with("FPMK")) {
      _mk_index = i;
    }
  }
  if (gfp.molecular_properties_integer().nproperties() != 8 ||
      gfp[_iw_index].nbits() != 2048 || gfp[_mk_index].nbits() == 0 ||
      gfp[_mk_index].nbits() > 256 || gfp[_mk_index].nbits() % 32 != 0 ||
      gfp[_mk2_index].nbits() != gfp[_mk_index].nbits()) {
    cerr << "Invalid standard fingerprint layout: expected 8 MPR properties, "
            "2048 FPIW bits and equal FPMK/FPMK2 sizes (multiples of 32, at most 256)\n";
    return 0;
  }
  return 1;
}

int
Options::ReadFingerprint(IW_TDT& tdt, GFP_Standard& destination, bool initialise_layout) {
  IW_General_Fingerprint gfp;
  int fatal = 0;
  if (!gfp.construct_from_tdt(tdt, fatal)) {
    cerr << "Options::ReadFingerprint:cannot read fingerprint\n";
    return 0;
  }
  if (initialise_layout && !InitialiseFingerprintLayout(gfp)) {
    return 0;
  }
  destination.build_molecular_properties(gfp.molecular_properties_integer());
  destination.build_iw(gfp[_iw_index]);
  destination.build_mk(gfp[_mk_index]);
  destination.build_mk2(gfp[_mk2_index]);
  return 1;
}

int
Options::ReadComparisonSet(iwstring_data_source& input, bool limited) {
  IW_TDT tdt;
  uint32_t ndx = 0;
  // An explicit -s limits reading, not just storage. Leave the rest unread.
  while (!limited || ndx < _number_fingerprints) {
    if (!tdt.next(input)) {
      if (!tdt.rawdata().empty() || (!input.good() && !input.eof())) {
        cerr << "Malformed reference TDT near line " << input.lines_read() << '\n';
        return 0;
      }
      break;
    }
    if (ndx == _number_fingerprints) {
      cerr << "Reference fingerprint count exceeds allocated capacity "
           << _number_fingerprints << '\n';
      return 0;
    }
    if (!ReadFingerprint(tdt, _fp[ndx], ndx == 0)) {
      cerr << "Options::ReadComparisonSet:error reading fingerprint, line "
           << input.lines_read() << '\n';
      return 0;
    }
    ++ndx;
  }

  if (ndx == 0) {
    cerr << "No reference fingerprints read\n";
    return 0;
  }
  _number_fingerprints = ndx;

  if (_verbose) {
    cerr << "Read " << _number_fingerprints << " fingerprints\n";
  }

  return 1;
}

int
Options::Process(const char* fname) {
  _query_fname = fname;
  iwstring_data_source input(fname);
  if (!input.good()) {
    cerr << "Cannot open query fingerprints '" << fname << "'\n";
    return 0;
  }
  const auto start = std::chrono::steady_clock::now();
  const int rc = Process(input);
  _process_seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  return rc;
}

int
Options::Process(iwstring_data_source& input) {
  const uint32_t capacity =
      std::min<uint64_t>(_batch_size, std::max(_next_sample, _sample_interval));
  auto batch = std::make_unique<GFP_Standard[]>(capacity);
  IW_TDT tdt;
  uint32_t n = 0;
  while (_stop == Stop::kRunning) {
    if (!tdt.next(input)) {
      if (!tdt.rawdata().empty() || (!input.good() && !input.eof())) {
        cerr << "Malformed query TDT near line " << input.lines_read() << '\n';
        return 0;
      }
      _stop = Stop::kEof;
      break;
    }
    if (!ReadFingerprint(tdt, batch[n])) {
      cerr << "Invalid query fingerprint, line " << input.lines_read() << '\n';
      return 0;
    }
    ++n;
    const uint64_t pending = _fingerprints_read + n;
    if (n == capacity || pending == _next_sample || pending == _maximum_queries) {
      if (!ProcessBatch(batch.get(), n)) {
        return 0;
      }
      n = 0;
    }
  }
  if (n > 0 && !ProcessBatch(batch.get(), n)) {
    return 0;
  }
  if (_fingerprints_read == 0) {
    cerr << "No query fingerprints read\n";
    return 0;
  }
  // A true census of both supplied collections has no sampling uncertainty.
  // Reaching -N does not establish EOF, even if -N equals the file length.
  if (_stop == Stop::kEof && _exhaustive) {
    _stop = Stop::kExact;
    _mean_error = _cdf_error = 0;
  } else if (_last_checked != _fingerprints_read && !CheckUncertainty(false)) {
    return 0;
  }
  if (_last_written_fingerprints != _fingerprints_read && !WriteDistribution()) {
    return 0;
  }
  return 1;
}

int
Options::ProcessBatch(const GFP_Standard* queries, uint32_t n) {
  const uint32_t k = _references_per_query;
  if (n > (std::numeric_limits<uint64_t>::max() - _comparisons) / k) {
    cerr << "Comparison count would overflow\n";
    return 0;
  }
  std::vector<double> query_means(n);
  std::vector<int> invalid(n, 0);
  // Integer histogram reductions are independent of scheduling. Floating means
  // are stored by query and accumulated in input order after the parallel loop.
#pragma omp parallel
  {
    std::vector<uint64_t> counts(_bins + 1, 0);
    uint64_t capped = 0;
    std::mt19937_64 rng;
#pragma omp single
    _threads = omp_get_num_threads();
#pragma omp for schedule(static)
    for (uint32_t q = 0; q < n; ++q) {
      if (!_exhaustive) {
        rng.seed(internal_diversity::StreamSeed(_seed, _fingerprints_read + q));
      }
      double sum = 0;
      for (uint32_t j = 0; j < k; ++j) {
        const uint32_t index =
            _exhaustive ? j : internal_diversity::Uniform(rng, _number_fingerprints);
        double d = queries[q].tanimoto_distance(_fp[index]);
        if (!(d >= 0 && d <= 1)) [[unlikely]] {
          invalid[q] = 1;
          break;
        }
        if (d > _max_distance) {
          ++capped;
          d = _max_distance;
        }
        // Isolate exact zero; remaining bins are (lower, upper].
        const int bin =
            std::clamp(static_cast<int>(std::ceil(d / _max_distance * _bins)), 0, _bins);
        ++counts[bin];
        sum += d;
      }
      query_means[q] = sum / k;
    }
#pragma omp critical
    {
      for (int bin = 0; bin <= _bins; ++bin) {
        _histogram[bin] += counts[bin];
      }
      _capped += capped;
    }
  }
  if (std::any_of(invalid.begin(), invalid.end(), [](int bad) { return bad != 0; })) {
    cerr << "Invalid fingerprint distance; require values in [0,1]\n";
    return 0;
  }
  for (double mean : query_means) {
    _query_means.extra(mean);
  }
  _fingerprints_read += n;
  _comparisons += uint64_t{n} * k;
  if (_stop == Stop::kRunning && _fingerprints_read == _next_sample) {
    if (!CheckUncertainty(true) || !WriteDistribution()) {
      return 0;
    }
    const uint64_t remaining = std::numeric_limits<uint64_t>::max() - _fingerprints_read;
    _next_sample = _fingerprints_read + std::min(_sample_interval, remaining);
  }
  if (_stop == Stop::kRunning && _fingerprints_read == _maximum_queries) {
    _stop = Stop::kMaximum;
  }
  return 1;
}

int
Options::CheckUncertainty(bool allow_stop) {
  ++_checks;
  _last_checked = _fingerprints_read;
  const auto bounds = internal_diversity::QueryUncertainty(
      _fingerprints_read, _checks, _bins + 1, _confidence, _max_distance);
  _mean_error = bounds._mean;
  _cdf_error = bounds._cdf;
  if (allow_stop && (_mean_mode ? _mean_error : _cdf_error) <= _tolerance) {
    _stop = Stop::kConverged;
  }
  if (_verbose) {
    cerr << "Sample after " << _fingerprints_read << " queries; mean error "
         << _mean_error << ", CDF error " << _cdf_error << '\n';
  }
  return 1;
}

int
Options::WriteDistribution() {
  IWString fname;
  fname << _stem << _next_fname_index << ".csv";
  for (const IWString* input : {&_reference_fname, &_query_fname}) {
    if (*input == "-") {
      continue;
    }
    const auto same = iwmisc::SameFile(fname, *input);
    if (!same || *same) {
      cerr << "Output would overwrite input or path comparison failed: '" << fname
           << "'\n";
      return 0;
    }
  }
  IWString_and_File_Descriptor output;
  if (!output.open(fname)) {
    cerr << "Cannot open histogram '" << fname << "'\n";
    return 0;
  }
  output << "Dist,Count,Fraction,CumulativeFraction\n";
  uint64_t cumulative = 0;
  const double comparisons = _comparisons;
  for (int bin = 0; bin <= _bins; ++bin) {
    const uint64_t count = _histogram[bin];
    cumulative += count;
    output << fmt::format("{:.8g},{},{:.8g},{:.8g}\n", _max_distance * bin / _bins, count,
                          count / comparisons, cumulative / comparisons);
    if (!output.write_if_buffer_holds_more_than(32768)) {
      cerr << "Error writing histogram '" << fname << "'\n";
      return 0;
    }
  }
  if (!output.close()) {
    cerr << "Error writing histogram '" << fname << "'\n";
    return 0;
  }
  ++_next_fname_index;
  _last_written_fingerprints = _fingerprints_read;
  return 1;
}

int
Options::Report(std::ostream& output) const {
  output << "queries,comparisons,references,references_per_query,reference_method,mean,"
            "mean_error,cdf_error,capped_fraction,stop,threads,seed,cap,tolerance,"
            "confidence,checks\n";
  output << fmt::format(
      "{},{},{},{},{},{:.8g},{:.8g},{:.8g},{:.8g},{},{},{},{:.8g},{:.8g},{:.8g},{}\n",
      _fingerprints_read, _comparisons, _number_fingerprints, _references_per_query,
      _exhaustive ? "all" : "sampled", _query_means.average(), _mean_error, _cdf_error,
      static_cast<double>(_capped) / _comparisons, StopName(_stop), _threads, _seed,
      _max_distance, _tolerance, _confidence, _checks);
  output.flush();
  if (_verbose) {
    cerr << "Average " << fmt::format("{:.8g}", _query_means.average()) << '\n'
         << "Stopped: " << StopName(_stop) << " after " << _fingerprints_read
         << " queries, " << _comparisons << " comparisons\n"
         << "Reference loading " << _read_seconds << " seconds; query processing "
         << _process_seconds << " seconds\n";
  }
  return output.good();
}

int
Main(int argc, char** argv) {
  Command_Line cl(argc, argv, "vs:S:p:a:n:f:h:T:k:M:c:N:Y:");
  DisplayDashHelpIfRequested(cl, 'Y', MiscellaneousHelp);
  if (cl.unrecognised_options_encountered() || !cl.option_present('S') ||
      !cl.option_present('p') || cl.number_elements() != 1) {
    Usage(1);
  }
  Options options;
  if (!options.Initialise(cl) || !options.Process(cl[0])) {
    return 1;
  }
  return options.Report(std::cout) ? 0 : 1;
}

}  // namespace gfp_compare_collections

int
main(int argc, char** argv) {
  return gfp_compare_collections::Main(argc, argv);
}
