// Compare molecular representations on identical supported molecules.
#include <algorithm>
#include <chrono>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "Foundational/cmdline/cmdline.h"
#include "Foundational/data_source/tfdatarecord.h"

#include "Molecule_Lib/experimental/binary_storage/molecule_storage.h"

#include <sys/resource.h>

using lillymol_binary_storage::BuildFromProto;
using lillymol_binary_storage::ToProto;

namespace {
using Clock = std::chrono::steady_clock;
using Proto = lillymol_storage::Molecule;

struct Record {
  std::string _line;
  std::string _smiles;
  std::string _binary;
  Proto _proto;
};

uint64_t checksum = 0;

double
Seconds(Clock::time_point start) {
  return std::chrono::duration<double>(Clock::now() - start).count();
}

bool
Supported(const Molecule& m) {
  for (int i = 0; i < m.natoms(); ++i) {
    const Atom& a = m[i];
    if (!a.element()->is_in_periodic_table() || a.atomic_number() == 0 ||
        a.is_radical() || a.permanent_aromatic() || a.atom_map()) {
      return false;
    }
  }
  for (const Bond* b : m.bond_list()) {
    if (b->is_directional() || b->part_of_cis_trans_grouping() || b->is_wedge_any() ||
        b->is_cis_trans_either_double_bond() || b->is_permanent_aromatic()) {
      return false;
    }
  }
  return true;
}

uint64_t
Work(Molecule& m, const std::string& workload) {
  if (workload == "rings") {
    return m.sssr_rings().number_elements();
  }
  if (workload == "aromaticity") {
    m.compute_aromaticity_if_needed();
    return m.aromatic_atom_count();
  }
  if (workload == "unique") {
    return m.unique_smiles().length();
  }
  return m.natoms();
}

void
Report(const std::string& group, const std::string& format, const std::string& workload,
       size_t n, std::vector<double> times) {
  std::sort(times.begin(), times.end());
  const size_t mid = times.size() / 2;
  const double median = times.size() % 2 ? times[mid] : (times[mid - 1] + times[mid]) / 2;
  std::cout << group << ',' << format << ',' << workload << ',' << n << ',' << median
            << ',' << times.front() << ',' << times.back() << ',' << n / median << '\n';
}

bool
Streaming(const char* fname, bool protobuf, const std::string& workload) {
  size_t n = 0;
  auto start = Clock::now();
  if (protobuf) {
    iw_tf_data_record::TFDataReader input(fname);
    if (!input.good()) {
      return false;
    }
    Proto proto;
    while (auto record = input.Next()) {
      Molecule m;
      if (!proto.ParseFromArray(record->rawchars(), record->length()) ||
          !BuildFromProto(m, proto)) {
        return false;
      }
      checksum += Work(m, workload);
      ++n;
    }
    if (!input.eof()) {
      return false;
    }
  } else {
    std::ifstream input(fname);
    if (!input) {
      return false;
    }
    std::string line;
    while (std::getline(input, line)) {
      Molecule m;
      if (!m.build_from_smiles(line)) {
        return false;
      }
      checksum += Work(m, workload);
      ++n;
    }
    if (input.bad()) {
      return false;
    }
  }
  Report("stream", protobuf ? "protobuf" : "smiles", workload, n, {Seconds(start)});
  return true;
}

bool
Memory(const char* fname, int limit, int repeats, const std::string& stem,
       const std::string& only_workload) {
  std::ifstream input(fname);
  if (!input) {
    return false;
  }
  std::vector<Record> records;
  std::map<std::string, std::vector<size_t>> groups;
  std::string line;
  uint64_t read = 0, invalid = 0, unsupported = 0, smiles_bytes = 0, proto_bytes = 0;
  while (read < static_cast<uint64_t>(limit) && std::getline(input, line)) {
    ++read;
    Molecule m;
    if (!m.build_from_smiles(line)) {
      ++invalid;
      continue;
    }
    if (!Supported(m)) {
      ++unsupported;
      continue;
    }
    Record record;
    record._line = line;
    record._smiles = line.substr(0, line.find_first_of(" \t"));
    if (!ToProto(m, record._proto)) {
      ++unsupported;
      continue;
    }
    record._binary = record._proto.SerializeAsString();
    Molecule restored;
    if (!BuildFromProto(restored, record._proto) ||
        restored.unique_smiles() != m.unique_smiles() || restored.name() != m.name()) {
      std::cerr << "Round-trip disagreement: " << m.name() << '\n';
      return false;
    }
    const size_t index = records.size();
    groups["all"].push_back(index);
    if (m.number_sssr_rings() == 0) {
      groups["acyclic"].push_back(index);
    } else {
      bool complex = m.rings_with_strongly_fused_ring_neighbours() > 0;
      for (int i = 0; !complex && i < m.natoms(); ++i) {
        complex = m.is_spiro_fused(i);
      }
      groups[complex ? "complex_ring" : "ordinary_ring"].push_back(index);
    }
    if (m.natoms() >= 60) {
      groups["large_60plus"].push_back(index);
    }
    smiles_bytes += line.size() + 1;
    proto_bytes += record._binary.size();
    records.push_back(std::move(record));
  }
  if (input.bad() || records.empty()) {
    return false;
  }
  std::cerr << "Input records " << read << ", invalid " << invalid << ", unsupported "
            << unsupported << ", retained " << records.size() << '\n'
            << "SMILES bytes including names/newlines " << smiles_bytes
            << ", protobuf payload bytes " << proto_bytes << ", TFDataRecord bytes "
            << proto_bytes + 16 * records.size() << '\n';
  if (!stem.empty()) {
    auto start = Clock::now();
    {
      std::ofstream output(stem + ".smi", std::ios::binary);
      for (const auto& r : records) {
        output << r._line << '\n';
      }
      output.close();
      if (!output) {
        return false;
      }
    }
    std::cerr << "SMILES prepared-record write seconds " << Seconds(start) << '\n';
    start = Clock::now();
    iw_tf_data_record::TFDataWriter output;
    if (!output.Open((stem + ".tfdata").c_str())) {
      return false;
    }
    for (const auto& r : records) {
      if (!output.Write(r._binary.data(), r._binary.size())) {
        return false;
      }
    }
    if (!output.Close()) {
      return false;
    }
    std::cerr << "TFDataRecord prepared-record write seconds " << Seconds(start) << '\n';
  }
  // Alternate format ordering on each repetition. Every workload uses fresh
  // molecules and includes their destruction; only the decoded proto is reused.
  const std::vector<std::string> formats = {"smiles", "protobuf", "decoded_proto",
                                            "smiles_structure", "protobuf_fresh"};
  for (const auto& [group, indices] : groups) {
    for (const std::string workload : {"reconstruct", "rings", "aromaticity", "unique"}) {
      if (!only_workload.empty() && workload != only_workload) {
        continue;
      }
      std::vector<std::vector<double>> timings(formats.size());
      std::optional<uint64_t> expected;
      for (int rep = 0; rep < repeats; ++rep) {
        for (size_t order = 0; order < formats.size(); ++order) {
          size_t f = rep % 2 ? formats.size() - 1 - order : order;
          Proto reusable;
          auto start = Clock::now();
          uint64_t total = 0;
          for (size_t i : indices) {
            Molecule m;
            const auto& r = records[i];
            if (f == 0 || f == 3) {
              if (!m.build_from_smiles(f == 0 ? r._line : r._smiles)) {
                return false;
              }
            } else if (f == 1) {
              if (!reusable.ParseFromString(r._binary) || !BuildFromProto(m, reusable)) {
                return false;
              }
            } else if (f == 2) {
              if (!BuildFromProto(m, r._proto)) {
                return false;
              }
            } else {
              Proto fresh;
              if (!fresh.ParseFromString(r._binary) || !BuildFromProto(m, fresh)) {
                return false;
              }
            }
            total += Work(m, workload);
          }
          const double elapsed = Seconds(start);
          if (expected && total != *expected) {
            std::cerr << "Workload checksum differs: " << group << ", " << workload
                      << ", " << formats[f] << '\n';
            return false;
          }
          expected = total;
          timings[f].push_back(elapsed);
          checksum += total;
        }
      }
      for (size_t f = 0; f < formats.size(); ++f) {
        Report(group, formats[f], workload, indices.size(), timings[f]);
      }
    }
  }
  // Time serialization separately, with construction of fresh input molecules
  // outside the timed region on every repetition, avoiding cached SMILES.
  if (!only_workload.empty()) {
    return true;
  }
  std::vector<std::vector<double>> writes(2);
  for (int rep = 0; rep < repeats; ++rep) {
    for (int order = 0; order < 2; ++order) {
      int f = rep % 2 ? 1 - order : order;
      std::vector<std::unique_ptr<Molecule>> molecules;
      for (const auto& r : records) {
        auto m = std::make_unique<Molecule>();
        if (!BuildFromProto(*m, r._proto)) {
          return false;
        }
        molecules.push_back(std::move(m));
      }
      Proto proto;
      std::string serialized;
      auto start = Clock::now();
      for (auto& m : molecules) {
        if (f == 0) {
          const auto& smi = m->smiles();
          serialized.assign(smi.rawchars(), smi.length());
          serialized += ' ';
          serialized.append(m->name().rawchars(), m->name().length());
          serialized += '\n';
        } else {
          if (!ToProto(*m, proto) || !proto.SerializeToString(&serialized)) {
            return false;
          }
        }
        checksum += serialized.size();
      }
      writes[f].push_back(Seconds(start));
    }
  }
  for (int f = 0; f < 2; ++f) {
    Report("all", f == 0 ? "smiles" : "protobuf", "serialize", records.size(), writes[f]);
  }
  return true;
}
}  // namespace

int
main(int argc, char** argv) {
  Command_Line cl(argc, argv, "n:r:S:m:p:");
  int limit = 100000, repeats = 5;
  if (cl.unrecognised_options_encountered() || cl.number_elements() != 1 ||
      (cl.option_present('n') && (!cl.value('n', limit) || limit < 1)) ||
      (cl.option_present('r') && (!cl.value('r', repeats) || repeats < 1))) {
    std::cerr << "Usage: molecule_storage_benchmark [-n records] [-r repeats] [-S "
                 "artifact_stem]\n"
              << "       [-m memory|stream_smiles|stream_proto] [-p "
                 "reconstruct|rings|aromaticity|unique] input\n";
    return 1;
  }
  const std::string mode = cl.option_present('m') ? cl.std_string_value('m') : "memory";
  const std::string workload =
      cl.option_present('p') ? cl.std_string_value('p') : "reconstruct";
  if ((mode != "memory" && mode != "stream_smiles" && mode != "stream_proto") ||
      (workload != "reconstruct" && workload != "rings" && workload != "aromaticity" &&
       workload != "unique")) {
    return 1;
  }
  std::string stem = cl.option_present('S') ? cl.std_string_value('S') : "";
  if (!stem.empty() && (stem + ".smi" == cl[0] || stem + ".tfdata" == cl[0])) {
    return 1;
  }
  std::cout << "group,format,workload,molecules,median_seconds,min_seconds,max_seconds,"
               "molecules_per_second\n";
  bool ok = mode == "memory" ? Memory(cl[0], limit, repeats, stem,
                                      cl.option_present('p') ? workload : "")
                             : Streaming(cl[0], mode == "stream_proto", workload);
  struct rusage usage;
  if (getrusage(RUSAGE_SELF, &usage) == 0) {
#ifdef __APPLE__
    std::cerr << "Peak RSS MiB " << usage.ru_maxrss / (1024.0 * 1024.0) << '\n';
#else
    std::cerr << "Peak RSS MiB " << usage.ru_maxrss / 1024.0 << '\n';
#endif
  }
  std::cerr << "Checksum " << checksum << '\n';
  return ok ? 0 : 1;
}
