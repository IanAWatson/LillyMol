#include "julia/io.h"

#include <cstdint>
#include <memory>
#include <string>

#include "Molecule_Lib/istream_and_type.h"
#include "Molecule_Lib/molecule.h"
#include "Molecule_Lib/moleculeio.h"

namespace {

// No Molecule values are copied through the binding. Each successful read
// transfers its allocated Molecule to a Julia wrapper with a C++ finalizer.
class MolReader {
 private:
  std::unique_ptr<data_source_and_type<Molecule>> _input;
  int64_t _remaining;
  bool _failed = false;

 public:
  MolReader(const std::string& filename, int file_type, int64_t limit)
      : _remaining(limit) {
    FileType type;
    switch (file_type) {
      case 1: type = FILE_TYPE_SMI; break;
      case 2: type = FILE_TYPE_SDF; break;
      case 3: type = FILE_TYPE_USMI; break;
      default:
        type = discern_file_type_from_name(IWString(filename));
        if (type == FILE_TYPE_INVALID) {
          type = FILE_TYPE_SMI;  // Same unknown-suffix fallback as Python slurp.
        }
    }
    _input = std::make_unique<data_source_and_type<Molecule>>(type, filename.c_str());
    if (!_input->good()) {
      _failed = true;
      _input.reset();
    }
  }

  bool IsOpen() const { return _input != nullptr; }
  bool Failed() const { return _failed; }
  void Close() { _input.reset(); }

  std::unique_ptr<Molecule> Next() {
    if (!_input) {
      return nullptr;
    }
    if (_remaining == 0) {
      Close();
      return nullptr;
    }
    std::unique_ptr<Molecule> result(_input->next_molecule());
    if (!result) {
      _failed = _input->stopped_because_of_error();
      Close();
    } else if (_remaining > 0) {
      --_remaining;
      if (_remaining == 0) {
        Close();
      }
    }
    return result;
  }
};

jl_value_t* Next(MolReader& reader) {
  auto molecule = reader.Next();
  if (!molecule) {
    return jl_nothing;
  }
  return jlcxx::julia_owned(molecule.release()).value;
}

// One Julia/C++ call reads the whole requested prefix. Root the array and the
// newly boxed molecule across allocations; ptr_set supplies Julia's write barrier.
jl_value_t* Slurp(MolReader& reader) {
  jl_value_t* result = nullptr;
  jl_value_t* boxed = nullptr;
  jl_value_t* array_type = nullptr;
  JL_GC_PUSH3(&result, &boxed, &array_type);
  array_type = jl_apply_array_type(reinterpret_cast<jl_value_t*>(jlcxx::julia_type<Molecule>()), 1);
  result = reinterpret_cast<jl_value_t*>(jl_alloc_array_1d(array_type, 0));
  auto* array = reinterpret_cast<jl_array_t*>(result);
  while (auto molecule = reader.Next()) {
    boxed = jlcxx::julia_owned(molecule.release()).value;
    const size_t index = jl_array_len(array);
    jl_array_grow_end(array, 1);
    jl_array_ptr_set(array, index, boxed);
  }
  if (reader.Failed()) {
    // Discard the partial result; its owned wrappers will be collected normally.
    result = jl_nothing;
  }
  JL_GC_POP();
  return result;
}

}  // namespace

void BindJuliaIo(jlcxx::Module& mod) {
  mod.add_type<MolReader>("_NativeMolReader")
      .constructor<const std::string&, int, int64_t>();
  mod.method("_reader_isopen", [](const MolReader& reader) { return reader.IsOpen(); });
  mod.method("_reader_failed", [](const MolReader& reader) { return reader.Failed(); });
  mod.method("_reader_close", [](MolReader& reader) { reader.Close(); });
  mod.method("_reader_next", &Next);
  mod.method("_reader_slurp", &Slurp);
}
