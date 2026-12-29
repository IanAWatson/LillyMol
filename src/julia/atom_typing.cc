#include "julia/atom_typing.h"

#include <cstdint>
#include <memory>
#include <string>
#include <string_view>

#include "jlcxx/array.hpp"
#include "Molecule_Lib/atom_typing.h"
#include "Molecule_Lib/molecule.h"

namespace {
class AtomTyping {
 private:
  std::unique_ptr<Atom_Typing_Specification> _typing;
  std::string _specification;
  std::string _error;
  int64_t _error_row = 0;

  jl_value_t* Compute(Molecule& molecule, bool preserve) {
    jlcxx::Array<uint32_t> output(molecule.natoms());
    if (molecule.empty()) return reinterpret_cast<jl_value_t*>(output.wrapped());
    auto* data = jlcxx::jlcxx_array_data<uint32_t>(output.wrapped());
    // PP invokes native charge/donor-acceptor assigners. Other modes only read
    // the graph and populate derived caches, so no copy is needed for them.
    if (preserve && _typing->atom_type() == IWATTYPE_PPHORE) {
      Molecule copy(molecule);
      if (!_typing->assign_atom_types(copy, data)) return jl_nothing;
    } else if (!_typing->assign_atom_types(molecule, data)) {
      return jl_nothing;
    }
    return reinterpret_cast<jl_value_t*>(output.wrapped());
  }

 public:
  AtomTyping() = default;
  bool Ready() const { return _typing != nullptr; }
  const std::string& Specification() const { return _specification; }
  const std::string& Error() const { return _error; }
  int64_t ErrorRow() const { return _error_row; }

  bool Configure(const std::string& specification) {
    _error.clear();
    if (specification.empty() || specification.find('\0') != std::string::npos) {
      _error = "Atom typing specification must be nonempty and must not contain NUL";
      return false;
    }
    // The native parser removes a ring qualifier and one shell digit before
    // checking help. That path exits the process, so reject all those forms.
    std::string_view token(specification);
    if (token.starts_with("R:")) token.remove_prefix(2);
    if (!token.empty() && token.back() >= '0' && token.back() <= '9') token.remove_suffix(1);
    if (token == "help") {
      _error = "Use CLI atom-typing help; help specifications cannot be evaluated inside Julia";
      return false;
    }
    auto candidate = std::make_unique<Atom_Typing_Specification>();
    const_IWSubstring text(specification.data(), specification.size());
    if (!candidate->build(text) || !candidate->active()) {
      _error = "Cannot configure atom typing: " + specification;
      return false;
    }
    _typing.swap(candidate);
    _specification = specification;
    return true;
  }

  jl_value_t* One(Molecule& molecule, bool preserve) {
    _error_row = 0;
    _error.clear();
    if (!_typing) {
      _error = "Atom typing is not configured";
      return jl_nothing;
    }
    jl_value_t* result = Compute(molecule, preserve);
    if (result == jl_nothing) {
      _error_row = 1;
      _error = "Native atom typing failed";
    }
    return result;
  }

  jl_value_t* Many(jl_value_t* molecules, bool preserve) {
    _error_row = 0;
    _error.clear();
    if (!_typing || !jl_is_array(molecules)) return jl_nothing;
    auto* input = reinterpret_cast<jl_array_t*>(molecules);
    if (jl_array_ndims(input) != 1) return jl_nothing;
    jl_value_t* type = nullptr;
    jl_value_t* output = nullptr;
    jl_value_t* row = nullptr;
    JL_GC_PUSH3(&type, &output, &row);
    type = jl_apply_array_type(reinterpret_cast<jl_value_t*>(jl_uint32_type), 1);
    type = jl_apply_array_type(type, 1);
    auto* array = jl_alloc_array_1d(type, jl_array_len(input));
    output = reinterpret_cast<jl_value_t*>(array);
    for (size_t i = 0; i < jl_array_len(input); ++i) {
      Molecule& molecule = jlcxx::unbox<Molecule&>(jl_array_ptr_ref(input, i));
      row = Compute(molecule, preserve);
      if (row == jl_nothing) {
        _error_row = i + 1;
        _error = "Native atom typing failed";
        output = jl_nothing;
        break;
      }
      jl_array_ptr_set(array, i, row);
    }
    JL_GC_POP();
    return output;
  }
};
}  // namespace

void BindJuliaAtomTyping(jlcxx::Module& mod) {
  mod.add_type<AtomTyping>("_NativeAtomTyping").constructor<>();
  mod.method("_atom_typing_configure", [](AtomTyping& t, const std::string& s) { return t.Configure(s); });
  mod.method("_atom_typing_ready", [](const AtomTyping& t) { return t.Ready(); });
  mod.method("_atom_typing_specification", [](const AtomTyping& t) { return t.Specification(); });
  mod.method("_atom_typing_error", [](const AtomTyping& t) { return t.Error(); });
  mod.method("_atom_typing_error_row", [](const AtomTyping& t) { return t.ErrorRow(); });
  mod.method("_atom_typing_one", [](AtomTyping& t, Molecule& m, bool p) { return t.One(m, p); });
  mod.method("_atom_typing_many", [](AtomTyping& t, jl_value_t* m, bool p) { return t.Many(m, p); });
}
