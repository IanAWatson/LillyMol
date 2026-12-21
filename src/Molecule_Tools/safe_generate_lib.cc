#include <cctype>
#include <iostream> 
#include <random>
#include <utility>

#include "Molecule_Lib/molecule.h"

#include "safe_generate_lib.h"

namespace safe_generate {

constexpr char kPercent = '%';
constexpr char kOpenBracket = '[';
constexpr char kCloseBracket = ']';
constexpr char kOpenParen = '(';
constexpr char kCloseParen = ')';

using std::cerr;

int
IsSulfonamide(const Molecule& m, atom_number_t s, atom_number_t n) {
  assert(m.atomic_number(s) == lillymol::kSulphur);

  for (const Bond* b : m[s]) {
    atom_number_t o = b->other(s);
    if (o == n) {
      continue;
    }

    if (b->is_double_bond() && m.atomic_number(o) == 8) {
      return 1;
    }
  }

  return 0;
}

// Shared policy for a proposed attachment bond. Existing chemistry elsewhere
// in the product is deliberately not considered here.
static bool
AttachmentBondOk(Molecule& m, const Bond& bond) {
  if (bond.is_aromatic() || !bond.is_single_bond()) {
    return true;
  }
  atom_number_t a1 = bond.a1();
  atom_number_t a2 = bond.a2();
  atomic_number_t z1 = m.atomic_number(a1);
  atomic_number_t z2 = m.atomic_number(a2);
  if (z1 > z2) {
    std::swap(a1, a2);
    std::swap(z1, z2);
  }
  if (z1 == 6 && z2 == 6) {
    return true;
  }
  if (z2 == 7 || z2 == 8 || z2 == 9) {
    // C-N, C-O and C-F are allowed; N-N, N-O and O-O are not.
    return z1 == 6;
  }
  if (z2 == 17 || z2 == 35 || z2 == 53) {
    return z1 == 6 && m.is_aromatic(a1);
  }
  if (z2 == lillymol::kSulphur) {
    if (z1 == 7) {
      return IsSulfonamide(m, a2, a1);
    }
    return z1 == 6;
  }
  if (z2 == 15) {
    return z1 == 6 || z1 == 8;
  }
  return false;
}

int
BondsOk(Molecule& m, isotope_t attachment_isotope) {
  m.compute_aromaticity_if_needed();
  for (const Bond* b : m.bond_list()) {
    if (b->nrings() ||
        !IsAttachmentIsotope(m.isotope(b->a1()), attachment_isotope) ||
        !IsAttachmentIsotope(m.isotope(b->a2()), attachment_isotope)) {
      continue;
    }
    if (!AttachmentBondOk(m, *b)) {
      return 0;
    }
  }
  return 1;
}

int
NewBondsOk(Molecule& m, atom_number_t first_atom, int natoms) {
  assert(first_atom >= 0 && natoms > 0 && first_atom + natoms <= m.natoms());
  m.compute_aromaticity_if_needed();
  const atom_number_t end = first_atom + natoms;
  for (atom_number_t a = first_atom; a < end; ++a) {
    for (const Bond* b : m[a]) {
      const atom_number_t other = b->other(a);
      if (other >= first_atom && other < end) {
        continue;  // An internal bond in the replacement fragment.
      }
      if (!AttachmentBondOk(m, *b)) {
        return 0;
      }
    }
  }
  return 1;
}

// Keep the original all-isotope removal behavior when no marker is specified.
void
RemoveAttachmentIsotopes(Molecule& m, isotope_t attachment_isotope) {
  if (attachment_isotope == 0) {
    m.transform_to_non_isotopic_form();
    return;
  }
  for (int i = 0; i < m.natoms(); ++i) {
    if (m.isotope(i) == attachment_isotope) {
      m.set_isotope(i, 0);
    }
  }
}

// A bracket is one atom, including explicit hydrogen atoms such as [2H].
// Atom order in the SAFE text is the order assigned by build_from_smiles.
int
UpdateSafeSmilesHydrogens(Molecule& m, const IWString& smiles,
                          IWString& destination) {
  destination.resize_keep_storage(0);
  destination.reserve(smiles.length());
  int atom = 0;
  for (int i = 0; i < smiles.length(); ++i) {
    const unsigned char c = smiles[i];
    if (c != kOpenBracket) {
      destination << smiles[i];
      if (std::isalpha(c) || c == '*') {
        ++atom;
        if (i + 1 < smiles.length() &&
            ((c == 'C' && smiles[i + 1] == 'l') ||
             (c == 'B' && smiles[i + 1] == 'r'))) {
          destination << smiles[++i];
        }
      }
      continue;
    }
    if (atom >= m.natoms()) [[unlikely]] {
      return 0;
    }
    int end = i + 1;
    while (end < smiles.length() && smiles[end] != kCloseBracket) {
      ++end;
    }
    if (end == smiles.length()) [[unlikely]] {
      return 0;
    }

    int properties = i + 1;
    while (properties < end &&
           std::isdigit(static_cast<unsigned char>(smiles[properties]))) {
      ++properties;
    }
    // Skip the element, so the H in [H] or an element symbol is not an H count.
    if (properties < end && smiles[properties] == '#') {
      ++properties;
      while (properties < end &&
             std::isdigit(static_cast<unsigned char>(smiles[properties]))) {
        ++properties;
      }
    } else {
      properties += m.atomic_symbol(atom).length();
    }
    if (properties > end) [[unlikely]] {
      return 0;
    }

    // Write H after the element/chirality and before charge or atom map.
    int insert_h = properties;
    if (insert_h < end && smiles[insert_h] == '@') {
      ++insert_h;
      if (insert_h < end && smiles[insert_h] == '@') {
        ++insert_h;
      } else if (insert_h + 1 < end &&
                 std::isupper(static_cast<unsigned char>(smiles[insert_h])) &&
                 std::isupper(static_cast<unsigned char>(smiles[insert_h + 1]))) {
        insert_h += 2;
        while (insert_h < end &&
               std::isdigit(static_cast<unsigned char>(smiles[insert_h]))) {
          ++insert_h;
        }
      }
    }
    const int hydrogens = m.implicit_hydrogens(atom++);
    const auto append_h = [&destination, hydrogens]() {
      if (hydrogens > 0) {
        destination << 'H';
        if (hydrogens > 1) {
          destination << hydrogens;
        }
      }
    };
    for (int j = i; j < end; ++j) {
      if (j == insert_h) {
        append_h();
      }
      if (j >= properties && smiles[j] == 'H') {
        while (j + 1 < end &&
               std::isdigit(static_cast<unsigned char>(smiles[j + 1]))) {
          ++j;
        }
        continue;
      }
      // Preserve extended chirality tokens such as @OH1 without interpreting
      // their H as a hydrogen count. These may have been accepted with -i.
      if (j >= properties && smiles[j] == '@' && j + 2 < end &&
          std::isupper(static_cast<unsigned char>(smiles[j + 1])) &&
          std::isupper(static_cast<unsigned char>(smiles[j + 2]))) {
        destination << smiles[j] << smiles[j + 1] << smiles[j + 2];
        j += 2;
        continue;
      }
      destination << smiles[j];
    }
    if (insert_h == end) {
      append_h();
    }
    destination << kCloseBracket;
    i = end;
  }
  return atom == m.natoms();
}

SafeFragment::SafeFragment() {
  _natoms = 0;
  _nrings = 0;
  _ncon = 0;
  _distance = 0;
  _ok_to_select = 1;
}

void
SafeFragment::Reset() {
  _attachment_count.clear();
  _first_digit.resize_keep_storage(0);
  _ring_sizes.resize_keep_storage(0);
  _natoms = 0;
  _nrings = 0;
  _ncon = 0;
  _distance = 0;
  _ok_to_select = 1;
  _m.set_name("");
}

void
SafeFragment::ComputeAttachmentDistance() {
  _distance = 0;
  if (_ncon < 2) {
    return;
  }
  for (int count : _attachment_count) {
    if (count > 1) {
      return;  // Two connections at the same atom have distance zero.
    }
  }
  _distance = _natoms + 1;
  for (int i = 0; i < _natoms; ++i) {
    if (_attachment_count[i] == 0) {
      continue;
    }
    for (int j = i + 1; j < _natoms; ++j) {
      if (_attachment_count[j] != 0) {
        _distance = std::min(_distance, _m.bonds_between(i, j));
      }
    }
  }
}

int
SafeFragment::ReadAttachmentCounts(const dicer_data::DicerFragment& proto) {
  _attachment_count.assign(_natoms, 0);
  _ncon = 0;
  if (proto.ac().empty()) {
    for (int i = 0; i < _natoms; ++i) {
      _attachment_count[i] = IsAttachmentIsotope(_m.isotope(i), _attachment_isotope);
      _ncon += _attachment_count[i];
    }
    return 1;
  }
  // Labels 11 through 99 are available. Check before summing or generating text.
  constexpr uint32_t kMaxConnections = 89;
  for (const auto& ac : proto.ac()) {
    if (ac.atom() >= static_cast<uint32_t>(_natoms) || ac.count() == 0 ||
        ac.count() > kMaxConnections) {
      cerr << "SafeFragment::Build:invalid attachment count " << ac.ShortDebugString() << '\n';
      return 0;
    }
    if (_attachment_count[ac.atom()] != 0 ||
        !IsAttachmentIsotope(_m.isotope(ac.atom()), _attachment_isotope) ||
        ac.count() > kMaxConnections - _ncon) {
      cerr << "SafeFragment::Build:inconsistent attachment counts\n";
      return 0;
    }
    _attachment_count[ac.atom()] = ac.count();
    _ncon += ac.count();
  }
  return 1;
}

int
SafeFragment::DebugPrint(std::ostream& output) const {
  output << "SafeFragment smiles " << _smiles << " natoms " << _natoms << " ncon " << _ncon << '\n';
  output << "first";;
  for (int f : _first_digit) {
    output << ' ' << f << " '" << _smiles[f] << "'";
  }
  output << '\n';

  return output.good();
}

int
SafeFragment::Build(const const_IWSubstring& smi, isotope_t attachment_isotope) {
  Reset();
  _attachment_isotope = attachment_isotope;
  const int nchars = smi.length();
  // cerr << "SafeFragment::Build from '" << smi << "'\n";
  // Must have at least an atomic symbol followed by % and a two digit ring number.
  if (nchars < 4) {
    cerr << "SafeFragment::Build:too short '" << smi << "'\n";
    return 0;
  }

  // All two-digit labels must be SAFE connections to other fragments.
  // Internal two-digit ring closures are outside this tool's input convention.
  const_IWSubstring smiles(smi);
  smiles.truncate_at_first(' ');
  bool seen[100] = {};
  IWString tmp;
  tmp.reserve(smiles.length());
  // A connection label following a branch refers to its anchor atom.
  atom_number_t current_atom = INVALID_ATOM_NUMBER;
  std::vector<atom_number_t> branches;
  for (int i = 0; i < smiles.length(); ++i) {
    if (smiles[i] == kOpenParen) {
      branches.push_back(current_atom);
    } else if (smiles[i] == kCloseParen) {
      if (branches.empty()) {
        cerr << "SafeFragment::Build:unmatched branch close\n";
        return 0;
      }
      current_atom = branches.back();
      branches.pop_back();
    } else if (smiles[i] == '.') {
      current_atom = INVALID_ATOM_NUMBER;
    }
    if (smiles[i] == kOpenBracket) {
      _attachment_count.push_back(0);
      current_atom = _attachment_count.size() - 1;
      do {
        tmp << smiles[i];
      } while (smiles[i] != kCloseBracket && ++i < smiles.length());
      continue;
    }
    if (std::isalpha(static_cast<unsigned char>(smiles[i])) || smiles[i] == '*') {
      _attachment_count.push_back(0);
      current_atom = _attachment_count.size() - 1;
      const char c = smiles[i];
      tmp << c;
      if (i + 1 < smiles.length() &&
          ((c == 'C' && smiles[i + 1] == 'l') ||
           (c == 'B' && smiles[i + 1] == 'r'))) {
        tmp << smiles[++i];
      }
      continue;
    }
    if (smiles[i] != kPercent) {
      tmp << smiles[i];
      continue;
    }
    if (i + 2 >= smiles.length() ||
        !std::isdigit(static_cast<unsigned char>(smiles[i + 1])) ||
        !std::isdigit(static_cast<unsigned char>(smiles[i + 2]))) {
      cerr << "SafeFragment::Build:invalid %nn ring label '" << smiles << "'\n";
      return 0;
    }
    const int label = (smiles[i + 1] - '0') * 10 + smiles[i + 2] - '0';
    if (seen[label]) {
      cerr << "SafeFragment::Build:internal two-digit ring closures are unsupported\n";
      return 0;
    }
    seen[label] = true;
    if (current_atom == INVALID_ATOM_NUMBER) {
      cerr << "SafeFragment::Build:connection label without an atom\n";
      return 0;
    }
    ++_attachment_count[current_atom];
    _first_digit << (i + 1);
    i += 2;
  }

  if (! _m.build_from_smiles(tmp)) {
    cerr << "SafeFragment::Build:invalid smiles '" << tmp << "' from '" << smi << "'\n";
    return 0;
  }

  if (_m.number_fragments() != 1) {
    cerr << "SafeFragment::Build:expected a single connected fragment '" << smi << "'\n";
    return 0;
  }

  _smiles = smi;
  _smiles.truncate_at_first(' ');
  _natoms = _m.natoms();
  _nrings = _m.nrings();
  _ncon = _first_digit.number_elements();

  for (const Ring* r : _m.sssr_rings()) {
    _ring_sizes.add_if_not_already_present(r->size());
  }

  if (_attachment_count.size() != static_cast<size_t>(_natoms) || _ncon == 0) {
    cerr << "SafeFragment::Build:invalid attachment positions\n";
    return 0;
  }
  for (int i = 0; i < _natoms; ++i) {
    if (_attachment_count[i] > 0 &&
        !IsAttachmentIsotope(_m.isotope(i), _attachment_isotope)) {
      cerr << "SafeFragment::Build:no attachment isotopes at connection atom " << i << '\n';
      return 0;
    }
  }
  ComputeAttachmentDistance();

  _mformula.Build(_m);

  return 1;
}

int
SafeFragment::ProcessSquareBracket(const IWString& smi, int &i, int& next_ring,
                     int count, IWString& destination) {
  assert(smi[i] == kOpenBracket);
  destination << kOpenBracket;
  ++i;

  // Should not happen.
  if (i == smi.length()) {
    return 0;
  }

  for ( ;i < smi.length(); ++i) {
    destination << smi[i];
    if (smi[i] == kCloseBracket) {
      break;
    }
  }

  if (count > 0) {
    // Skip over any ring closures already present.
    for ( ; (i + 1) < smi.length() && std::isdigit(smi[i + 1]); ++i) {
      destination << smi[i + 1];
    }
    for (int j = 0; j < count; ++j) {
      if (next_ring > 99) {
        cerr << "SafeFragment::ProcessSquareBracket:no available two-digit ring label\n";
        return 0;
      }
      destination << kPercent;
      _first_digit << destination.length();
      destination << next_ring++;
    }
  }

  return 1;
}

int
SafeFragment::Build(const dicer_data::DicerFragment& proto, isotope_t attachment_isotope) {
  Reset();
  _attachment_isotope = attachment_isotope;
  IWString smi = proto.smi();
  if (smi.empty()) {
    cerr << "SafeFragment::Build:empty smiles " << proto.ShortDebugString() << '\n';
    return 0;
  }
  if (smi.contains('%')) {
    cerr << "SafeFragment::Build:internal two-digit ring closures are unsupported\n";
    return 0;
  }
  if (! _m.build_from_smiles(smi)) {
    cerr << "SafeFragment::Build:invalid smiles " << proto.ShortDebugString() << '\n';
    return 0;
  }

  if (_m.number_fragments() != 1) {
    cerr << "SafeFragment::Build:expected a single connected fragment "
         << proto.ShortDebugString() << '\n';
    return 0;
  }

  _m.set_name(proto.par());

  _mformula.Build(_m);

  _natoms = _m.natoms();
  _nrings = _m.nrings();
  for (const Ring* ring : _m.sssr_rings()) {
    _ring_sizes.add_if_not_already_present(ring->size());
  }
  // cerr << "SafeFragment::build:smiles " << smi << " natoms " << _natoms << '\n';

  if (!ReadAttachmentCounts(proto)) {
    return 0;
  }
  if (_ncon == 0) {
    cerr << "SafeFragment::Build:no attachment isotopes " << proto.ShortDebugString() << '\n';
    return 0;
  }
  ComputeAttachmentDistance();

  // The smiles that is read does not have the %nn ring opening/closing motifs.
  // We insert those after the isotopic labels.

  IWString tmp;
  tmp.reserve(smi.length() + 9);
  int next_ring = 11;
  int atom = 0;
  for (int i = 0; i < smi.length(); ++i) {
    const char c = smi[i];
    if (c == kOpenBracket) {
      if (!ProcessSquareBracket(smi, i, next_ring, _attachment_count[atom++], tmp)) {
        return 0;
      }
    } else {
      tmp << c;
      if (std::isalpha(static_cast<unsigned char>(c)) || c == '*') {
        const int symbol_length = _m.atomic_symbol(atom++).length();
        for (int j = 1; j < symbol_length; ++j) {
          tmp << smi[++i];
        }
      }
    }
  }

  // cerr << "from " << smi << " transform to '" << tmp << " atoms " << _natoms << '\n';
  _smiles = tmp;

  return 1;
}

int
SafeFragment::SameNumbers(const SafeFragment& f2, IWString& new_smiles) const {
  if (_first_digit.size() != f2._first_digit.size()) {
    cerr << "SafeFragment::SameNumbers:attachment count mismatch\n";
    return 0;
  }
  new_smiles = f2._smiles;

  // Now copy our ring numbers to `new_smiles`.
  const int nf = _first_digit.number_elements();
  for (int i = 0; i < nf; ++i) {
    new_smiles[f2._first_digit[i]] = _smiles[_first_digit[i]];
    new_smiles[f2._first_digit[i] + 1] = _smiles[_first_digit[i] + 1];
  }

  return 1;
}

void
FragmentIndex::Build(std::vector<const SafeFragment*> fragments) {
  _connections.clear();
  _fragments = std::move(fragments);
  if (_fragments.empty()) {
    return;
  }
  std::sort(_fragments.begin(), _fragments.end(),
            [](const SafeFragment* lhs, const SafeFragment* rhs) {
              if (lhs->ncon() != rhs->ncon()) {
                return lhs->ncon() < rhs->ncon();
              }
              return lhs->natoms() < rhs->natoms();
            });
  _connections.resize(_fragments.back()->ncon() + 1);
  for (size_t i = 0; i < _fragments.size(); ++i) {
    const SafeFragment& fragment = *_fragments[i];
    auto& group = _connections[fragment.ncon()];
    if (group.buckets.empty() || group.buckets.back().natoms != fragment.natoms()) {
      group.buckets.push_back({fragment.natoms(), i});
    }
    group.end = i + 1;
  }
}

std::span<const SafeFragment* const>
FragmentIndex::Candidates(int ncon, int min_atoms, int max_atoms) const {
  if (ncon < 0 || static_cast<size_t>(ncon) >= _connections.size() ||
      min_atoms > max_atoms) {
    return {};
  }
  const auto& group = _connections[ncon];
  const auto first = std::lower_bound(
      group.buckets.begin(), group.buckets.end(), min_atoms,
      [](const AtomBucket& bucket, int atoms) { return bucket.natoms < atoms; });
  if (first == group.buckets.end() || first->natoms > max_atoms) {
    return {};
  }
  const auto last = std::upper_bound(
      first, group.buckets.end(), max_atoms,
      [](int atoms, const AtomBucket& bucket) { return atoms < bucket.natoms; });
  const size_t end = last == group.buckets.end() ? group.end : last->first;
  return {_fragments.data() + first->first, end - first->first};
}

}  // namespace safe_generate
