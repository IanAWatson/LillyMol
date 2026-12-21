#include <algorithm>
#include <cmath>
#include <cctype>
#include <string_view>
#include <limits>

#include "Foundational/iwmisc/sparse_fp_creator.h"

#include "Molecule_Lib/molecule.h"

#include "mformula.h"

namespace mformula {

constexpr int kMFCarbon = 0;
constexpr int kMFArCarbon = 1;
constexpr int kMFNitrogen = 2;
constexpr int kMFArNitrogen = 3;
constexpr int kMFOxygen = 4;
constexpr int kMFArOxygen = 5;
constexpr int kMFFluorine = 6;
constexpr int kMFPhosphorus = 7;
constexpr int kMFSulphur = 8;
constexpr int kMFArSulphur = 9;
constexpr int kMFChlorine = 10;
constexpr int kMFBromine = 11;
constexpr int kMFIodine = 12;
constexpr int kHydrogenOnHeteroatom = 13;
constexpr int kHydrogenAromatic = 14;
constexpr int kHydrogen = 15;
constexpr int kRingAtom = 16;
// constexpr int kMFOther = 17;  in header.

// in some cases, we want to just check element counts.
// for (int i = 0; i < kLastElement; ++i)
constexpr int kLastElement = 13;

void
MFormula::ZeroCountArray() {
  std::fill_n(_count, kMFOther + 1, 0);

  _natoms = 0;
  _initialised = 0;
}

MFormula::MFormula() {
  ZeroCountArray();

  _initialised = 0;

  _consider_aromatic = 1;
}

int
MFormula::Build(Molecule& m) {
  if (_consider_aromatic) {
    m.compute_aromaticity_if_needed();
  }

  ZeroCountArray();

  for (int i = 0; i < m.natoms(); ++i) {
    Build(m, i);
  }

  _initialised = 1;

  return 1;
}

// Build a particular atom
int
MFormula::Build(Molecule& m, atom_number_t i) {
  ++_natoms;
  atomic_number_t z = m.atomic_number(i);
  if (z == 6){
    if (! _consider_aromatic || ! m.is_aromatic(i)) {
      ++_count[kMFCarbon];
    } else {
      ++_count[kMFArCarbon];
    }
  } else if (z == 7) {
    if (! _consider_aromatic || ! m.is_aromatic(i)) {
      ++_count[kMFNitrogen];
    } else {
      ++_count[kMFArNitrogen];
    }
  } else if (z == 8) {
    if (! _consider_aromatic || ! m.is_aromatic(i)) {
      ++_count[kMFOxygen];
    } else {
      ++_count[kMFArOxygen];
    }
  } else if (z == 9) {
    ++_count[kMFFluorine];
  } else if (z == 15) {
    ++_count[kMFPhosphorus];
  } else if (z == 16) {
    if (! _consider_aromatic || ! m.is_aromatic(i)) {
      ++_count[kMFSulphur];
     } else {
      ++_count[kMFArSulphur];
     }
  } else if (z == 17) {
    ++_count[kMFChlorine];
  } else if (z == 35) {
    ++_count[kMFBromine];
  } else if (z == 53) {
    ++_count[kMFIodine];
  } else {
    ++_count[kMFOther];
  }

  if (_include_hydrogens) {
    if (int hcount = m.hcount(i); hcount > 0) {
      if (z != 6) {
        ++_count[kHydrogenOnHeteroatom];
      } else if (_consider_aromatic && m.is_aromatic(i)) {
        ++_count[kHydrogenAromatic];
      } else {
        ++_count[kHydrogen];
      }
    }
  }

  if (! _consider_aromatic) {
    return 1;
  }

  if (int rbc = m.ring_bond_count(i); rbc > 0) {
    ++_count[kRingAtom];
  }

  return 1;
}

int
MFormula::Build(Molecule& m, const Set_of_Atoms& embedding) {
  ZeroCountArray();
  for (atom_number_t a : embedding) {
    Build(m, a);
  }

  _initialised = 1;

  return 1;
}

int
MFormula::Build(Molecule& m, const int* include_atom) {
  ZeroCountArray();
  for (int i = 0; i < m.natoms(); ++i) {
    if (nullptr != include_atom && 0 == include_atom[i]) {
      continue;
    }
    Build(m, i);
  }

  _initialised = 1;

  return 1;
}

bool
MFormula::IsElementSubset(const MFormula& rhs) const {
  for (int i = 0; i <= kMFOther; ++i) {
    if (_count[i] > rhs._count[i]) {
      return false;
    }
  }

  return true;
}

uint32_t
MFormula::Diff(const MFormula& rhs) const {
  assert(_initialised);
  assert(rhs._initialised);

  uint32_t rc = 0;
  for (int i = 0; i <= kMFOther; ++i) {
    if (_count[i] == rhs._count[i]) {
    } else if (_count[i] < rhs._count[i]) {
      rc += rhs._count[i] - _count[i];
    } else {
      rc += _count[i] - rhs._count[i];
    }
  }

  return rc;
}

void
MFormula::ApplyLogCountScaling(Sparse_Fingerprint_Creator& sfc) const {
  const float denom = std::log(_log_d);

  for (int i = 0; i < kMFOther; ++i) {
    if (_count[i] == 0) {
      continue;
    }
    int c = static_cast<int>(_log_s * std::log(_count[i] + 1) / denom);
    // We don't worry about overflow in `c`, `sfc` takes care of that.
    sfc.hit_bit(i, c);
  }
}

int
MFormula::ToSparseFingerprint(IWString& destination) const {
  Sparse_Fingerprint_Creator sfc;
  if (_log_s > 0.0f) {
    ApplyLogCountScaling(sfc);
  } else {
    for (int i = 0; i <= kMFOther; ++i) {
      if (_count[i] > 0) {
        sfc.hit_bit(i, _count[i]);
      }
    }
  }

  return sfc.daylight_ascii_form_with_counts_encoded(destination);
}

int
MFormula::ToFixedCountedFingerprint(int* destination, int n) const {
  if (destination == nullptr || n < kMFOther + 1) {
    return 0;
  }

  std::fill_n(destination, n, 0);

  if (_log_s > 0.0f) {
    const float denom = std::log(_log_d);
    for (int i = 0; i <= kMFOther; ++i) {
      if (_count[i] == 0) {
        continue;
      }
      int c = static_cast<int>(_log_s * std::log(_count[i] + 1) / denom);
      if (c > std::numeric_limits<uint8_t>::max()) {
        c = std::numeric_limits<uint8_t>::max();
      }
      destination[i] = c;
    }
  } else {
    for (int i = 0; i <= kMFOther; ++i) {
      destination[i] = std::min(_count[i], static_cast<int>(std::numeric_limits<uint8_t>::max()));
    }
  }

  return 1;
}

MFormula::Key
MFormula::CountKey() const {
  Key result;
  std::copy_n(_count, result.size(), result.begin());
  return result;
}

size_t
MFormula::KeyHash::operator()(const Key& key) const {
  size_t result = 0;
  for (int count : key) {
    result ^= static_cast<size_t>(count) + 0x9e3779b9U + (result << 6) + (result >> 2);
  }
  return result;
}

int
MFormula::Build(const IWString& smiles) {
  return Build(const_IWSubstring(smiles));
}

int
MFormula::Build(const const_IWSubstring& smiles) {
  ZeroCountArray();
  const int n = smiles.length();
  for (int i = 0; i < n; ++i) {
    unsigned char c = smiles[i];
    if (std::isspace(c)) {
      break;
    }
    std::string_view symbol;
    if (c == '[') {
      ++i;
      while (i < n && std::isdigit(static_cast<unsigned char>(smiles[i]))) {
        ++i;
      }
      const int start = i;
      // The whole bracket element symbol matters: Na is not N, nor Si S.
      if (i < n && std::isalpha(static_cast<unsigned char>(smiles[i]))) {
        ++i;
        while (i < n && std::islower(static_cast<unsigned char>(smiles[i]))) {
          ++i;
        }
      } else if (i < n && smiles[i] == '*') {
        ++i;
      }
      if (i == start) [[unlikely]] {
        ZeroCountArray();
        return 0;
      }
      symbol = std::string_view(smiles.rawchars() + start, i - start);
      while (i < n && smiles[i] != ']' &&
             !std::isspace(static_cast<unsigned char>(smiles[i]))) {
        ++i;
      }
      if (i == n || smiles[i] != ']') [[unlikely]] {
        ZeroCountArray();
        return 0;
      }
    } else if (std::isalpha(c) || c == '*') {
      const int start = i;
      if (i + 1 < n && ((c == 'C' && smiles[i + 1] == 'l') ||
                        (c == 'B' && smiles[i + 1] == 'r'))) {
        ++i;
      }
      symbol = std::string_view(smiles.rawchars() + start, i - start + 1);
    } else {
      continue;
    }

    int slot = kMFOther;
    if (symbol == "C" || symbol == "c") {
      slot = kMFCarbon;
    } else if (symbol == "N" || symbol == "n") {
      slot = kMFNitrogen;
    } else if (symbol == "O" || symbol == "o") {
      slot = kMFOxygen;
    } else if (symbol == "F") {
      slot = kMFFluorine;
    } else if (symbol == "P" || symbol == "p") {
      slot = kMFPhosphorus;
    } else if (symbol == "S" || symbol == "s") {
      slot = kMFSulphur;
    } else if (symbol == "Cl") {
      slot = kMFChlorine;
    } else if (symbol == "Br") {
      slot = kMFBromine;
    } else if (symbol == "I") {
      slot = kMFIodine;
    }
    ++_count[slot];
    ++_natoms;
  }
  _initialised = _natoms > 0;
  return _natoms;
}

bool
MFormula::IsSubset(const MFormula& rhs) const {
  for (int i = 0; i < kMFOther; ++i) {
    if (_count[i] > rhs._count[i]) {
      return false;
    }
  }

  return true;
}
bool
MFormula::IsElementCountSubset(const MFormula& rhs) const {
  for (int i = 0; i <kLastElement; ++i) {
    if (_count[i] > rhs._count[i]) {
      return false;
    }
  }

  return true;
}

int
MFormula::Carbon() const {
  return _count[kMFCarbon];
}
int
MFormula::Nitrogen() const {
  return _count[kMFNitrogen];
}
int
MFormula::Oxygen() const {
  return _count[kMFOxygen];
}
int
MFormula::Fluorine() const {
  return _count[kMFFluorine];
}
int
MFormula::Phosphorus() const {
  return _count[kMFPhosphorus];
}
int
MFormula::Sulphur() const {
  return _count[kMFSulphur];
}
int
MFormula::Chlorine() const {
  return _count[kMFChlorine];
}
int
MFormula::Bromine() const {
  return _count[kMFBromine];
}
int
MFormula::Iodine() const {
  return _count[kMFIodine];
}

}  // namespace mformula
