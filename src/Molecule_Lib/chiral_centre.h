#ifndef MOLECULE_LIB_CHIRAL_CENTRE_H_
#define MOLECULE_LIB_CHIRAL_CENTRE_H_

#include <iostream>

#include "Foundational/iwaray/iwaray.h"
#include "Foundational/iwstring/iwstring.h"

#include "iwmtypes.h"

class Molecule;
class Bond;

#define CHIRAL_CONNECTION_IS_IMPLICIT_HYDROGEN (kInvalidAtomNumber - 4)
#define CHIRAL_CONNECTION_IS_LONE_PAIR         (kInvalidAtomNumber - 5)

inline constexpr int kChiralConnectionIsImplicitHydrogen = (kInvalidAtomNumber - 4);
inline constexpr int kChiralConnectionIsLonePair = (kInvalidAtomNumber - 5);

enum class ChiralPoint {
  kTopFront = 0,
  kTopBack = 1,
  kLeftDown = 2,
  kRightDown = 3
};

/*
  There is an unusual twist to the Chiral_Centre class.
  It is used to not only describe chiral centres who's chirality
  is known, but also to identify chiral centres who's chirality
  is undetermined.

  The flag _chirality_known indicates this. When 0 == _chirality_known,
  the object will not add any chirality specifiers to a smiles

*/

// Design notes (not implemented; recorded for later consideration).
//
// Indexed access to the centre and its connections, e.g. c[k] for k in 0..4, was
// considered. The five atom members (_a, _top_front, _top_back, _left_down,
// _right_down) are kept as separate named fields. Options considered:
//
//   * operator[] with index 0 = centre and 1..4 = connections, or index 0..3 =
//     attached atoms only. Index 0 meaning differs between the two, so the
//     meaning would need to be stated explicitly. Implicit hydrogens and lone
//     pairs are stored as the negative sentinels above, so an iterator must
//     either skip them or report them.
//
//   * Storing the five values as atom_number_t _atoms[5] in the order centre,
//     top_front, top_back, left_down, right_down. The named accessors would then
//     return _atoms[kCentre], _atoms[kTopFront] and so on. This makes operator[]
//     a single indexed load with no branch. Rejected for now because every member
//     function that uses the named fields would need to change.
//
//   * Keeping the named fields and requiring them to be contiguous, so that
//     cbegin()/cend() can view them as an array. This avoids touching the member
//     functions, but depends on the layout. If implemented:
//       - keep all data members private, with no virtual functions or base
//         classes, so that std::is_standard_layout_v<Chiral_Centre> holds;
//       - add static_asserts that sizeof(Chiral_Centre) and the offsets of the
//         five atom members match the array layout, so that a change to the
//         member order or a new member between them fails the build;
//       - add a unit test that writes each named field and reads it back
//         through the array index;
//       - do not use a union with an anonymous struct, since reading an
//         inactive union member is undefined behaviour in standard C++.
//     std::span<const atom_number_t, 5> is a non-owning view of the five values.
//
// Python exposure was also considered. It is probably of little value, since
// Python code gets the centre through the molecule and can call the named
// accessors directly.

class Chiral_Centre
{
  private:
    atom_number_t _a;

    atom_number_t _top_front, _top_back, _left_down, _right_down;

    //  Pointers to the four attachment fields, indexed by ChiralPoint. This lets
    //  operator[] index them without a switch, and keeps the named fields as they are.
    static constexpr atom_number_t Chiral_Centre::* kAttachmentMembers[4] = {
        &Chiral_Centre::_top_front, &Chiral_Centre::_top_back,
        &Chiral_Centre::_left_down, &Chiral_Centre::_right_down};

    int _chirality_known;

// Private functions

    int _discern_clockwise (IWString & smiles,
                            const int * zorder,
                            atom_number_t south_west,
                            atom_number_t north,
                            atom_number_t south_east,
                            const resizable_array<atom_number_t> & ring_openings,
                            const resizable_array<atom_number_t> & ring_closures) const;

    void _default_values ();

  public:
    Chiral_Centre (atom_number_t);
    Chiral_Centre (const Chiral_Centre &);
    ~Chiral_Centre ();

    int ok () const;
    int debug_print (std::ostream &) const;

    atom_number_t a () const { return _a;}
    atom_number_t centre() const { return _a;}
    void set_centre (atom_number_t s) { _a = s;}     // no checking

    int invert ();

//  Note that mdl.cc uses the value of _chirality_known as a
//  temporary storage for the type of the chiral centre, so
//  make sure we don't ever change this feature. Could get
//  around it by making mdl.cc allocate an array of chirality
//  types....

    int  chirality_known () const { return _chirality_known;}
    void set_chirality_known (int i) { _chirality_known = i;}

    int complete () const;

//  Here connections include things like implicit hydrogens

    int number_connections_specified() const;

//  Here atoms mean actual atom numbers

    int number_atoms_specified () const;

    int involves (atom_number_t at) const;

    int involves (atom_number_t, atom_number_t) const;

    int implicit_hydrogen_count () const;
    int lone_pair_count () const;

    int centre_atom_has_a_lone_pair ();

    void adjust_for_loss_of_atom (atom_number_t);
    int  adjust_atom_numbers (const int * xref);

    int  convert_to_implicit_hydrogen (atom_number_t);

    int top_front () const { return _top_front;}
    int top_back  () const { return _top_back;}
    int left_down () const { return _left_down;}
    int right_down () const { return _right_down;}

    //  The four attachment points, in ChiralPoint order: index 0 is top front,
    //  1 top back, 2 left down, 3 right down. The centre is not included, use
    //  centre(). Entries may be negative (implicit hydrogen or lone pair).
    static constexpr int kNumberOfAttachments = 4;

    atom_number_t operator[](ChiralPoint p) const;

    class const_iterator {
      public:
        const_iterator(const Chiral_Centre* c, int i) : _c(c), _i(i) {}

        atom_number_t operator*() const {
          return (*_c)[static_cast<ChiralPoint>(_i)];
        }
        const_iterator& operator++() { ++_i; return *this; }
        bool operator!=(const const_iterator& rhs) const { return _i != rhs._i; }

      private:
        const Chiral_Centre* _c;
        int _i;
    };

    const_iterator begin() const { return const_iterator(this, 0); }
    const_iterator end() const { return const_iterator(this, kNumberOfAttachments); }

    //  Names for messages. Short: "TF", "TB", "LD", "RD".
    //  Long: "top front", "top back", "left down", "right down".
    static const char* short_name(ChiralPoint p);
    static const char* long_name(ChiralPoint p);

    int set_top_front (atom_number_t ntf);
    int set_top_back  (atom_number_t ntb);
    int set_left_down (atom_number_t nld);
    int set_right_down (atom_number_t nrd);

    int got_ring_opening_bond (int ring_number, int chiral_count);
    int got_ring_closure_bond (int ring_number, atom_number_t a);

    int mdl_stereo_centre_value () const;

    int mdl_stereo_centre_value (atom_number_t sw,
                                 atom_number_t north,
                                 atom_number_t se) const;


    int append_smiles_chirality_symbol (IWString & smiles, const int * zorder,
                         atom_number_t previous_atom,
                         const resizable_array<const Bond *> & ring_opening_bonds,
                         const resizable_array<atom_number_t> & ring_closures) const;

    //  add_molecule uses this function to copy chiral centres from one molecule to another
    int make_copy (const Chiral_Centre *);

    // If we are creating a chiral centre in a newly created subset, then `xref` will contain
    // a translation from atom numbers in the parent to atom numbers in the subset.
    int make_copy (const Chiral_Centre &, const int* xref);

//  When we make implicit hydrogens explicit, we need a means of telling
//  a chiral centre what the new atom number is

    int implicit_hydrogen_is_now_atom_number(atom_number_t);

    int lone_pair_is_now_atom_number(atom_number_t);

//  Similarly, when we break a bond, we may have an atom which now becomes an
//  implicit hydrogen or a lone pair

    int atom_is_now_implicit_hydrogen (atom_number_t);
    int atom_is_now_lone_pair         (atom_number_t);

    int change_atom_number (atom_number_t, atom_number_t);
    int move_atom_to_end_of_atom_list (atom_number_t, int);

    int atom_numbers_are_swapped (atom_number_t, atom_number_t);

    int make_top_front (atom_number_t);

//  The Molecule::create_subset often needs to know whether or not the
//  atoms in this chiral centre are all in the subset

    bool all_atoms_in_subset (const int *, int flag) const;

    // Counts the number of explicit atoms for which subset[i] == flag.
    int atoms_in_subset(const int* subset, int flag) const;

//  Unique smiles with chirality need a means of providing a -1,0,1 ranking
//  for the atoms involved in a chiral centre

    int orientation (const unsigned int *) const;

    int influence (const unsigned int *, atom_number_t, atom_number_t) const;
    int influence (const unsigned int *, atom_number_t) const;

//  A convenient way of cycling through all the atoms in a Chiral_Centre object. Note that
//  it does not return any implicit hydrogens or lone pairs

    atom_number_t next_atom (int &) const;

    int set_vector (int *, int) const;

    void new_atom_numbers (const int *);     // someone is changing the atoms in the molecule

    // Swap two atoms.
    int swap_atoms(ChiralPoint a1, ChiralPoint a2);
};

// return true if `c == kChiralConnectionIsImplicitHydrogen`.
extern bool IsChiralImplicitHydrogen(int c);
// return true if `c == kChiralConnectionIsLonePair`.
extern bool IsChiralLonePair(int c);

#endif  // MOLECULE_LIB_CHIRAL_CENTRE_H_
