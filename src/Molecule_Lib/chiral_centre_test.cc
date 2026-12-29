// Tests for indexed access, iteration and names of the attachments of Chiral_Centre.

#include <vector>

#include "gtest/gtest.h"

#include "chiral_centre.h"

namespace {

// Centre 5 with attachments 1, 2, 3, 4 in top front, top back, left down,
// right down order.
Chiral_Centre
MakeCentre() {
  Chiral_Centre c(5);
  c.set_top_front(1);
  c.set_top_back(2);
  c.set_left_down(3);
  c.set_right_down(4);
  return c;
}

std::vector<atom_number_t>
Attachments(const Chiral_Centre& c) {
  std::vector<atom_number_t> result;
  for (atom_number_t a : c) {
    result.push_back(a);
  }
  return result;
}

TEST(ChiralCentreIterator, YieldsAttachmentsInChiralPointOrder) {
  Chiral_Centre c = MakeCentre();
  EXPECT_EQ(Attachments(c), (std::vector<atom_number_t>{1, 2, 3, 4}));
}

TEST(ChiralCentreIterator, CentreIsNotIncluded) {
  Chiral_Centre c = MakeCentre();
  for (atom_number_t a : Attachments(c)) {
    EXPECT_NE(a, c.centre());
  }
  EXPECT_EQ(Chiral_Centre::kNumberOfAttachments, 4);
}

TEST(ChiralCentreIterator, NegativeSentinelsAreReturnedAsStored) {
  Chiral_Centre c(5);
  c.set_top_front(kChiralConnectionIsImplicitHydrogen);
  c.set_top_back(kChiralConnectionIsLonePair);
  c.set_left_down(3);
  c.set_right_down(4);
  EXPECT_EQ(Attachments(c),
            (std::vector<atom_number_t>{kChiralConnectionIsImplicitHydrogen,
                                        kChiralConnectionIsLonePair, 3, 4}));
}

TEST(ChiralCentreIndex, MatchesNamedAccessors) {
  Chiral_Centre c = MakeCentre();
  EXPECT_EQ(c[ChiralPoint::kTopFront], c.top_front());
  EXPECT_EQ(c[ChiralPoint::kTopBack], c.top_back());
  EXPECT_EQ(c[ChiralPoint::kLeftDown], c.left_down());
  EXPECT_EQ(c[ChiralPoint::kRightDown], c.right_down());
}

TEST(ChiralCentreIndex, SettersAreVisibleThroughIndex) {
  Chiral_Centre c = MakeCentre();
  ASSERT_EQ(c.set_left_down(9), 1);
  EXPECT_EQ(c[ChiralPoint::kLeftDown], 9);
  EXPECT_EQ(c.left_down(), 9);
  EXPECT_EQ(Attachments(c), (std::vector<atom_number_t>{1, 2, 9, 4}));
}

TEST(ChiralCentreIndex, NamedAccessorsSeeIndexedWrites) {
  Chiral_Centre c = MakeCentre();
  c.set_top_back(7);
  EXPECT_EQ(c.top_back(), 7);
}

TEST(ChiralCentreIterator, WorksOnConstObject) {
  const Chiral_Centre c = MakeCentre();
  EXPECT_EQ(Attachments(c), (std::vector<atom_number_t>{1, 2, 3, 4}));
}

TEST(ChiralCentreIterator, CopyHasSameAttachments) {
  Chiral_Centre c = MakeCentre();
  Chiral_Centre d(c);
  EXPECT_EQ(Attachments(d), Attachments(c));
}

TEST(ChiralCentreCopy, PreservesKnownAndUnknownChirality) {
  for (int known : {0, 1, 2}) {
    Chiral_Centre original = MakeCentre();
    original.set_chirality_known(known);
    const Chiral_Centre copy(original);
    EXPECT_EQ(copy.centre(), original.centre());
    EXPECT_EQ(Attachments(copy), Attachments(original));
    EXPECT_EQ(copy.chirality_known(), known);
    EXPECT_EQ(copy.complete(), original.complete());
  }
}

TEST(ChiralCentreNames, ShortNames) {
  EXPECT_STREQ(Chiral_Centre::short_name(ChiralPoint::kTopFront), "TF");
  EXPECT_STREQ(Chiral_Centre::short_name(ChiralPoint::kTopBack), "TB");
  EXPECT_STREQ(Chiral_Centre::short_name(ChiralPoint::kLeftDown), "LD");
  EXPECT_STREQ(Chiral_Centre::short_name(ChiralPoint::kRightDown), "RD");
}

TEST(ChiralCentreNames, LongNames) {
  EXPECT_STREQ(Chiral_Centre::long_name(ChiralPoint::kTopFront), "top front");
  EXPECT_STREQ(Chiral_Centre::long_name(ChiralPoint::kTopBack), "top back");
  EXPECT_STREQ(Chiral_Centre::long_name(ChiralPoint::kLeftDown), "left down");
  EXPECT_STREQ(Chiral_Centre::long_name(ChiralPoint::kRightDown), "right down");
}

}  // namespace
