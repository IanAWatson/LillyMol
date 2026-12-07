#include "md5.h"

#include <algorithm>
#include <limits>
#include <string>

#include "gtest/gtest.h"

namespace {

static_assert(sizeof(UINT2) == 2);
static_assert(sizeof(UINT4) == 4);

std::string
Digest(std::string input, unsigned int chunk_size) {
  MD5_CTX context;
  MD5Init(&context);
  auto* bytes = reinterpret_cast<unsigned char*>(input.data());
  // A zero-length update must also be harmless, including between real updates.
  MD5Update(&context, bytes, 0);
  for (size_t offset = 0; offset < input.size(); offset += chunk_size) {
    const unsigned int count = std::min<size_t>(chunk_size, input.size() - offset);
    MD5Update(&context, bytes + offset, count);
    MD5Update(&context, bytes + offset, 0);
  }
  unsigned char digest[16];
  MD5Final(digest, &context);
  constexpr char kHex[] = "0123456789abcdef";
  std::string result;
  result.reserve(32);
  for (unsigned char byte : digest) {
    result.push_back(kHex[byte >> 4]);
    result.push_back(kHex[byte & 15]);
  }
  return result;
}

// RFC 1321 reference test vectors, appendix A.5.
TEST(MD5, ReferenceVectors) {
  struct TestCase {
    const char* _input;
    const char* _expected;
  };

  constexpr TestCase cases[] = {
      {"", "d41d8cd98f00b204e9800998ecf8427e"},
      {"a", "0cc175b9c0f1b6a831c399e269772661"},
      {"abc", "900150983cd24fb0d6963f7d28e17f72"},
      {"message digest", "f96b697d7cb7938d525a2f31aaf161d0"},
      {"abcdefghijklmnopqrstuvwxyz", "c3fcd3d76192e4007dfb496cca67e13b"},
      {"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789",
       "d174ab98d277d9f5a5611c2c9f419d9f"},
      {"12345678901234567890123456789012345678901234567890123456789012345678901234567890",
       "57edf4a22be3c955ac49da2e2107b67a"},
  };
  for (const TestCase& test : cases) {
    for (unsigned int chunk : {1u, 7u, 63u, 64u, 65u, 128u}) {
      EXPECT_EQ(Digest(test._input, chunk), test._expected)
          << test._input << " chunk " << chunk;
    }
  }
}

TEST(MD5, MillionAs) {
  EXPECT_EQ(Digest(std::string(1000000, 'a'), 1000), "7707d6ae4e027c70eea2a935c2296f21");
}

TEST(MD5, BitCountCarriesBetween32BitWords) {
  for (UINT4 high : {UINT4{0}, UINT4{7}, std::numeric_limits<UINT4>::max()}) {
    MD5_CTX context{};
    MD5Init(&context);
    context.count[0] = 0xfffffff8u;
    context.count[1] = high;
    unsigned char byte = 0;
    MD5Update(&context, &byte, 1);
    EXPECT_EQ(context.count[0], 0u);
    EXPECT_EQ(context.count[1], static_cast<UINT4>(high + 1));
  }
}

// Binary payloads include zero bytes and exercise the one-/two-block padding
// boundary. Expected digests were independently computed with Python hashlib.
TEST(MD5, BinaryPaddingBoundaries) {
  struct TestCase {
    size_t _length;
    const char* _expected;
  };

  constexpr TestCase cases[] = {
      {55, "6912ee65fff2d9f9ce2508cddf8bcda0"},
      {56, "51fdd1acda72405dfdfa03fcb85896d7"},
      {57, "5320ef4c17ef34a0cf2db763338d25eb"},
      {63, "48a6295221902e8e0938f773a7185e72"},
      {64, "b2d3f56bc197fd985d5965079b5e7148"},
      {65, "8bd7053801c768420faf816fadba971c"},
      {119, "1c772251899a7ff007400b888d6b2042"},
      {120, "b7ba1efc6022e9ed272f00b8831e26e6"},
      {121, "b0b2d719a838db877b6d6571a39a1cdc"},
      {127, "8402b21e7bc7906493bae0dac017f1f9"},
      {128, "37eff01866ba3f538421b30b7cbefcac"},
      {129, "46f986692847558fc38b0cece591c20f"},
      {255, "158fbd8552a4d0bfe0a8667be32f9892"},
      {256, "f37caf20c55a8b74b224b3164409ad2d"},
      {1024, "9ee0a0e0c0bc0f1ff29d663d1fdf0743"},
  };
  for (const TestCase& test : cases) {
    std::string input(test._length, '\0');
    for (size_t i = 0; i < input.size(); ++i) {
      input[i] = static_cast<char>(i % 251);
    }
    for (unsigned int chunk : {1u, 7u, 55u, 56u, 63u, 64u, 65u, 1024u}) {
      EXPECT_EQ(Digest(input, chunk), test._expected)
          << test._length << " chunk " << chunk;
    }
  }
}

}  // namespace
