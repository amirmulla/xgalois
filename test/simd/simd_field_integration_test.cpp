// Verifies that the binary- and prime-field bulk operations (AddArray,
// SubArray, MulArray, ScalarMulArray, FmaArray), which are routed through the
// runtime-dispatched xg::simd kernels, agree element-wise with a scalar
// reference on every ISA level the host can execute.

#include <gtest/gtest.h>

#include <cstddef>
#include <cstdint>
#include <memory>
#include <random>
#include <span>
#include <string>
#include <vector>

#include "xgalois/field/gf_base.hpp"
#include "xgalois/field/gf_binary.hpp"
#include "xgalois/field/gf_prime.hpp"
#include "xgalois/simd/dispatch.hpp"

namespace {

using xg::GaloisFieldBase;
using xg::GF2X;
using xg::GF2XLOG;
using xg::GF2XZECH;
using xg::GFP;
using xg::GFPLOG;
using xg::simd::DetectIsaLevel;
using xg::simd::IsaLevel;
using xg::simd::IsaLevelName;
using xg::simd::ScopedIsaOverride;

constexpr std::size_t kSizes[] = {0, 1, 15, 16, 17, 31, 32, 33, 64, 100, 257};

constexpr char kAesPoly[] = "x^8 + x^4 + x^3 + x + 1";

// All ISA levels that are safe to execute on the current CPU.
std::vector<IsaLevel> SupportedIsaLevels() {
  std::vector<IsaLevel> levels = {IsaLevel::kScalar};
  switch (DetectIsaLevel()) {
    case IsaLevel::kAvx512Gfni:
      levels.push_back(IsaLevel::kAvx2);
      levels.push_back(IsaLevel::kAvx512Gfni);
      break;
    case IsaLevel::kAvx2:
      levels.push_back(IsaLevel::kAvx2);
      break;
    case IsaLevel::kNeonPmull:
      levels.push_back(IsaLevel::kNeon);
      levels.push_back(IsaLevel::kNeonPmull);
      break;
    case IsaLevel::kNeon:
      levels.push_back(IsaLevel::kNeon);
      break;
    case IsaLevel::kSse42Pclmul:
      levels.push_back(IsaLevel::kSse42Pclmul);
      break;
    case IsaLevel::kScalar:
      break;
  }
  return levels;
}

template <typename T>
std::vector<T> RandomElements(std::size_t n, uint64_t order,
                              std::mt19937_64& rng) {
  std::vector<T> v(n);
  for (auto& x : v) {
    x = static_cast<T>(order == 0 ? rng() : rng() % order);
  }
  return v;
}

// Checks every bulk operation of `field` against the element-wise reference.
// When `all_scalars` is set, ScalarMulArray / FmaArray are exercised for every
// field element as the multiplier; otherwise for a random sample plus 0 and 1.
template <typename T>
void CheckBulkOps(const GaloisFieldBase<T>& field, const std::string& label,
                  bool all_scalars) {
  std::mt19937_64 rng(0xC0FFEEu);
  const uint64_t order = field.Order();

  std::vector<T> scalars;
  if (all_scalars) {
    for (uint64_t s = 0; s < order; ++s) {
      scalars.push_back(static_cast<T>(s));
    }
  } else {
    scalars = {T{0}, T{1}};
    for (int i = 0; i < 16; ++i) {
      scalars.push_back(RandomElements<T>(1, order, rng)[0]);
    }
  }

  for (const IsaLevel level : SupportedIsaLevels()) {
    ScopedIsaOverride guard(level);
    SCOPED_TRACE(label + " @ " + std::string(IsaLevelName(level)));

    for (const std::size_t n : kSizes) {
      SCOPED_TRACE("n=" + std::to_string(n));
      const std::vector<T> a = RandomElements<T>(n, order, rng);
      const std::vector<T> b = RandomElements<T>(n, order, rng);
      const std::vector<T> acc0 = RandomElements<T>(n, order, rng);

      std::vector<T> add_ref(n);
      std::vector<T> mul_ref(n);
      for (std::size_t i = 0; i < n; ++i) {
        add_ref[i] = field.Add(a[i], b[i]);
        mul_ref[i] = field.Mul(a[i], b[i]);
      }

      std::vector<T> out(n);
      field.AddArray(out, a, b);
      EXPECT_EQ(out, add_ref) << "AddArray";
      field.SubArray(out, a, b);
      EXPECT_EQ(out, add_ref) << "SubArray";
      field.MulArray(out, a, b);
      EXPECT_EQ(out, mul_ref) << "MulArray";

      // In-place: dst aliases the first operand.
      std::vector<T> inplace = a;
      field.AddArray(inplace, inplace, b);
      EXPECT_EQ(inplace, add_ref) << "AddArray in-place";
      inplace = a;
      field.MulArray(inplace, inplace, b);
      EXPECT_EQ(inplace, mul_ref) << "MulArray in-place";

      for (const T s : scalars) {
        std::vector<T> smul_ref(n);
        std::vector<T> fma_ref = acc0;
        for (std::size_t i = 0; i < n; ++i) {
          smul_ref[i] = field.Mul(a[i], s);
          fma_ref[i] = field.Add(fma_ref[i], smul_ref[i]);
        }

        field.ScalarMulArray(out, a, s);
        ASSERT_EQ(out, smul_ref) << "ScalarMulArray s=" << +s;

        inplace = a;
        field.ScalarMulArray(inplace, inplace, s);
        ASSERT_EQ(inplace, smul_ref) << "ScalarMulArray in-place s=" << +s;

        std::vector<T> acc = acc0;
        field.FmaArray(acc, a, s);
        ASSERT_EQ(acc, fma_ref) << "FmaArray s=" << +s;
      }
    }
  }
}

TEST(SimdFieldIntegrationTest, GF2XUint8AllDegrees) {
  for (uint8_t m = 1; m <= 8; ++m) {
    GF2X<uint8_t> field(m);
    CheckBulkOps<uint8_t>(field, "GF2X<u8> m=" + std::to_string(m), true);
  }
}

TEST(SimdFieldIntegrationTest, GF2XLogUint8AllDegrees) {
  for (uint8_t m = 2; m <= 8; ++m) {
    GF2XLOG<uint8_t> field(m);
    CheckBulkOps<uint8_t>(field, "GF2XLOG<u8> m=" + std::to_string(m), true);
  }
}

TEST(SimdFieldIntegrationTest, AesPolynomialField) {
  // GF(2^8) with the AES polynomial enables the GF2P8MULB MulArray path on
  // AVX-512 GFNI hosts.
  GF2X<uint8_t> plain(8, "int", kAesPoly);
  ASSERT_EQ(plain.Modulus(), 0x11Bu);
  CheckBulkOps<uint8_t>(plain, "GF2X<u8> AES", true);

  GF2XLOG<uint8_t> log(8, "int", kAesPoly);
  CheckBulkOps<uint8_t>(log, "GF2XLOG<u8> AES", true);
}

TEST(SimdFieldIntegrationTest, NonDefaultDegree8Polynomial) {
  // x^8 + x^4 + x^3 + x^2 + 1 (0x11D), the Reed-Solomon / RAID-6 polynomial.
  GF2X<uint8_t> field(8, "int", "x^8 + x^4 + x^3 + x^2 + 1");
  ASSERT_EQ(field.Modulus(), 0x11Du);
  CheckBulkOps<uint8_t>(field, "GF2X<u8> 0x11D", true);
}

TEST(SimdFieldIntegrationTest, WiderStorageTypes) {
  // AddArray / FmaArray(scalar == 1) XOR raw bytes for every storage width.
  GF2X<uint8_t> narrow(4);
  CheckBulkOps<uint8_t>(narrow, "GF2X<u8> m=4", true);

  GF2X<uint16_t> f16(16);
  CheckBulkOps<uint16_t>(f16, "GF2X<u16> m=16", false);

  GF2X<uint16_t> f12(12);
  CheckBulkOps<uint16_t>(f12, "GF2X<u16> m=12", false);

  GF2X<uint32_t> f32(20);
  CheckBulkOps<uint32_t>(f32, "GF2X<u32> m=20", false);

  GF2X<uint64_t> f64(64);
  CheckBulkOps<uint64_t>(f64, "GF2X<u64> m=64", false);
}

TEST(SimdFieldIntegrationTest, Uint16StorageSplitTables) {
  // 16-bit storage takes the GF(2^16) split-nibble kernels for n >= 64 (the
  // kSizes list straddles that threshold), including degrees m <= 8 and
  // log-table fields, which defer to the base class there.
  for (uint8_t m : {2, 8, 9, 13, 16}) {
    GF2X<uint16_t> plain(m);
    CheckBulkOps<uint16_t>(plain, "GF2X<u16> m=" + std::to_string(m),
                           /*all_scalars=*/m <= 9);
    GF2XLOG<uint16_t> log(m);
    CheckBulkOps<uint16_t>(log, "GF2XLOG<u16> m=" + std::to_string(m),
                           /*all_scalars=*/m <= 9);
  }
  GF2X<uint16_t> custom(16, "int", "x^16 + x^12 + x^3 + x + 1");
  CheckBulkOps<uint16_t>(custom, "GF2X<u16> 0x1100B", false);
}

TEST(SimdFieldIntegrationTest, ZechLogFieldUnaffected) {
  // Zech-log fields store elements as logarithms, so addition is not a XOR;
  // they must keep their own bulk implementations.
  GF2XZECH<uint8_t> field(8);
  CheckBulkOps<uint8_t>(field, "GF2XZECH<u8> m=8", true);
}

// Prime fields: bulk ops accept non-canonical inputs (any storage value) and
// return canonical results. Checks against an exact 128-bit reference and,
// for canonical inputs, against the element-wise field operations.
template <typename T>
void CheckPrimeBulkOps(const GaloisFieldBase<T>& field,
                       const std::string& label) {
  __extension__ using U128 = unsigned __int128;
  const uint64_t p = field.Characteristic();
  std::mt19937_64 rng(0xBADC0DEu ^ p);
  const auto gen = [&]() -> T {
    const uint64_t r = rng();
    switch (r % 8) {
      case 0:
        return static_cast<T>(r >> 7);  // arbitrary storage value
      case 1:
        return static_cast<T>(~T{0});
      default:
        return static_cast<T>((r >> 7) % p);
    }
  };
  const auto canon = [&](T x) { return static_cast<uint64_t>(x) % p; };
  const auto mulmod = [&](uint64_t x, uint64_t y) {
    return static_cast<T>(static_cast<U128>(x) * y % p);
  };
  const auto addmod = [&](uint64_t x, uint64_t y) {
    return static_cast<T>((static_cast<U128>(x) + y) % p);
  };

  for (const IsaLevel level : SupportedIsaLevels()) {
    ScopedIsaOverride guard(level);
    SCOPED_TRACE(label + " @ " + std::string(IsaLevelName(level)));

    for (const std::size_t n : kSizes) {
      SCOPED_TRACE("n=" + std::to_string(n));
      std::vector<T> a(n), b(n), acc0(n);
      for (std::size_t i = 0; i < n; ++i) {
        a[i] = gen();
        b[i] = gen();
        acc0[i] = gen();
      }
      std::vector<T> add_ref(n), sub_ref(n), mul_ref(n);
      for (std::size_t i = 0; i < n; ++i) {
        add_ref[i] = addmod(canon(a[i]), canon(b[i]));
        sub_ref[i] = addmod(canon(a[i]), p - canon(b[i]));
        mul_ref[i] = mulmod(canon(a[i]), canon(b[i]));
        if (canon(a[i]) == a[i] && canon(b[i]) == b[i]) {
          ASSERT_EQ(field.Add(a[i], b[i]), add_ref[i]);
          ASSERT_EQ(field.Sub(a[i], b[i]), sub_ref[i]);
          ASSERT_EQ(field.Mul(a[i], b[i]), mul_ref[i]);
        }
      }

      std::vector<T> out(n);
      field.AddArray(out, a, b);
      EXPECT_EQ(out, add_ref) << "AddArray";
      field.SubArray(out, a, b);
      EXPECT_EQ(out, sub_ref) << "SubArray";
      field.MulArray(out, a, b);
      EXPECT_EQ(out, mul_ref) << "MulArray";

      std::vector<T> inplace = a;
      field.SubArray(inplace, inplace, b);
      EXPECT_EQ(inplace, sub_ref) << "SubArray in-place";
      inplace = a;
      field.MulArray(inplace, inplace, b);
      EXPECT_EQ(inplace, mul_ref) << "MulArray in-place";

      // Scalars: 0, 1, p - 1, a non-canonical one, and random ones.
      std::vector<T> scalars = {T{0}, T{1}, static_cast<T>(p - 1),
                                static_cast<T>(~T{0})};
      for (int i = 0; i < 4; ++i) {
        scalars.push_back(static_cast<T>(rng() % p));
      }
      for (const T s : scalars) {
        std::vector<T> smul_ref(n), fma_ref(n);
        for (std::size_t i = 0; i < n; ++i) {
          smul_ref[i] = mulmod(canon(a[i]), canon(s));
          fma_ref[i] = addmod(canon(acc0[i]), smul_ref[i]);
        }
        field.ScalarMulArray(out, a, s);
        ASSERT_EQ(out, smul_ref) << "ScalarMulArray s=" << +s;
        std::vector<T> acc = acc0;
        field.FmaArray(acc, a, s);
        ASSERT_EQ(acc, fma_ref) << "FmaArray s=" << +s;
      }
    }
  }
}

TEST(SimdFieldIntegrationTest, PrimeFieldUint32Kernels) {
  // Odd primes < 2^31 with 32-bit storage take the Shoup/Montgomery kernels.
  for (uint32_t p :
       {3u, 5u, 251u, 65521u, 998244353u, 2013265921u, 2147483647u}) {
    GFP<uint32_t> field(p);
    CheckPrimeBulkOps<uint32_t>(field, "GFP<u32> p=" + std::to_string(p));
  }
  GFPLOG<uint32_t> log(65521u);
  CheckPrimeBulkOps<uint32_t>(log, "GFPLOG<u32> p=65521");
}

TEST(SimdFieldIntegrationTest, PrimeFieldScalarFallbacks) {
  // p = 2, p >= 2^31 and non-32-bit storage keep the scalar Barrett code.
  GFP<uint32_t> two(2u);
  CheckPrimeBulkOps<uint32_t>(two, "GFP<u32> p=2");
  GFP<uint32_t> big(4294967291u);
  CheckPrimeBulkOps<uint32_t>(big, "GFP<u32> p=2^32-5");
  GFP<uint16_t> f16(65521u);
  CheckPrimeBulkOps<uint16_t>(f16, "GFP<u16> p=65521");
  GFP<uint64_t> f64(2305843009213693951ULL);
  CheckPrimeBulkOps<uint64_t>(f64, "GFP<u64> p=2^61-1");
}

}  // namespace
