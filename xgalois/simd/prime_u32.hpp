#ifndef XGALOIS_SIMD_PRIME_U32_HPP_
#define XGALOIS_SIMD_PRIME_U32_HPP_

#include <cstdint>

namespace xg {
namespace simd {

// Precomputed constants for the 32-bit prime-field kernels
// (GfPrimeU32*Array). Valid for odd primes 3 <= p < 2^31, which keeps every
// intermediate of the Shoup and Montgomery steps below inside 32/64 bits:
//   * Shoup:      r = a*w - floor(a*w'/2^32)*p  lies in [0, 2p) for ANY
//                 a < 2^32, and 2p <= 2^32.
//   * Montgomery: REDC(x) = (x + ((x mod 2^32) * p_neg_inv mod 2^32) * p) /
//   2^32
//                 lies in [0, 2p) for x < p * 2^32, and the sum fits 64 bits.
struct GfPrimeU32Params {
  uint32_t p;          // the prime
  uint32_t p_neg_inv;  // -p^{-1} mod 2^32 (Montgomery)
  uint32_t r2;         // 2^64 mod p (Montgomery: converts out of R^{-1} form)
  uint32_t one_shoup;  // floor(2^32 / p) (Shoup constant for w = 1)
};

constexpr bool GfPrimeU32Supported(uint64_t p) noexcept {
  return p >= 3 && p < (uint64_t{1} << 31) && (p & 1u) != 0;
}

// Requires GfPrimeU32Supported(p).
constexpr GfPrimeU32Params MakeGfPrimeU32Params(uint32_t p) noexcept {
  // Newton iteration for p^{-1} mod 2^32: p*p == 1 (mod 8) for odd p, and
  // each step doubles the number of correct low bits (3 -> 6 -> 12 -> 24 ->
  // 48).
  uint32_t inv = p;
  for (int i = 0; i < 4; ++i) {
    inv *= 2u - p * inv;
  }
  const uint64_t r = (uint64_t{1} << 32) % p;
  return GfPrimeU32Params{
      p,
      static_cast<uint32_t>(0u - inv),
      static_cast<uint32_t>((r * r) % p),
      static_cast<uint32_t>((uint64_t{1} << 32) / p),
  };
}

// Shoup constant floor(w * 2^32 / p) for a canonical multiplier w < p.
constexpr uint32_t GfPrimeU32Shoup(uint32_t w, uint32_t p) noexcept {
  return static_cast<uint32_t>((static_cast<uint64_t>(w) << 32) / p);
}

namespace detail {

constexpr uint32_t CondSubU32(uint32_t r, uint32_t p) noexcept {
  return r >= p ? r - p : r;
}

// a * w mod p for any a < 2^32 and canonical w (w_shoup = Shoup(w, p)).
constexpr uint32_t ShoupMulU32(uint32_t a, uint32_t w, uint32_t w_shoup,
                               uint32_t p) noexcept {
  const uint32_t q =
      static_cast<uint32_t>((static_cast<uint64_t>(a) * w_shoup) >> 32);
  return CondSubU32(a * w - q * p, p);
}

// x mod p for any x < 2^32.
constexpr uint32_t CanonicalU32(uint32_t x,
                                const GfPrimeU32Params& c) noexcept {
  return x < c.p ? x : ShoupMulU32(x, 1u, c.one_shoup, c.p);
}

// Montgomery reduction: x * 2^-32 mod p, result in [0, 2p). Requires
// x < p * 2^32.
constexpr uint32_t MontRedcU32(uint64_t x, const GfPrimeU32Params& c) noexcept {
  const uint32_t m = static_cast<uint32_t>(x) * c.p_neg_inv;
  return static_cast<uint32_t>((x + static_cast<uint64_t>(m) * c.p) >> 32);
}

// a * b mod p for any a < 2^32 and canonical b, via two Montgomery steps
// (the second multiplies by R^2 to cancel the R^{-1} of the first).
constexpr uint32_t MontMulU32(uint32_t a, uint32_t b,
                              const GfPrimeU32Params& c) noexcept {
  const uint32_t t = MontRedcU32(static_cast<uint64_t>(a) * b, c);
  return CondSubU32(MontRedcU32(static_cast<uint64_t>(t) * c.r2, c), c.p);
}

// Element-wise operations used by the scalar backend and by the SIMD tails.
// Inputs may be any uint32 value (they are reduced mod p first); outputs are
// canonical.
constexpr uint32_t PrimeU32Add(uint32_t a, uint32_t b,
                               const GfPrimeU32Params& c) noexcept {
  return CondSubU32(CanonicalU32(a, c) + CanonicalU32(b, c), c.p);
}

constexpr uint32_t PrimeU32Sub(uint32_t a, uint32_t b,
                               const GfPrimeU32Params& c) noexcept {
  const uint32_t x = CanonicalU32(a, c);
  const uint32_t y = CanonicalU32(b, c);
  return x >= y ? x - y : x + (c.p - y);
}

constexpr uint32_t PrimeU32Mul(uint32_t a, uint32_t b,
                               const GfPrimeU32Params& c) noexcept {
  return MontMulU32(a, CanonicalU32(b, c), c);
}

constexpr uint32_t PrimeU32Fma(uint32_t d, uint32_t a, uint32_t w,
                               uint32_t w_shoup,
                               const GfPrimeU32Params& c) noexcept {
  return CondSubU32(CanonicalU32(d, c) + ShoupMulU32(a, w, w_shoup, c.p), c.p);
}

}  // namespace detail
}  // namespace simd
}  // namespace xg

#endif  // XGALOIS_SIMD_PRIME_U32_HPP_
