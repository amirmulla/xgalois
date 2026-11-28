#ifndef XGALOIS_SIMD_LUT_TYPES_HPP_
#define XGALOIS_SIMD_LUT_TYPES_HPP_

#include <array>
#include <cstddef>
#include <cstdint>

namespace xg {
namespace simd {

// Split-nibble multiplication tables for a fixed multiplier c in a binary
// field GF(2^m) with m <= 16 and 16-bit storage.
//
// A 16-bit element v is split into four nibbles v = n0 | n1<<4 | n2<<8 | n3<<12
// and, by linearity, c*v = c*(n0) ^ c*(n1<<4) ^ c*(n2<<8) ^ c*(n3<<12). Each
// partial product is a 16-bit value, stored as two byte tables so that the
// lookups map onto 16-entry byte shuffles (PSHUFB / TBL):
//   luts[k][i]     = low  byte of c * (i << 4k),   k = 0..3
//   luts[4 + k][i] = high byte of c * (i << 4k),   k = 0..3
// Entry 0 of every table must be 0 (c * 0 = 0); the SIMD kernels rely on it.
using Gf216NibbleLuts = std::array<std::array<uint8_t, 16>, 8>;

// Scalar evaluation of c * v from the split tables; shared by all backends
// for tails.
constexpr uint16_t Gf216LutLookup(uint16_t v,
                                  const Gf216NibbleLuts& luts) noexcept {
  uint16_t r = 0;
  for (std::size_t k = 0; k < 4; ++k) {
    const std::size_t nib = (v >> (4 * k)) & 0x0Fu;
    r = static_cast<uint16_t>(r ^ luts[k][nib] ^ (luts[4 + k][nib] << 8));
  }
  return r;
}

}  // namespace simd
}  // namespace xg

#endif  // XGALOIS_SIMD_LUT_TYPES_HPP_
