# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added
- `test/coding/coding_framework_test.cpp`: direct unit tests for the public
  coding-theory extension points (`Encoder`, `Decoder`, `DecodingResult`,
  `AbstractCode`, `AbstractLinearCode`, `GeneratorMatrixEncoder`,
  `GRSEncoder`/`GRSSystematicEncoder`, PGZ `GRSDecoder`, `CyclicEncoder`,
  Meggitt `CyclicSyndromeDecoder`) and the `GaloisFieldBase` default bulk
  kernels, including an end-to-end user-defined "plugin" code.
- CI: ThreadSanitizer job (sanitizers now run as a parallel ASan/UBSan/TSan
  matrix), a `gcovr` line-coverage job (step summary + HTML/Cobertura
  artifact), and a tag-triggered release workflow that checks version
  consistency, verifies `FetchContent` against the pushed tag, and publishes a
  GitHub Release with a source tarball and checksum.
- Project governance: `CHANGELOG.md`, `CONTRIBUTING.md`, `SECURITY.md`, and
  GitHub issue / pull-request templates.

### Fixed
- `MODULE.bazel` declared `version = "0.1.0"`; aligned with the 1.0.0 release.

### Performance
- Binary-extension fields (`GF2X`, `GF2XLOG`) now route their bulk
  operations through the runtime-dispatched `xg::simd` kernels, so default
  builds (no `-m` flags) get vector code:
  - `ScalarMulArray` / `FmaArray` for `uint8_t` storage (any `m <= 8`, any
    reduction polynomial) use split-nibble table shuffles on AVX2 and NEON,
    and the GFNI affine instruction for `m == 8` on AVX-512 GFNI hosts.
    This replaces the compile-time `__SSSE3__` path.
  - `AddArray` / `SubArray` and `FmaArray` with multiplier 1 XOR raw bytes
    with SIMD for every storage width.
  - `MulArray` uses `GF2P8MULB` for the AES field (`0x11B`) on AVX-512 GFNI
    hosts.
  - Zech-log fields (`GF2XZECH`) are unchanged.
- New kernels `xg::simd::Gf28LutMulArray` / `Gf28LutFmaArray` (scalar, AVX2,
  NEON) take caller-built nibble tables.
- 16-bit storage (`GF2X<uint16_t>`, `GF2XLOG<uint16_t>`, any `m <= 16`):
  `ScalarMulArray` / `FmaArray` use new GF(2^16) split-nibble kernels
  `xg::simd::Gf216LutMulArray` / `Gf216LutFmaArray` (AVX2 / NEON byte
  shuffles over 8 byte tables). This is about 7× faster at 4K–64K
  elements, and `GF2XLOG` now takes the same path for n ≥ 128.
- Nibble tables are now built from the products `c·x^j` by shift and XOR,
  instead of 30 (8-bit) or 60 (16-bit) full multiplications. This makes
  short rows much cheaper; for example, GF(2^8) `Linalg_GF256_Dot/128` is
  about 9× faster than with SIMD kernels alone.
- Prime fields with 32-bit storage (`GFP<uint32_t>`, `GFPLOG<uint32_t>`, odd
  p < 2^31): all five bulk operations use new vectorized kernels
  `xg::simd::GfPrimeU32{Add,Sub,Mul,ScalarMul,Fma}Array` (scalar, AVX2,
  NEON). They use Shoup multiplication for a fixed scalar and a double
  Montgomery step for `MulArray`. Inputs may still be non-canonical. On AVX2,
  Add/Sub/ScalarMul/Fma are about 4–6× faster and `MulArray` about 2× faster
  (dense polynomial multiply about 2×, division about 3.6×);
  `GFPLOG` bulk multiplies now skip the log/antilog gathers (about 3–5×).
  p = 2, p ≥ 2^31 and other storage widths keep the scalar Barrett code.

## [1.0.0] - 2026-11-22

### Added
- `nanobind` Python package (`xgalois`) with zero-copy NumPy interop for
  `GFPrime`, `GF2X`, `GRSCode`, `TamoBargLRC`, `InterleavedRS`,
  `GabidulinBinaryCode`, group orders, negacyclic multiplication and CRT.
- SageMath interop helpers (`xgalois.sage_interop`) and a Python oracle driver.
- Dockerized SageMath 10.5 CI job running golden-freshness checks and the live
  differential oracle (250 trials per PR, 2500 nightly).

### Fixed
- Oracle: use `enc.message_space()` for the SageMath 10.5 GRS
  `EvaluationPolynomial` encoder.
- CI: run the `sagemath/sagemath:10.5` container as root; ensure `cmake`/`g++`.

## [0.5.0] - 2026-11-22

### Added
- Elliptic curves (Weierstrass, binary, Montgomery, Edwards), Weil and Tate
  pairings, elliptic Riemann–Roch matrices.
- `MatrixGroup` (GL_n / SL_n), PID Hermite/Smith normal forms, Frobenius normal
  form, Block Wiedemann / Block Lanczos, M4RI and Strassen matrix
  multiplication.
- AVX2 / AVX-512 GFNI / VPCLMULQDQ and ARM64 NEON / PMULL kernels.
- Convolutional (Viterbi/BCJR) and 3GPP LTE Turbo codes; Product (incl.
  Chase–Pyndiah TPC) and Concatenated (Forney GMD) codes; code modifiers and
  BigInt MacWilliams identity; Hermitian AG codes; LT and RaptorQ fountain codes.

### Fixed
- CI: cap CMake parallel jobs to 2 to avoid OOM on GitHub runners.

## [0.4.0] - 2026-11-22

### Added
- Tamo–Barg LRC (single-set, (r, δ), multi-set availability).
- Interleaved Reed–Solomon (SSB, Kötter–Nielsen, BKY Hankel) and Power Decoding.
- Advanced channels (burst, fading, asymmetric, IDS) and deterministic parallel
  simulation.
- Gabidulin rank-metric and Kötter–Kschischang subspace codes.
- Live SageMath NDJSON oracle CLI; LRC/IRS golden promotion.

## [0.3.0] - 2026-11-22

### Added
- `BigInt` / `BigUInt`, C++20 algebraic concepts, Smith normal form.
- SIMD runtime dispatch and `std::jthread` thread pool.
- Finite groups with Schreier–Sims BSGS; rings, ideals, skew polynomial rings.
- Field towers, optimal normal bases, dual bases, big-integer prime fields.
- Shoup NTT, CRT-NTT, Bluestein DFT, additive FFT, Half-GCD, subproduct tree,
  sparse polynomials; Tier-1 SageMath golden-vector tests.

## [0.2.0] - 2026-11-21

### Changed
- Complete refactor to strict Google-style C++20 with pure Bzlmod and CMake
  (`find_package(xgalois)`) builds.
- Unified `GaloisFieldElement`, `GFArray`, Barrett / PCLMULQDQ fields, full
  GF(p^m), contiguous `PolynomialDense`, Rabin / Cantor–Zassenhaus.

### Added
- GF(2^128), LDPC, Polar / CA-SCL, Guruswami–Sudan list decoding.
- Cyclic, BCH, linear (Hamming, Golay, Reed–Muller) codes; GRS with
  Berlekamp–Massey / Sugiyama / erasures.
- Property, oracle, ODR, database-integrity and fuzz smoke test suites.

### Fixed
- LDPC: unspecified `std::move` argument-evaluation order under Clang.

[Unreleased]: https://github.com/amirmulla/xgalois/compare/v1.0.0...HEAD
[1.0.0]: https://github.com/amirmulla/xgalois/releases/tag/v1.0.0
[0.5.0]: https://github.com/amirmulla/xgalois/commit/5a417de
[0.4.0]: https://github.com/amirmulla/xgalois/commit/3c35b6f
[0.3.0]: https://github.com/amirmulla/xgalois/commit/81d72aa
[0.2.0]: https://github.com/amirmulla/xgalois/commit/23d85f0
