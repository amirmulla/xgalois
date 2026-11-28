// Direct unit tests for the public coding-theory extension points:
//   - xgalois/field/gf_base.hpp                     (GaloisFieldBase defaults)
//   - xgalois/coding/decoding_result.hpp            (DecodingResult)
//   - xgalois/coding/encoder/encoder.hpp            (Encoder interface)
//   - xgalois/coding/decoder/decoder.hpp            (Decoder interface)
//   - xgalois/coding/abstract_code.hpp              (registry / metrics)
//   - xgalois/coding/abstract_linear_code.hpp       (linear-code helpers)
//   - xgalois/coding/encoder/generator_matrix_encoder.hpp
//   - xgalois/coding/encoder/grs_encoder.hpp
//   - xgalois/coding/encoder/cyclic_encoder.hpp
//   - xgalois/coding/decoder/grs_decoder.hpp        (PGZ)
//   - xgalois/coding/decoder/cyclic_syndrome_decoder.hpp (Meggitt)
//
// Each header above is included explicitly so that the public extension points
// are exercised directly rather than only through transitive includes.

#include <gtest/gtest.h>

#include <cstddef>
#include <cstdint>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "xgalois/coding/abstract_code.hpp"
#include "xgalois/coding/abstract_linear_code.hpp"
#include "xgalois/coding/coding.hpp"
#include "xgalois/coding/cyclic_code.hpp"
#include "xgalois/coding/decoder/cyclic_syndrome_decoder.hpp"
#include "xgalois/coding/decoder/decoder.hpp"
#include "xgalois/coding/decoder/grs_decoder.hpp"
#include "xgalois/coding/decoding_result.hpp"
#include "xgalois/coding/encoder/cyclic_encoder.hpp"
#include "xgalois/coding/encoder/encoder.hpp"
#include "xgalois/coding/encoder/generator_matrix_encoder.hpp"
#include "xgalois/coding/encoder/grs_encoder.hpp"
#include "xgalois/coding/grs.hpp"
#include "xgalois/field/gf_base.hpp"
#include "xgalois/field/gf_binary.hpp"
#include "xgalois/field/gf_prime.hpp"
#include "xgalois/linalg/linalg.hpp"
#include "xgalois/poly/poly_dense.hpp"

namespace {

using namespace xg;
using namespace xg::coding;

using GF2 = GaloisFieldBinary;
using GF7 = GaloisFieldPrime<uint8_t>;
using GF17 = GaloisFieldPrime<uint16_t>;

template <typename Field>
GFArray<Field> MakeVec(const std::shared_ptr<Field> &field,
                       const std::vector<uint64_t> &vals) {
  using Storage = typename Field::element_type;
  using RawArray = typename GFArray<Field>::raw_array_type;
  using ShapeType = typename GFArray<Field>::shape_type;
  RawArray raw = RawArray::from_shape(ShapeType{vals.size()});
  for (std::size_t i = 0; i < vals.size(); ++i) {
    raw(i) = field->SetElementValue(static_cast<Storage>(vals[i]));
  }
  return GFArray<Field>::FromRaw(field, std::move(raw));
}

template <typename Field>
GFMatrix<Field> MakeMat(const std::shared_ptr<Field> &field, std::size_t rows,
                        std::size_t cols, const std::vector<uint64_t> &vals) {
  using Storage = typename Field::element_type;
  using RawArray = typename GFArray<Field>::raw_array_type;
  using ShapeType = typename GFArray<Field>::shape_type;
  RawArray raw = RawArray::from_shape(ShapeType{rows, cols});
  for (std::size_t i = 0; i < rows; ++i) {
    for (std::size_t j = 0; j < cols; ++j) {
      raw(i, j) =
          field->SetElementValue(static_cast<Storage>(vals[i * cols + j]));
    }
  }
  return GFMatrix<Field>::FromRaw(field, std::move(raw));
}

template <typename Field>
PolynomialDense<Field> MakePoly(const std::shared_ptr<Field> &field,
                                const std::vector<uint64_t> &coeffs) {
  using Storage = typename Field::element_type;
  std::vector<Storage> raw;
  raw.reserve(coeffs.size());
  for (auto c : coeffs) {
    raw.push_back(field->SetElementValue(static_cast<Storage>(c)));
  }
  return PolynomialDense<Field>::FromRaw(std::move(raw), field);
}

// Adds a non-zero error `delta` at each position in `positions` (in place).
template <typename Field>
void InjectErrors(const std::shared_ptr<Field> &field, GFArray<Field> &word,
                  const std::vector<std::size_t> &positions, uint64_t delta) {
  using Storage = typename Field::element_type;
  auto span = word.RawSpan();
  const Storage e = field->SetElementValue(static_cast<Storage>(delta));
  for (auto p : positions) {
    span[p] = field->Add(span[p], e);
  }
}

// ---------------------------------------------------------------------------
// A user-defined code that plugs into the AbstractLinearCode framework.
//
// The [3, 1] repetition code over any field, with a hand-written majority
// decoder and a hand-written "Identity" encoder. This is exactly what a
// downstream user would write to extend xgalois with a new code family.
// ---------------------------------------------------------------------------

template <typename Field>
class RepetitionCode;

template <typename Field>
class RepetitionEncoder : public Encoder<Field> {
 public:
  using Base = Encoder<Field>;
  using typename Base::codeword_type;
  using typename Base::message_type;

  explicit RepetitionEncoder(const AbstractCode<Field> &code) : Base(code) {}

  codeword_type Encode(const message_type &message) const override {
    if (message.Size() != 1) {
      throw std::invalid_argument("RepetitionEncoder: message size must be 1");
    }
    auto field = this->code_->Field();
    auto out = codeword_type::Zeros(field, {this->code_->Length()});
    auto span = out.RawSpan();
    for (auto &v : span) {
      v = message.RawSpan()[0];
    }
    return out;
  }

  message_type Unencode(const codeword_type &codeword) const override {
    auto field = this->code_->Field();
    auto out = message_type::Zeros(field, {1});
    out.RawSpan()[0] = codeword.RawSpan()[0];
    return out;
  }

  std::string Name() const override { return "Repetition"; }
};

template <typename Field>
class MajorityDecoder : public Decoder<Field> {
 public:
  using Base = Decoder<Field>;
  using typename Base::codeword_type;
  using typename Base::result_type;

  explicit MajorityDecoder(const AbstractCode<Field> &code) : Base(code) {}

  result_type DecodeWithResult(
      const codeword_type &received_word) const override {
    const auto span = received_word.RawSpan();
    const std::size_t n = span.size();
    for (std::size_t i = 0; i < n; ++i) {
      std::size_t votes = 0;
      for (std::size_t j = 0; j < n; ++j) {
        if (span[j] == span[i]) {
          ++votes;
        }
      }
      if (2 * votes > n) {
        auto field = this->code_->Field();
        auto cw = codeword_type::Zeros(field, {n});
        for (auto &v : cw.RawSpan()) {
          v = span[i];
        }
        return result_type::SuccessCodewordOnly(std::move(cw), n - votes);
      }
    }
    return result_type::Failure("no majority symbol");
  }

  std::string Name() const override { return "Majority"; }
  std::size_t DecodingRadius() const override {
    return (this->code_->Length() - 1) / 2;
  }
};

template <typename Field>
class RepetitionCode : public AbstractLinearCode<Field> {
 public:
  using Base = AbstractLinearCode<Field>;
  using typename Base::matrix_type;

  RepetitionCode(std::shared_ptr<Field> field, std::size_t n,
                 Metric metric = Metric::HAMMING)
      : Base(field, n, 1, metric, "Repetition", "Majority") {
    std::vector<uint64_t> ones(n, 1);
    generator_ = MakeMat(field, 1, n, ones);
    parity_check_ = Base::ComputeParityCheckFromGenerator(generator_);
    this->RegisterEncoder("Repetition", [](const AbstractCode<Field> &c) {
      return std::make_shared<RepetitionEncoder<Field>>(c);
    });
    this->RegisterEncoder("GeneratorMatrix", [](const AbstractCode<Field> &c) {
      return std::make_shared<GeneratorMatrixEncoder<Field>>(
          static_cast<const AbstractLinearCode<Field> &>(c));
    });
    this->RegisterDecoder("Majority", [](const AbstractCode<Field> &c) {
      return std::make_shared<MajorityDecoder<Field>>(c);
    });
  }

  const matrix_type &GeneratorMatrix() const override { return generator_; }
  const matrix_type &ParityCheckMatrix() const override {
    return parity_check_;
  }

 private:
  matrix_type generator_;
  matrix_type parity_check_;
};

// ===========================================================================
// DecodingResult
// ===========================================================================

TEST(DecodingResultTest, FactoriesPopulateFieldsAndBoolConversion) {
  auto gf7 = std::make_shared<GF7>(7);
  auto cw = MakeVec(gf7, {1, 2, 3});
  auto msg = MakeVec(gf7, {4});

  auto ok = DecodingResult<GF7>::Success(cw, msg, 2, 1);
  EXPECT_TRUE(ok.Ok());
  EXPECT_TRUE(static_cast<bool>(ok));
  EXPECT_EQ(ok.codeword, cw);
  EXPECT_EQ(ok.message, msg);
  EXPECT_EQ(ok.num_errors, 2u);
  EXPECT_EQ(ok.num_erasures, 1u);
  EXPECT_TRUE(ok.error_message.empty());

  auto cw_only = DecodingResult<GF7>::SuccessCodewordOnly(cw, 3);
  EXPECT_TRUE(cw_only.Ok());
  EXPECT_EQ(cw_only.codeword, cw);
  EXPECT_FALSE(cw_only.message.HasField() && !cw_only.message.Empty());
  EXPECT_EQ(cw_only.num_errors, 3u);
  EXPECT_EQ(cw_only.num_erasures, 0u);

  auto fail = DecodingResult<GF7>::Failure("too many errors");
  EXPECT_FALSE(fail.Ok());
  EXPECT_FALSE(static_cast<bool>(fail));
  EXPECT_EQ(fail.error_message, "too many errors");

  // Default-constructed result is a failure.
  DecodingResult<GF7> def;
  EXPECT_FALSE(def.Ok());
}

// ===========================================================================
// GaloisFieldBase default (non-overridden) virtual implementations
// ===========================================================================

TEST(GaloisFieldBaseTest, PolymorphicAccessAndDefaultBulkKernels) {
  auto gf7 = std::make_shared<GF7>(7);
  const GaloisFieldBase<uint8_t> &base = *gf7;

  EXPECT_EQ(base.Characteristic(), 7u);
  EXPECT_EQ(base.Order(), 7u);
  EXPECT_EQ(base.Degree(), 1u);

  // Exhaustive field axioms via the abstract interface.
  for (uint8_t a = 0; a < 7; ++a) {
    EXPECT_EQ(base.Add(a, base.Neg(a)), base.AdditiveIdentity());
    EXPECT_EQ(base.Sub(base.Add(a, 3), 3), a);
    if (a != 0) {
      EXPECT_TRUE(base.IsOne(base.Mul(a, base.Inv(a))));
      EXPECT_EQ(base.Div(base.Mul(a, 5), 5), a);
      EXPECT_EQ(base.PowSigned(a, -1), base.Inv(a));
      // Fermat: a^(p-1) == 1, so MultiplicativeOrder divides 6.
      EXPECT_EQ(6u % base.MultiplicativeOrder(a), 0u);
    }
    // In a prime field, Frobenius is the identity and Tr/N are identity.
    EXPECT_EQ(base.Frobenius(a), a);
    EXPECT_EQ(base.Trace(a), a);
    EXPECT_EQ(base.Norm(a), a);
  }
  EXPECT_EQ(base.MultiplicativeOrder(base.MultiplicativeGenerator()), 6u);
  EXPECT_THROW(base.MultiplicativeOrder(0), std::domain_error);

  // Bulk span kernels (default or overridden) must match scalar ops.
  std::vector<uint8_t> a = {0, 1, 2, 3, 4, 5, 6};
  std::vector<uint8_t> b = {6, 5, 4, 3, 2, 1, 1};
  std::vector<uint8_t> dst(a.size());

  base.AddArray(dst, a, b);
  for (std::size_t i = 0; i < a.size(); ++i) {
    EXPECT_EQ(dst[i], base.Add(a[i], b[i]));
  }
  base.SubArray(dst, a, b);
  for (std::size_t i = 0; i < a.size(); ++i) {
    EXPECT_EQ(dst[i], base.Sub(a[i], b[i]));
  }
  base.MulArray(dst, a, b);
  for (std::size_t i = 0; i < a.size(); ++i) {
    EXPECT_EQ(dst[i], base.Mul(a[i], b[i]));
  }
  for (uint8_t s : {uint8_t{0}, uint8_t{1}, uint8_t{3}}) {
    base.ScalarMulArray(dst, a, s);
    for (std::size_t i = 0; i < a.size(); ++i) {
      EXPECT_EQ(dst[i], base.Mul(a[i], s));
    }
  }
  std::vector<uint8_t> acc = b;
  base.FmaArray(acc, a, 4);
  for (std::size_t i = 0; i < a.size(); ++i) {
    EXPECT_EQ(acc[i], base.Add(b[i], base.Mul(a[i], 4)));
  }

  uint8_t expected_dot = 0;
  for (std::size_t i = 0; i < a.size(); ++i) {
    expected_dot = base.Add(expected_dot, base.Mul(a[i], b[i]));
  }
  EXPECT_EQ(base.DotProduct(a, b), expected_dot);

  // Montgomery batch inversion.
  std::vector<uint8_t> nz = {1, 2, 3, 4, 5, 6};
  std::vector<uint8_t> inv(nz.size());
  base.BatchInv(inv, nz);
  for (std::size_t i = 0; i < nz.size(); ++i) {
    EXPECT_EQ(inv[i], base.Inv(nz[i]));
  }
  std::vector<uint8_t> with_zero = {1, 0, 3};
  std::vector<uint8_t> inv3(3);
  EXPECT_THROW(base.BatchInv(inv3, with_zero), std::domain_error);
  std::vector<uint8_t> wrong(2);
  EXPECT_THROW(base.BatchInv(wrong, nz), std::invalid_argument);
  std::vector<uint8_t> empty_dst, empty_src;
  EXPECT_NO_THROW(base.BatchInv(empty_dst, empty_src));
}

// ===========================================================================
// AbstractCode / AbstractLinearCode via a user-defined code
// ===========================================================================

TEST(AbstractCodeTest, UserDefinedCodePluginRegistry) {
  auto gf7 = std::make_shared<GF7>(7);
  RepetitionCode<GF7> code(gf7, 5);

  EXPECT_EQ(code.Length(), 5u);
  EXPECT_EQ(code.Dimension(), 1u);
  EXPECT_EQ(code.Redundancy(), 4u);
  EXPECT_DOUBLE_EQ(code.Rate(), 0.2);
  EXPECT_EQ(code.MinimumDistance(), 5u);  // exhaustive search
  EXPECT_DOUBLE_EQ(code.RelativeDistance(), 1.0);
  EXPECT_EQ(code.GetMetric(), Metric::HAMMING);
  EXPECT_EQ(code.DefaultEncoder(), "Repetition");
  EXPECT_EQ(code.DefaultDecoder(), "Majority");
  EXPECT_EQ(code.AvailableEncoders(),
            (std::vector<std::string>{"GeneratorMatrix", "Repetition"}));
  EXPECT_EQ(code.AvailableDecoders(), (std::vector<std::string>{"Majority"}));
  EXPECT_NE(code.ToString().find("[5, 1] linear code over GF(7)"),
            std::string::npos);

  // Parity-check matrix derived from G via nullspace: G * H^T == 0.
  const auto &H = code.ParityCheckMatrix();
  ASSERT_EQ(H.Shape(0), 4u);
  ASSERT_EQ(H.Shape(1), 5u);
  auto prod = linalg::Dot(code.GeneratorMatrix(), linalg::Transpose(H));
  for (auto v : prod.RawSpan()) {
    EXPECT_TRUE(gf7->IsZero(v));
  }

  // Encoders agree; Unencode inverts both.
  auto msg = MakeVec(gf7, {3});
  auto cw = code.Encode(msg);
  EXPECT_EQ(cw, MakeVec(gf7, {3, 3, 3, 3, 3}));
  EXPECT_EQ(code.Encode(msg, "GeneratorMatrix"), cw);
  EXPECT_EQ(code.Unencode(cw), msg);
  EXPECT_EQ(code.Unencode(cw, "GeneratorMatrix"), msg);
  EXPECT_TRUE(code.Contains(cw));
  EXPECT_TRUE(code.Syndrome(cw) == GFArray<GF7>::Zeros(gf7, {4}));

  // Encoder / Decoder ToString and Code() back-references.
  auto enc = code.GetEncoder();
  auto dec = code.GetDecoder();
  EXPECT_EQ(&enc->Code(), &code);
  EXPECT_EQ(&dec->Code(), &code);
  EXPECT_EQ(enc->ToString(), "Repetition encoder for " + code.ToString());
  EXPECT_EQ(dec->ToString(), "Majority decoder for " + code.ToString());
  EXPECT_EQ(dec->DecodingRadius(), 2u);

  // Instances are cached until re-registered.
  EXPECT_EQ(code.GetDecoder().get(), dec.get());
  code.RegisterDecoder("Majority", [](const AbstractCode<GF7> &c) {
    return std::make_shared<MajorityDecoder<GF7>>(c);
  });
  EXPECT_NE(code.GetDecoder().get(), dec.get());

  // Unknown names are rejected.
  EXPECT_THROW(code.GetEncoder("Nope"), std::invalid_argument);
  EXPECT_THROW(code.GetDecoder("Nope"), std::invalid_argument);
  EXPECT_THROW(code.SetDefaultEncoder("Nope"), std::invalid_argument);
  EXPECT_THROW(code.SetDefaultDecoder("Nope"), std::invalid_argument);
  code.SetDefaultEncoder("GeneratorMatrix");
  EXPECT_EQ(code.DefaultEncoder(), "GeneratorMatrix");
  EXPECT_EQ(code.Encode(msg), cw);
}

TEST(AbstractCodeTest, DecoderBaseClassDefaultBehaviour) {
  auto gf7 = std::make_shared<GF7>(7);
  RepetitionCode<GF7> code(gf7, 5);
  auto msg = MakeVec(gf7, {6});
  auto cw = code.Encode(msg);

  auto rx = cw;
  InjectErrors(gf7, rx, {1, 3}, 2);

  auto res = code.DecodeWithResult(rx);
  ASSERT_TRUE(res.Ok());
  EXPECT_EQ(res.codeword, cw);
  EXPECT_EQ(res.num_errors, 2u);

  // DecodeToCode / DecodeToMessage (falls back to code.Unencode since the
  // decoder only returns the codeword).
  EXPECT_EQ(code.DecodeToCode(rx), cw);
  EXPECT_EQ(code.DecodeToMessage(rx), msg);

  // Default Decoder::DecodeWithErasures: empty erasure set delegates to
  // DecodeWithResult, non-empty is reported as unsupported.
  auto no_erasures = code.DecodeWithErasures(rx, {});
  EXPECT_TRUE(no_erasures.Ok());
  auto with_erasures = code.DecodeWithErasures(rx, {0});
  EXPECT_FALSE(with_erasures.Ok());
  EXPECT_NE(with_erasures.error_message.find("does not support erasure"),
            std::string::npos);

  // Failures propagate as exceptions from the throwing convenience APIs.
  auto bad = MakeVec(gf7, {0, 1, 2, 3, 4});
  EXPECT_FALSE(code.DecodeWithResult(bad).Ok());
  EXPECT_THROW(code.DecodeToCode(bad), std::runtime_error);
  EXPECT_THROW(code.DecodeToMessage(bad), std::runtime_error);
}

TEST(AbstractCodeTest, CopyAndMoveDoNotShareCachedInstances) {
  auto gf7 = std::make_shared<GF7>(7);
  RepetitionCode<GF7> code(gf7, 3);
  auto dec = code.GetDecoder();
  ASSERT_EQ(&dec->Code(), &code);

  RepetitionCode<GF7> copy(code);
  auto copy_dec = copy.GetDecoder();
  EXPECT_EQ(&copy_dec->Code(), &copy);
  EXPECT_NE(copy_dec.get(), dec.get());

  RepetitionCode<GF7> moved(std::move(copy));
  EXPECT_EQ(&moved.GetDecoder()->Code(), &moved);
  EXPECT_EQ(&moved.GetEncoder()->Code(), &moved);

  RepetitionCode<GF7> assigned(gf7, 3);
  assigned = code;
  EXPECT_EQ(&assigned.GetDecoder()->Code(), &assigned);
}

TEST(AbstractCodeTest, WeightDistanceAndMetrics) {
  auto gf7 = std::make_shared<GF7>(7);
  RepetitionCode<GF7> ham(gf7, 4, Metric::HAMMING);
  RepetitionCode<GF7> lee(gf7, 4, Metric::LEE);

  auto w = MakeVec(gf7, {0, 1, 3, 6});
  EXPECT_EQ(ham.Weight(w), 3u);
  // Lee weight over Z_7: min(v, 7 - v) => 0 + 1 + 3 + 1.
  EXPECT_EQ(lee.Weight(w), 5u);

  auto u = MakeVec(gf7, {0, 1, 0, 0});
  EXPECT_EQ(ham.Distance(w, u), 2u);
  EXPECT_EQ(ham.Distance(w, w), 0u);

  auto short_word = MakeVec(gf7, {1, 2});
  EXPECT_THROW(ham.Weight(short_word), std::invalid_argument);
  EXPECT_THROW(ham.Distance(w, short_word), std::invalid_argument);
  EXPECT_FALSE(ham.Contains(short_word));

  auto other_field = std::make_shared<GF7>(7);
  auto foreign = MakeVec(other_field, {0, 1, 3, 6});
  EXPECT_THROW(ham.Weight(foreign), std::invalid_argument);
  EXPECT_FALSE(ham.Contains(foreign));
  EXPECT_THROW(ham.Syndrome(foreign), std::invalid_argument);
}

TEST(AbstractLinearCodeTest, EnumerationAndConstructionValidation) {
  auto gf2 = std::make_shared<GF2>();
  RepetitionCode<GF2> code(gf2, 3);

  auto words = code.GetCodewords();
  ASSERT_EQ(words.size(), 2u);
  EXPECT_EQ(words[0], MakeVec(gf2, {0, 0, 0}));
  EXPECT_EQ(words[1], MakeVec(gf2, {1, 1, 1}));
  EXPECT_THROW(code.GetCodewords(/*max_codewords=*/1), std::runtime_error);

  std::mt19937_64 rng(2026);
  for (int i = 0; i < 16; ++i) {
    EXPECT_TRUE(code.Contains(code.RandomCodeword(rng)));
  }
  // G = [1 1 1] has the 1x1 identity in its leading column.
  EXPECT_TRUE(code.IsSystematic());

  // Round-trip G -> H -> G spans the same code.
  auto G2 = AbstractLinearCode<GF2>::ComputeGeneratorFromParityCheck(
      code.ParityCheckMatrix());
  ASSERT_EQ(G2.Shape(0), 1u);
  EXPECT_EQ(G2, code.GeneratorMatrix());

  // Invalid parameters.
  EXPECT_THROW((RepetitionCode<GF2>(nullptr, 3)), std::invalid_argument);
  EXPECT_THROW((RepetitionCode<GF2>(gf2, 0)), std::exception);
}

// ===========================================================================
// GRS encoders + PGZ decoder
// ===========================================================================

TEST(GRSCodingFrameworkTest, EncodersAndPGZDecoderDirectConstruction) {
  auto gf17 = std::make_shared<GF17>(17);
  auto rs = CreateReedSolomonCode(gf17, 16, 10);  // d = 7, t = 3

  GRSEncoder<GF17> poly_enc(rs);
  GRSSystematicEncoder<GF17> sys_enc(rs);
  GeneratorMatrixEncoder<GF17> gen_enc(rs);
  EXPECT_EQ(poly_enc.Name(), "GRS");
  EXPECT_EQ(sys_enc.Name(), "GRSSystematic");
  EXPECT_EQ(gen_enc.Name(), "GeneratorMatrix");
  EXPECT_EQ(gen_enc.MessageLength(), 10u);

  std::mt19937_64 rng(7);
  auto msg = GFArray<GF17>::Random(gf17, {10}, rng);

  auto c_poly = poly_enc.Encode(msg);
  auto c_sys = sys_enc.Encode(msg);
  auto c_gen = gen_enc.Encode(msg);
  for (const auto *cw : {&c_poly, &c_sys, &c_gen}) {
    EXPECT_TRUE(rs.Contains(*cw));
  }
  EXPECT_EQ(poly_enc.Unencode(c_poly), msg);
  EXPECT_EQ(sys_enc.Unencode(c_sys), msg);
  EXPECT_EQ(gen_enc.Unencode(c_gen), msg);

  // Systematic encoder places the message verbatim in the information set.
  std::size_t matches = 0;
  for (std::size_t i = 0; i < 16; ++i) {
    for (std::size_t j = 0; j < 10; ++j) {
      if (c_sys.RawSpan()[i] == msg.RawSpan()[j]) {
        ++matches;
        break;
      }
    }
  }
  EXPECT_GE(matches, 10u);

  // Encoder input validation.
  EXPECT_THROW(poly_enc.Encode(GFArray<GF17>::Zeros(gf17, {9})),
               std::invalid_argument);
  auto foreign = std::make_shared<GF17>(17);
  EXPECT_THROW(poly_enc.Encode(GFArray<GF17>::Zeros(foreign, {10})),
               std::invalid_argument);

  // PGZ decoder corrects up to t = 3 errors, and errors+erasures 2e+f <= 6.
  GRSDecoder<GF17> pgz(rs);
  EXPECT_EQ(pgz.Name(), "PGZ");
  EXPECT_EQ(pgz.DecodingRadius(), 3u);
  EXPECT_EQ(pgz.MaxErrors(), 3u);

  for (std::size_t e = 0; e <= 3; ++e) {
    auto rx = c_poly;
    std::vector<std::size_t> pos;
    for (std::size_t i = 0; i < e; ++i) {
      pos.push_back(2 + 4 * i);
    }
    InjectErrors(gf17, rx, pos, 5);
    auto res = pgz.DecodeWithResult(rx);
    ASSERT_TRUE(res.Ok()) << "e=" << e << ": " << res.error_message;
    EXPECT_EQ(res.codeword, c_poly);
    EXPECT_EQ(res.num_errors, e);
    EXPECT_EQ(pgz.DecodeToMessage(rx), rs.Unencode(c_poly));
  }

  {
    auto rx = c_poly;
    InjectErrors(gf17, rx, {1, 8}, 3);    // 2 errors
    InjectErrors(gf17, rx, {12, 14}, 9);  // 2 erasures (garbled)
    auto res = pgz.DecodeWithErasures(rx, {12, 14});
    ASSERT_TRUE(res.Ok()) << res.error_message;
    EXPECT_EQ(res.codeword, c_poly);
    EXPECT_EQ(res.num_erasures, 2u);
  }

  // Encoders/decoders that require a GRS code reject other codes.
  auto gf7 = std::make_shared<GF7>(7);
  RepetitionCode<GF7> rep(gf7, 3);
  EXPECT_THROW(GRSEncoder<GF7>{rep}, std::invalid_argument);
  EXPECT_THROW(GRSSystematicEncoder<GF7>{rep}, std::invalid_argument);
  EXPECT_THROW(GRSDecoder<GF7>{rep}, std::invalid_argument);
}

// ===========================================================================
// Cyclic encoder + Meggitt syndrome decoder
// ===========================================================================

TEST(CyclicCodingFrameworkTest, EncoderAndMeggittDecoderDirectConstruction) {
  auto gf2 = std::make_shared<GF2>();
  auto g = MakePoly(gf2, {1, 1, 0, 1});  // 1 + x + x^3: cyclic Hamming(7, 4)
  CyclicCode<GF2> code(gf2, 7, g);

  CyclicEncoder<GF2> enc(code);
  CyclicEncoder<GF2> sys(code, /*systematic=*/true);
  CyclicEncoder<GF2> explicit_g(code, g, /*systematic=*/false);
  EXPECT_FALSE(enc.IsSystematic());
  EXPECT_TRUE(sys.IsSystematic());
  EXPECT_EQ(enc.MessageLength(), 4u);
  EXPECT_NE(enc.ToString().find("Cyclic"), std::string::npos);

  CyclicSyndromeDecoder<GF2> dec(code);
  EXPECT_EQ(dec.Name(), "CyclicSyndrome");
  EXPECT_EQ(dec.DecodingRadius(), 1u);
  EXPECT_EQ(dec.MaxErrors(), 1u);
  EXPECT_GT(dec.TableSize(), 0u);

  // Exhaustive: every message, every single-bit error pattern.
  for (uint64_t m = 0; m < 16; ++m) {
    auto msg = MakeVec(gf2, {m & 1, (m >> 1) & 1, (m >> 2) & 1, (m >> 3) & 1});
    auto cw = enc.Encode(msg);
    auto cw_sys = sys.Encode(msg);
    EXPECT_EQ(explicit_g.Encode(msg), cw);
    ASSERT_TRUE(code.Contains(cw));
    ASSERT_TRUE(code.Contains(cw_sys));
    EXPECT_EQ(enc.Unencode(cw), msg);
    EXPECT_EQ(sys.Unencode(cw_sys), msg);

    auto clean = dec.DecodeWithResult(cw);
    ASSERT_TRUE(clean.Ok());
    EXPECT_EQ(clean.codeword, cw);
    EXPECT_EQ(clean.num_errors, 0u);

    for (std::size_t p = 0; p < 7; ++p) {
      auto rx = cw;
      InjectErrors(gf2, rx, {p}, 1);
      auto res = dec.DecodeWithResult(rx);
      ASSERT_TRUE(res.Ok()) << "m=" << m << " p=" << p;
      EXPECT_EQ(res.codeword, cw);
      EXPECT_EQ(res.num_errors, 1u);
    }
  }

  // Constructor validation.
  auto wrong_degree = MakePoly(gf2, {1, 1});
  EXPECT_THROW((CyclicEncoder<GF2>(code, wrong_degree)), std::invalid_argument);
  EXPECT_THROW((CyclicSyndromeDecoder<GF2>(code, wrong_degree)),
               std::invalid_argument);
  EXPECT_THROW((CyclicSyndromeDecoder<GF2>(code, g, /*max_errors=*/8)),
               std::invalid_argument);
  EXPECT_THROW((CyclicSyndromeDecoder<GF2>(code, g, 1, /*max_table=*/0)),
               std::invalid_argument);
  auto other_gf2 = std::make_shared<GF2>();
  auto foreign_g = MakePoly(other_gf2, {1, 1, 0, 1});
  EXPECT_THROW((CyclicEncoder<GF2>(code, foreign_g)), std::invalid_argument);

  // Decoder input validation.
  EXPECT_THROW(dec.DecodeWithResult(MakeVec(gf2, {1, 0, 1})),
               std::invalid_argument);
}

}  // namespace
