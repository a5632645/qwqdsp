#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <vector>

#if defined(__AVX2__) && (defined(__FMA__) || defined(_MSC_VER))
#include <immintrin.h>
#endif

#include "vocoder_svf_bell_fit.hpp"
#include "qwqdsp/filter/tpt_svf.hpp"
#include "vocoder_svf_bell_lp2bp.hpp"
#include "qwqdsp/oscillator/blit.hpp"

// All-Bell vocoder with fitted synthesis edges and an independent analysis bank.
// This logic lives in the example on purpose; it is not a library component.
namespace vocoder_svf::detail {

inline constexpr float kSampleRate = 48000.0f;
inline constexpr int kNumBands = 24;
inline constexpr float kFloorDb = -60.0f;
inline constexpr float kSectionGain = 3.981071706f; // +12 dB
inline constexpr float kMinGain = 0.003981071706f; // -48 dB
// All gains must fit the radius lookup range.
static_assert(kMinGain > 1.0f / 256.0f && kSectionGain < 256.0f);
inline constexpr float kDefaultBwComp = 0.5f;
inline constexpr float kShortEnvMs = 5.0f; // fixed fast follower for onsets/transients
inline constexpr float kLongEnvMinMs = 5.0f;
inline constexpr float kLongEnvMaxMs = 100.0f;
inline constexpr float kLongEnvDefaultMs = 20.0f;
// Onset crossfade: use the fast follower only when it leads the slow follower by
// a clear ratio (transient), and smooth the weight to avoid switching artifacts.
inline constexpr float kTransientRatioLow = 1.5f;
inline constexpr float kTransientRatioHigh = 3.0f;
inline constexpr float kTransientBlendMs = 6.0f;
inline constexpr std::array<int, 4> kOrders{4, 8, 16, 24};
inline constexpr int kDefaultOrderIndex = 1; // N = 4
inline constexpr float kMinCarrierHz = 55.0f;
inline constexpr float kMaxCarrierHz = 440.0f;
inline constexpr float kDefaultCarrierHz = 110.0f;
inline constexpr float kBlitHarmonicRatio = 0.98f;
inline constexpr float kReferenceGain = 15.8489319f; // 10^(24/20)
inline constexpr float kOutputCompensation = kReferenceGain / kSectionGain;

struct RawCoeff {
    float a1;
    float b1;
    float b2;
    float m0;
    float m1;
    float m2;
};

struct EngineStatus {
    std::array<float, kNumBands> target_db{};
    float peak{};
    float carrier_f0{};
    int order_index{kDefaultOrderIndex};
};

namespace design {

inline constexpr float kLowHz = 40.0f;
inline constexpr float kHighHz = 12000.0f;
inline constexpr double kErbSlope = 0.00437;

// The scale factor in 21.4 * log10(1 + 0.00437 * f) cancels on normalization.
inline double ErbPosition(double hz) noexcept {
    double const low = std::log1p(kErbSlope * kLowHz);
    double const high = std::log1p(kErbSlope * kHighHz);
    return (std::log1p(kErbSlope * hz) - low) / (high - low);
}

inline std::array<float, kNumBands + 1> MakeEdges() noexcept {
    std::array<float, kNumBands + 1> edges{};
    double const low = std::log1p(kErbSlope * kLowHz);
    double const high = std::log1p(kErbSlope * kHighHz);
    edges.front() = kLowHz;
    edges.back() = kHighHz;
    for (int i = 1; i < kNumBands; ++i) {
        double const t = static_cast<double>(i) / kNumBands;
        edges[i] = static_cast<float>(std::expm1(std::lerp(low, high, t)) / kErbSlope);
    }
    return edges;
}

inline std::vector<std::complex<double>> Roots(double radius, double low, double high, int order, double fs) {
    double const a = std::tan(std::numbers::pi * low / fs);
    double const b = std::tan(std::numbers::pi * high / fs);
    int const n = order / 2;
    std::vector<std::complex<double>> t(static_cast<std::size_t>(n));
    std::vector<std::complex<double>> d(static_cast<std::size_t>(n));
    for (int k = 0; k < n; ++k) {
        double const angle = std::numbers::pi * (0.5 + (static_cast<double>(k) + 0.5) / static_cast<double>(order));
        std::complex<double> const unit(std::cos(angle), std::sin(angle));
        t[static_cast<std::size_t>(k)] = radius * unit * (b - a) * 0.5;
        d[static_cast<std::size_t>(k)] = std::sqrt(t[static_cast<std::size_t>(k)] * t[static_cast<std::size_t>(k)] - a * b);
    }
    std::vector<std::complex<double>> out;
    out.reserve(static_cast<std::size_t>(order));
    for (int k = 0; k < n; ++k) {
        out.push_back(t[static_cast<std::size_t>(k)] + d[static_cast<std::size_t>(k)]);
    }
    for (int k = 0; k < n; ++k) {
        out.push_back(t[static_cast<std::size_t>(k)] - d[static_cast<std::size_t>(k)]);
    }
    return out;
}

inline std::vector<RawCoeff> DesignBandpass(double low, double high, int order, double fs) {
    double const radius = std::pow(3.0, -1.0 / (2.0 * static_cast<double>(order)));
    auto const p = Roots(radius, low, high, order, fs);
    double const a = std::tan(std::numbers::pi * low / fs);
    double const b = std::tan(std::numbers::pi * high / fs);
    std::vector<RawCoeff> out;
    out.reserve(p.size());
    for (auto const& root : p) {
        double const g = std::abs(root);
        double const k = -2.0 * root.real() / g;
        double const a1 = 1.0 / (1.0 + g * (g + k));
        double const m1 = radius * (b - a) / g;
        out.push_back(RawCoeff{
            static_cast<float>(a1),
            static_cast<float>(g * a1),
            static_cast<float>(g * g * a1),
            0.0f,
            static_cast<float>(m1),
            0.0f,
        });
    }
    return out;
}

inline qwqdsp_filter::TptSvf<2>::Coeffs MakeSvfCoeffs(RawCoeff const& c) noexcept {
    float const inv_a = 1.0f / c.a1;
    float const g = c.b1 * inv_a;
    float const k = (inv_a - 1.0f - g * g) / g;
    qwqdsp_filter::TptSvf<2>::Coeffs out{};
    out.g = g;
    out.g1 = g + k;
    out.d = c.a1;
    out.hp = c.m0;
    out.bp = c.m1 + c.m0 * k;
    out.lp = c.m2 + c.m0;
    return out;
}

} // namespace design

#if defined(__AVX2__) && (defined(__FMA__) || defined(_MSC_VER))
// G = 2^e * m. Approximate m^(-1/N) on [1, 2) and select 2^(-e/N) in-register.
class SectionRadius {
public:
    void Init() noexcept {}

    void Convert(std::array<float, kNumBands>& gains, int order_index) const noexcept {
        static_assert(kNumBands % 8 == 0);
        static_assert(kOrders == std::array{4, 8, 16, 24});
        auto const& c = kCoeffs[order_index];
        auto const low_scales = _mm256_loadu_ps(c + 9);
        auto const high_scales = _mm256_loadu_ps(c + 17);
        auto const one = _mm256_set1_ps(1.0f);
        for (int i = 0; i < kNumBands; i += 8) {
            auto const gain = _mm256_loadu_ps(gains.data() + i);
            auto const bits = _mm256_castps_si256(gain);
            // Biased exponents 119..134 correspond to e = -8..7.
            auto const index = _mm256_sub_epi32(_mm256_srli_epi32(bits, 23), _mm256_set1_epi32(119));
            auto const fraction = _mm256_and_si256(bits, _mm256_set1_epi32(0x7fffff));
            auto const mantissa = _mm256_or_si256(fraction, _mm256_set1_epi32(0x3f800000));
            auto const x = _mm256_sub_ps(_mm256_castsi256_ps(mantissa), _mm256_set1_ps(1.5f));
            auto y = _mm256_set1_ps(c[8]);
            for (int j = 7; j >= 0; --j) {
                y = _mm256_fmadd_ps(y, x, _mm256_set1_ps(c[j]));
            }
            auto const upper = _mm256_cmpgt_epi32(index, _mm256_set1_epi32(7));
            auto const scale = _mm256_blendv_ps(_mm256_permutevar8x32_ps(low_scales, index),
                                                _mm256_permutevar8x32_ps(high_scales, index),
                                                _mm256_castsi256_ps(upper));
            auto const radius = _mm256_mul_ps(y, scale);
            auto const unity = _mm256_cmp_ps(gain, one, _CMP_EQ_OQ);
            _mm256_storeu_ps(gains.data() + i, _mm256_blendv_ps(radius, one, unity));
        }
    }

private:
    // Degree-8 relative minimax coefficients in ascending powers of m - 1.5,
    // followed by the sixteen exponent scales in ascending order of e.
    static constexpr float kCoeffs[4][25] = {
        { // N = 4
            9.036020064475e-1f, -1.506001168903e-1f, 6.274964178698e-2f,
            -3.138646213150e-2f, 1.700913606839e-2f, -9.470489296855e-3f,
            5.472394429003e-3f, -4.154966929974e-3f, 2.614391926828e-3f,
            4.000000000000e+0f, 3.363585661015e+0f, 2.828427124746e+0f, 2.378414230005e+0f,
            2.000000000000e+0f, 1.681792830507e+0f, 1.414213562373e+0f, 1.189207115003e+0f,
            1.000000000000e+0f, 8.408964152537e-1f, 7.071067811865e-1f, 5.946035575014e-1f,
            5.000000000000e-1f, 4.204482076269e-1f, 3.535533905933e-1f, 2.973017787507e-1f,
        },
        { // N = 8
            9.505798262327e-1f, -7.921490211751e-2f, 2.970540506322e-2f,
            -1.403202803408e-2f, 7.312011630674e-3f, -3.956892580064e-3f,
            2.229786779268e-3f, -1.646857472866e-3f, 1.024703425257e-3f,
            2.000000000000e+0f, 1.834008086409e+0f, 1.681792830507e+0f, 1.542210825408e+0f,
            1.414213562373e+0f, 1.296839554651e+0f, 1.189207115003e+0f, 1.090507732665e+0f,
            1.000000000000e+0f, 9.170040432047e-1f, 8.408964152537e-1f, 7.711054127040e-1f,
            7.071067811865e-1f, 6.484197773255e-1f, 5.946035575014e-1f, 5.452538663326e-1f,
        },
        { // N = 16
            9.749768336321e-1f, -4.062399850400e-2f, 1.438758053371e-2f,
            -6.596255115431e-3f, 3.368550348723e-3f, -1.796444604647e-3f,
            9.995456904160e-4f, -7.279997330918e-4f, 4.503653708129e-4f,
            1.414213562373e+0f, 1.354255546937e+0f, 1.296839554651e+0f, 1.241857812073e+0f,
            1.189207115003e+0f, 1.138788634757e+0f, 1.090507732665e+0f, 1.044273782427e+0f,
            1.000000000000e+0f, 9.576032806986e-1f, 9.170040432047e-1f, 8.781260801866e-1f,
            8.408964152537e-1f, 8.052451659746e-1f, 7.711054127040e-1f, 7.384130729697e-1f,
        },
        { // N = 24
            9.832475306306e-1f, -2.731240838804e-2f, 9.483419466866e-3f,
            -4.303900458305e-3f, 2.182951660708e-3f, -1.158443639576e-3f,
            6.418187960385e-4f, -4.652751319078e-4f, 2.872736135737e-4f,
            1.259921049895e+0f, 1.224053543305e+0f, 1.189207115003e+0f, 1.155352696872e+0f,
            1.122462048309e+0f, 1.090507732665e+0f, 1.059463094359e+0f, 1.029302236643e+0f,
            1.000000000000e+0f, 9.715319411536e-1f, 9.438743126817e-1f, 9.170040432047e-1f,
            8.908987181403e-1f, 8.655365610061e-1f, 8.408964152537e-1f, 8.169577266205e-1f,
        },
    };
};
#else
// Approximate G^(-1/N) on [1/256, 256) with 32 cubic segments per octave.
// The normalized offset from each segment center is at most 1/65.
class SectionRadius {
    static_assert(sizeof(float) == 4 && std::numeric_limits<float>::is_iec559);
    static constexpr int kShift = 23 - 5; // Keep five mantissa bits.
    static constexpr unsigned kSegments = 16 * 32;

public:
    void Init() noexcept {
        for (unsigned i = 0; i < kSegments; ++i) {
            double const center = Center(i);
            for (std::size_t j = 0; j < kOrders.size(); ++j) {
                double const e = -1.0 / kOrders[j];
                double const a = std::pow(center, e);
                double const b = a * e / center;
                double const c = b * (e - 1.0) / (2.0 * center);
                double const d = c * (e - 2.0) / (3.0 * center);
                table_[j][i] = {float(a), float(b), float(c), float(d)};
            }
        }
    }

    void Convert(std::array<float, kNumBands>& gains, int order_index) const noexcept {
        for (float& gain : gains) {
            gain = Get(gain, order_index);
        }
    }

private:
    float Get(float gain, int order_index) const noexcept {
        // Mask the index so even a non-finite input cannot escape the table.
        unsigned const i = ((std::bit_cast<std::uint32_t>(gain) - kFirst) >> kShift) & (kSegments - 1);
        auto const& c = table_[order_index][i];
        float const x = gain - Center(i);
        return gain == 1.0f ? 1.0f : ((c.d * x + c.c) * x + c.b) * x + c.a;
    }

    static constexpr auto kFirst = std::bit_cast<std::uint32_t>(1.0f / 256.0f);
    static float Center(unsigned i) noexcept {
        return std::bit_cast<float>(kFirst + (i << kShift) + (1u << (kShift - 1)));
    }

    struct Cubic {
        float a;
        float b;
        float c;
        float d;
    };
    std::array<std::array<Cubic, kSegments>, kOrders.size()> table_{};
};

#endif

class Vocoder {
public:
    void Init(float fs = kSampleRate) {
        fs_ = fs;
        radius_.Init();
        edges_ = design::MakeEdges();

        for (int band = 0; band < kNumBands; ++band) {
            auto coeffs = design::DesignBandpass(edges_[static_cast<std::size_t>(band)],
                                                 edges_[static_cast<std::size_t>(band + 1)], 4,
                                                 static_cast<double>(fs_));
            for (int i = 0; i < 4; ++i) {
                auto const c = design::MakeSvfCoeffs(coeffs[i]);
                auto& stage = analysis_[i];
                stage.g[band] = c.g;
                stage.g1[band] = c.g1;
                stage.d[band] = c.d;
                stage.bp[band] = c.bp;
            }
            short_env_[static_cast<std::size_t>(band)] = 0.0f;
            long_env_[static_cast<std::size_t>(band)] = 0.0f;
            transient_weight_[static_cast<std::size_t>(band)] = 0.0f;
        }

        InitBandwidthCompensation();
        auto prefilter = design::DesignBandpass(edges_.front(), edges_.back(), 4, static_cast<double>(fs_));
        prefilter_sections_ = static_cast<int>(prefilter.size());
        for (int s = 0; s < prefilter_sections_; ++s) {
            prefilter_coeffs_[static_cast<std::size_t>(s)] =
                design::MakeSvfCoeffs(prefilter[static_cast<std::size_t>(s)]);
        }
        ResetAnalysis();

        short_coeff_ = 1.0f - std::exp(-1.0f / (fs_ * (kShortEnvMs * 0.001f)));
        long_coeff_ = 1.0f - std::exp(-1.0f / (fs_ * (kLongEnvDefaultMs * 0.001f)));
        blend_coeff_ = 1.0f - std::exp(-1.0f / (fs_ * (kTransientBlendMs * 0.001f)));

        current_order_index_ = -1;
        carrier_f0_ = kDefaultCarrierHz;
        carrier_initialized_ = false;
        lr_mix_ = 0.0f;
        lr_step_ = 1.0f / (0.005f * fs_);
        blit_freq_ = -1.0f;
        blit_.SetAmp(kBlitHarmonicRatio);
        blit_.SetNLimit(1024);
    }

    void Process(float const* input, float* output, std::size_t count, int order_index,
                 float manual_f0_hz, float env_time_ms, EngineStatus* status,
                 std::size_t channels = 1, bool lr = false, float bw_comp = kDefaultBwComp) noexcept {
        bw_comp = std::clamp(bw_comp, 0.0f, 1.0f);
        if (bw_comp != current_bw_comp_) {
            current_bw_comp_ = bw_comp;
            for (int i = 0; i < kNumBands; ++i) {
                analysis_.back().bp[i] = base_bp_[i] * std::exp(bw_comp * log_weight_[i]);
            }
        }
        channels = std::max<std::size_t>(channels, 1);
        lr_target_ = lr && channels >= 2 ? 1.0f : 0.0f;
        if (!carrier_initialized_ || channels == 1) lr_mix_ = lr_target_;
        order_index = std::clamp(order_index, 0, static_cast<int>(kOrders.size()) - 1);
        if (order_index != current_order_index_) {
            current_order_index_ = order_index;
            ConfigureOrder();
        }
        float const manual_f0 = std::clamp(manual_f0_hz, 20.0f, 1000.0f);
        if (!carrier_initialized_) {
            carrier_f0_ = manual_f0;
            carrier_initialized_ = true;
        }
        float const f0_smooth = 1.0f - std::exp(-1.0f / (fs_ * 0.020f));
        float const clamped_env_ms = std::clamp(env_time_ms, kLongEnvMinMs, kLongEnvMaxMs);
        if (clamped_env_ms != current_env_ms_) {
            current_env_ms_ = clamped_env_ms;
            long_coeff_ = 1.0f - std::exp(-1.0f / (fs_ * (current_env_ms_ * 0.001f)));
        }

        switch (order_index) {
        case 0: ProcessBlock<1>(input, output, count, manual_f0, f0_smooth, channels); break;
        case 1: ProcessBlock<2>(input, output, count, manual_f0, f0_smooth, channels); break;
        case 2: ProcessBlock<4>(input, output, count, manual_f0, f0_smooth, channels); break;
        case 3: ProcessBlock<6>(input, output, count, manual_f0, f0_smooth, channels); break;
        }

        if (status != nullptr) {
            double const denom = std::max(static_cast<double>(last_peak_), 1e-12);
            for (int band = 0; band < kNumBands; ++band) {
                double const ratio = envelopes_[band] / denom;
                double const db = 20.0 * std::log10(std::max(ratio, 1e-12));
                status->target_db[band] = static_cast<float>(std::max<double>(kFloorDb, db));
            }
            status->peak = last_peak_;
            status->carrier_f0 = carrier_f0_;
            status->order_index = current_order_index_;
        }
    }

    std::array<float, kNumBands + 1> const& Edges() const noexcept { return edges_; }

private:
    template<int Pairs>
    void ProcessBlock(float const* input, float* output, std::size_t count,
                      float manual_f0, float f0_smooth, std::size_t channels) noexcept {
#if defined(__AVX2__) && (defined(__FMA__) || defined(_MSC_VER))
        static_assert(BellWavefront::kBands == kNumBands);
        constexpr int kBlock = BellWavefront::kBlock;
        BellWavefront::Radii radii;
        std::array<float, kBlock> scales;
        while (count > 0) {
            int const size = static_cast<int>(std::min<std::size_t>(count, kBlock));
            for (int i = 0; i < size; ++i) {
                output[i] = PrepareSample(input + i * channels, channels, manual_f0, f0_smooth);
                radii[i] = section_values_;
                scales[i] = last_peak_ * kOutputCompensation;
            }
            wave_.Process<Pairs>(output, radii, size, damping_);
            for (int i = 0; i < size; ++i) {
                output[i] *= scales[i];
            }
            input += size * channels;
            output += size;
            count -= size;
        }
#else
        for (std::size_t i = 0; i < count; ++i) {
            float y = PrepareSample(input + i * channels, channels, manual_f0, f0_smooth);
            for (int band = 0; band < kNumBands; ++band) {
                y = bells_[band].Tick<Pairs>(y, section_values_[band], damping_);
            }
            output[i] = y * (last_peak_ * kOutputCompensation);
        }
#endif
    }

    // Analyze one frame and return its prefiltered carrier sample.
    float PrepareSample(float const* frame, std::size_t channels, float manual_f0, float f0_smooth) noexcept {
        // Crossfade both signal paths together without resetting the filter states.
        lr_mix_ += std::clamp(lr_target_ - lr_mix_, -lr_step_, lr_step_);
        float const left = frame[0];
        float const right = channels >= 2 ? frame[1] : left;
        float const input = std::lerp(0.5f * (left + right), left, lr_mix_);
        alignas(32) std::array<float, kNumBands> values;
        values.fill(input);
        for (auto& stage : analysis_) {
            stage.Process(values);
        }
        float peak = 0.0f;
        for (int band = 0; band < kNumBands; ++band) {
            float const rectified = std::abs(values[band]);
            float& short_env = short_env_[static_cast<std::size_t>(band)];
            short_env += (rectified - short_env) * short_coeff_;
            float& long_env = long_env_[static_cast<std::size_t>(band)];
            long_env += (rectified - long_env) * long_coeff_;

            float weight_target = 0.0f;
            if (long_env > 1e-9f) {
                float const ratio = short_env / long_env;
                float const x = std::clamp((ratio - kTransientRatioLow) /
                                               (kTransientRatioHigh - kTransientRatioLow),
                                           0.0f, 1.0f);
                weight_target = x * x * (3.0f - 2.0f * x);
            }
            float& weight = transient_weight_[static_cast<std::size_t>(band)];
            weight += (weight_target - weight) * blend_coeff_;
            envelopes_[static_cast<std::size_t>(band)] = long_env + weight * (short_env - long_env);
            peak = std::max(peak, envelopes_[static_cast<std::size_t>(band)]);
        }
        last_peak_ = peak;
        float const inv_peak = 1.0f / std::max(peak, 1e-12f);
        for (int band = 0; band < kNumBands; ++band) {
            float const rel = std::clamp(envelopes_[band] * inv_peak, 0.0f, 1.0f);
            section_values_[band] = std::max(kMinGain, rel * kSectionGain);
        }

        radius_.Convert(section_values_, current_order_index_);
        carrier_f0_ += (manual_f0 - carrier_f0_) * f0_smooth;

        if (std::abs(carrier_f0_ - blit_freq_) > 0.01f) {
            blit_freq_ = carrier_f0_;
            blit_.SetW(2.0f * std::numbers::pi_v<float> * carrier_f0_ / fs_);
        }
        float const carrier = blit_.Impluse();

        float y = std::lerp(carrier, right, lr_mix_);
        for (int s = 0; s < prefilter_sections_; ++s) {
            y = prefilter_states_[static_cast<std::size_t>(s)].Tick(y, prefilter_coeffs_[static_cast<std::size_t>(s)]);
        }

        return y;
    }

    // Independent bands occupy contiguous lanes for SIMD across each TPT stage.
    struct alignas(32) AnalysisStage {
        using Bands = std::array<float, kNumBands>;
        Bands g{};
        Bands g1{};
        Bands d{};
        Bands bp{};
        Bands s1{};
        Bands s2{};

        void Process(Bands& values) noexcept {
            for (int i = 0; i < kNumBands; ++i) {
                float const hp = (values[i] - g1[i] * s1[i] - s2[i]) * d[i];
                float const v1 = g[i] * hp;
                float const b = v1 + s1[i];
                float const v2 = g[i] * b;
                s1[i] = b + v1;
                s2[i] = (v2 + s2[i]) + v2;
                values[i] = bp[i] * b;
            }
        }
    };

    void InitBandwidthCompensation() noexcept {
        // Integrate the fourth-order Butterworth prototype after the digital BP mapping.
        // The design has amplitude 0.5 at each edge, hence the factor of three.
        constexpr int kBins = 16384;
        std::array<double, kNumBands + 1> u{};
        std::array<double, kNumBands> energy{};
        int reference = 0;
        for (int i = 0; i <= kNumBands; ++i) {
            u[i] = std::tan(std::numbers::pi * edges_[i] / fs_);
            if (i < kNumBands && edges_[i] <= 1000.0f) reference = i;
        }
        for (int bin = 0; bin < kBins; ++bin) {
            double const x = std::tan(std::numbers::pi * (bin + 0.5) / (2 * kBins));
            for (int i = 0; i < kNumBands; ++i) {
                double const t = (x * x - u[i] * u[i + 1]) / (x * (u[i + 1] - u[i]));
                double const t4 = t * t * t * t;
                energy[i] += 1.0 / (1.0 + 3.0 * t4 * t4);
            }
        }
        // Bin width cancels in the ENBW ratio. Keep the original gain for absolute updates.
        base_bp_ = analysis_.back().bp;
        for (int i = 0; i < kNumBands; ++i) {
            log_weight_[i] = static_cast<float>(0.5 * std::log(energy[reference] / energy[i]));
        }
        current_bw_comp_ = 0.0f;
    }

    void ResetAnalysis() noexcept {
        for (auto& stage : analysis_) {
            stage.s1.fill(0.0f);
            stage.s2.fill(0.0f);
        }
        for (auto& state : prefilter_states_) {
            state.Reset();
        }
        envelopes_.fill(0.0f);
        short_env_.fill(0.0f);
        long_env_.fill(0.0f);
        transient_weight_.fill(0.0f);
        last_peak_ = 0.0f;
    }

    void ConfigureOrder() noexcept {
        int const order = kOrders[static_cast<std::size_t>(current_order_index_)];
        int const prototype_order = order / 2;
        for (int sec = 0; sec < prototype_order / 2; ++sec) {
            double const theta = 3.14159265358979323846 * (0.5 + (sec + 0.5) / prototype_order);
            damping_[sec] = -2.0f * static_cast<float>(std::cos(theta));
        }
        static_assert(kOrders == std::array{4, 8, 16, 24});
        auto const fitted = bell_fit::Design(edges_, fs_, current_order_index_);
        for (int band = 0; band < kNumBands; ++band) {
            float const w1 = fitted[band].w1;
            float const w2 = fitted[band].w2;
#if defined(__AVX2__) && (defined(__FMA__) || defined(_MSC_VER))
            wave_.Init(band, w1, w2);
#else
            bells_[band].Init(w1, w2);
#endif
        }
    }

    float fs_{kSampleRate};
    std::array<float, kNumBands + 1> edges_{};
    std::array<float, 6> damping_{};
#if defined(__AVX2__) && (defined(__FMA__) || defined(_MSC_VER))
    BellWavefront wave_{};
#else
    std::array<TptLp2BpBell, kNumBands> bells_{};
#endif
    SectionRadius radius_{};
    int current_order_index_{-1};
    std::array<AnalysisStage, 4> analysis_{};
    std::array<float, kNumBands> short_env_{};
    std::array<float, kNumBands> long_env_{};
    std::array<float, kNumBands> transient_weight_{};
    std::array<float, kNumBands> envelopes_{};
    std::array<float, kNumBands> section_values_{};
    float short_coeff_{};
    float long_coeff_{};
    float blend_coeff_{};
    AnalysisStage::Bands base_bp_{};
    AnalysisStage::Bands log_weight_{};
    float current_bw_comp_{};
    float current_env_ms_{kLongEnvDefaultMs};
    float last_peak_{};

    int prefilter_sections_{};
    std::array<qwqdsp_filter::TptSvf<2>::Coeffs, 8> prefilter_coeffs_{};
    std::array<qwqdsp_filter::TptSvf<2>, 8> prefilter_states_{};

    qwqdsp_oscillator::Blit blit_;
    float lr_mix_{};
    float lr_target_{};
    float lr_step_{};
    float blit_freq_{-1.0f};
    float carrier_f0_{kDefaultCarrierHz};
    bool carrier_initialized_{};

};

} // namespace vocoder_svf::detail
