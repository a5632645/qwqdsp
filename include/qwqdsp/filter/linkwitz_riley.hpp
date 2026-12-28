#pragma once
#include "bilinear_svf_design.hpp"
#include "cytomic_svf.hpp"
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <utility>

namespace qwqdsp_filter {
namespace detail {
inline float LinkwitzRileyGain(float f, float fs) noexcept {
    return static_cast<float>(std::tan(std::numbers::pi * f / fs));
}

inline CytomicSvf<2>::ModeCoeffs LinkwitzRileySection(float g, float damping) noexcept {
    return CytomicSvf<2>::PrepareModes(SvfTwoPole<float>{g, damping, 1, 0, 0});
}
} // namespace detail

/** @brief Second-order Linkwitz-Riley crossover with a critically damped SVF. */
class LinkwitzRiley2 {
public:
    void Reset() noexcept {
        section_.Reset();
    }

    /** @return Lowpass and polarity-corrected highpass, in that order. */
    std::pair<float, float> Tick(float x) noexcept {
        auto const [hp, bp, lp] = section_.TickModes(x, coeffs_);
        return {lp, -hp};
    }

    /** @brief Set the crossover frequency in Hz, with 0 < f < fs/2. */
    void SetCutoff(float f, float fs) noexcept {
        coeffs_ = detail::LinkwitzRileySection(detail::LinkwitzRileyGain(f, fs), 2);
    }

private:
    CytomicSvf<2> section_;
    CytomicSvf<2>::ModeCoeffs coeffs_{};
};

/** @brief Fourth-order Linkwitz-Riley crossover using Cytomic's symmetric bandpass cascade. */
class LinkwitzRiley4 {
public:
    void Reset() noexcept {
        first_.Reset();
        second_.Reset();
    }

    /** @return Lowpass and highpass, in that order. */
    std::pair<float, float> Tick(float x) noexcept {
        auto const [h1, b1, l1] = first_.TickModes(x, coeffs_);
        auto const [h2, b2, l2] = second_.TickModes(b1, coeffs_);
        return {l1 - kDamping * l2 - b2, h1 - kDamping * h2 - b2};
    }

    /** @brief Set the crossover frequency in Hz, with 0 < f < fs/2. */
    void SetCutoff(float f, float fs) noexcept {
        coeffs_ = detail::LinkwitzRileySection(detail::LinkwitzRileyGain(f, fs), kDamping);
    }

private:
    static constexpr float kDamping = std::numbers::sqrt2_v<float>;
    CytomicSvf<2> first_;
    CytomicSvf<2> second_;
    CytomicSvf<2>::ModeCoeffs coeffs_{};
};

/**
 * @brief Three-band LR4 crossover using four shared second-order sections.
 *
 * For fixed cutoffs each mode sums to the product of the two LR4 allpasses.
 * Both modes use the same states. Changing modes redistributes the overlap
 * between low and mid without resetting the filters.
 */
class LinkwitzRiley4ThreeWay {
public:
    enum class Mode {
        Traditional, /**< Split the upper branch and phase-align the low band. */
        Symmetric    /**< Assign both low/high cross terms to the mid band. */
    };

    /** @brief Clear the eight integrator states while retaining both cutoffs. */
    void Reset() noexcept {
        first_.Reset();
        second_.Reset();
        upper_.Reset();
    }

    /**
     * @brief Set both crossover frequencies in Hz before processing.
     * @pre 0 < low_hz <= high_hz < fs/2.
     */
    void SetCutoff(float low_hz, float high_hz, float fs) noexcept {
        double const g1 = std::tan(std::numbers::pi * low_hz / fs);
        double const g2 = std::tan(std::numbers::pi * high_hz / fs);
        lower_ = detail::LinkwitzRileySection(float(g1), std::numbers::sqrt2_v<float>);
        upper_.SetCutoff(high_hz, fs);

        // The ordered prewarped ratio is in (0, 1]. No inverse powers are needed.
        double const r = g1 / g2;
        double const r2 = r * r;
        double const c = 4 * r2 * (1 + r);
        lp1_ = float(c);
        bp1_ = float(-2 * std::numbers::sqrt2 * r2 * r);
        lp2_ = float(1 - c);
        bp2_ = float(-2 * std::numbers::sqrt2 * r * (1 + r) * (1 + r));
        overlap_ = float(r2 * r2);
    }

    /** @return Low, mid and high samples, in that order. */
    std::array<float, 3> Tick(float x, Mode mode = Mode::Traditional) noexcept {
        auto const [h1, b1, l1] = first_.TickModes(x, lower_);
        auto const [h2, b2, l2] = second_.TickModes(l1, lower_);
        float const upper = x - (2 * std::numbers::sqrt2_v<float>) * b1 - l2;
        auto const [mid, high] = upper_.Tick(upper);

        // Synthesize the phase-aligned low band without a fifth allpass section.
        float const base = (lp1_ * l1 + bp1_ * b1) + (lp2_ * l2 + bp2_ * b2);
        float const low = base + overlap_ * (upper - (mid + high));
        float const delta = mode == Mode::Symmetric ? overlap_ * mid : 0.0f;
        return {low - delta, mid + delta, high};
    }

private:
    CytomicSvf<2> first_;
    CytomicSvf<2> second_;
    CytomicSvf<2>::ModeCoeffs lower_{};
    LinkwitzRiley4 upper_;
    float lp1_{};
    float bp1_{};
    float lp2_{};
    float bp2_{};
    float overlap_{};
};

/**
 * @brief Balanced LR4 crossover tree with a fixed number of bands per channel.
 *
 * Each node splits at the middle cutoff, with the extra band on the high
 * side for odd sizes. Each output has the same allpass phase at fixed
 * cutoffs. Individual band magnitudes can differ from a low-first cascade.
 * @tparam NumBands Number of output bands, at least two.
 */
template<std::size_t NumBands>
class LinkwitzRiley4Tree {
    static_assert(NumBands >= 2);
    using Svf = CytomicSvf<2>;

    static constexpr std::size_t CountAllpasses(std::size_t bands) noexcept {
        if (bands <= 1) return 0;
        auto const left = bands / 2;
        return bands - 2 + CountAllpasses(left) + CountAllpasses(bands - left);
    }

public:
    using Cutoffs = std::array<float, NumBands - 1>;
    using Bands = std::array<float, NumBands>;

    /** @brief Clear all split and compensation states, retaining the cutoffs. */
    void Reset() noexcept {
        for (auto& split : splits_) split.Reset();
        for (auto& allpass : allpasses_) allpass.Reset();
    }

    /**
     * @brief Set all crossover frequencies in Hz before processing.
     * @pre Cutoffs are nondecreasing and strictly between 0 and fs/2.
     */
    void SetCutoff(Cutoffs const& cutoffs, float fs) noexcept {
        constexpr float kDamping = std::numbers::sqrt2_v<float>;
        for (std::size_t i = 0; i < cutoffs.size(); ++i) {
            splits_[i].SetCutoff(cutoffs[i], fs);
            float const g = detail::LinkwitzRileyGain(cutoffs[i], fs);
            coeffs_[i] = Svf::Prepare(detail::SvfTwoPole<float>{g, kDamping, 1, -kDamping, 1});
        }
    }

    /** @return All bands from lowest to highest frequency. */
    Bands Tick(float x) noexcept {
        Bands out;
        Split<0, NumBands, 0>(x, out);
        return out;
    }

private:
    // Bands occupy [Lo, Hi). Cutoff i separates bands i and i + 1.
    template<std::size_t Lo, std::size_t Hi, std::size_t Offset>
    void Split(float x, Bands& out) noexcept {
        if constexpr (Hi - Lo == 1) {
            out[Lo] = x;
        } else {
            constexpr auto kMid = Lo + (Hi - Lo) / 2;
            auto [low, high] = splits_[kMid - 1].Tick(x);

            // Apply the opposite subtree's allpasses once before branching.
            auto state = Offset;
            for (auto i = kMid; i < Hi - 1; ++i)
                low = allpasses_[state++].Tick(low, coeffs_[i]);
            for (auto i = Lo; i < kMid - 1; ++i)
                high = allpasses_[state++].Tick(high, coeffs_[i]);

            // This node uses one state pair per cutoff except its own.
            constexpr auto kLeft = Offset + (Hi - Lo - 2);
            constexpr auto kRight = kLeft + CountAllpasses(kMid - Lo);
            Split<Lo, kMid, kLeft>(low, out);
            Split<kMid, Hi, kRight>(high, out);
        }
    }

    std::array<LinkwitzRiley4, NumBands - 1> splits_{};
    std::array<Svf::Coeffs, NumBands - 1> coeffs_{};
    std::array<Svf, CountAllpasses(NumBands)> allpasses_{};
};

/** @brief Sixth-order Linkwitz-Riley crossover with two real poles in the first section. */
class LinkwitzRiley6 {
public:
    void Reset() noexcept {
        first_.Reset();
        second_.Reset();
        third_.Reset();
    }

    /** @return Lowpass and polarity-corrected highpass, in that order. */
    std::pair<float, float> Tick(float x) noexcept {
        auto const [h1, b1, l1] = first_.TickModes(x, real_);
        auto const [h2, b2, l2] = second_.TickModes(b1, pair_);
        float const b3 = third_.TickModes(b2, pair_)[1];
        // (1 - s)(1 + s + s^2) + s^3 = 1. Reverse the numerator for HP.
        float const common = b3 - b2;
        return {l1 - 2 * l2 + common, -(h1 - 2 * h2 + common)};
    }

    /** @brief Set the crossover frequency in Hz, with 0 < f < fs/2. */
    void SetCutoff(float f, float fs) noexcept {
        float const g = detail::LinkwitzRileyGain(f, fs);
        real_ = detail::LinkwitzRileySection(g, 2);
        pair_ = detail::LinkwitzRileySection(g, 1);
    }

private:
    CytomicSvf<2> first_;
    CytomicSvf<2> second_;
    CytomicSvf<2> third_;
    CytomicSvf<2>::ModeCoeffs real_{};
    CytomicSvf<2>::ModeCoeffs pair_{};
};

/** @brief Eighth-order Linkwitz-Riley crossover sharing a fourth-order allpass. */
class LinkwitzRiley8 {
public:
    void Reset() noexcept {
        for (auto& section : sections_) {
            section.Reset();
        }
    }

    /** @return Lowpass and highpass, in that order. */
    std::pair<float, float> Tick(float x) noexcept {
        auto const [h1, b1, l1] = sections_[0].TickModes(x, a_);
        auto const [h2, b2, l2] = sections_[1].TickModes(l1, b_);
        // The first Butterworth cascade provides D(-s)/D(s) without extra states.
        float const allpass = x + (2 * (kA + kB)) * (kB * h2 - b1);
        float const l3 = sections_[2].TickModes(l2, a_)[2];
        float const low = sections_[3].TickModes(l3, b_)[2];
        return {low, allpass - low};
    }

    /** @brief Set the crossover frequency in Hz, with 0 < f < fs/2. */
    void SetCutoff(float f, float fs) noexcept {
        float const g = detail::LinkwitzRileyGain(f, fs);
        a_ = detail::LinkwitzRileySection(g, kA);
        b_ = detail::LinkwitzRileySection(g, kB);
    }

private:
    // sqrt(2 +- sqrt(2))
    static constexpr float kA = 1.847759065f;
    static constexpr float kB = 0.765366865f;
    CytomicSvf<2> sections_[4];
    CytomicSvf<2>::ModeCoeffs a_{};
    CytomicSvf<2>::ModeCoeffs b_{};
};
} // namespace qwqdsp_filter
