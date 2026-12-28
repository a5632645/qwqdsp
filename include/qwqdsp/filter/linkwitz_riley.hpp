#pragma once
#include "bilinear_svf_design.hpp"
#include "cytomic_svf.hpp"
#include <cmath>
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
