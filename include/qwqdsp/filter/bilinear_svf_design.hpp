#pragma once
#include <cmath>
#include <numbers>

namespace qwqdsp_filter {
namespace detail {
template<class T>
struct SvfOnePole {
    T g, hp, lp;
};

template<class T>
struct SvfTwoPole {
    T g, k, lp, bp, hp;
};

struct BilinearMapping {
    static float Gain(float wc) noexcept {
        // float(pi) lies above pi, where tan(wc/2) would be negative.
        if (wc == std::numbers::pi_v<float>) {
            return static_cast<float>(std::tan(std::numbers::pi / 2));
        }
        return std::tan(0.5f * wc);
    }

    static SvfOnePole<float> FirstOrder(float wc, float hp, float lp) noexcept {
        return {Gain(wc), hp, lp};
    }

    static SvfTwoPole<float> SecondOrder(float wc, float zeta, float lp, float bp, float hp,
                                        float pole_scale = 1.0f) noexcept {
        return {Gain(wc) * pole_scale, 2 * zeta, lp, bp, hp};
    }
};

/**
 * @brief Analog prototypes shared by the bilinear and matched mappings.
 * @note wc is in radians/sample, q is positive and gain_db is in dB.
 *       FirstOrder mixes HP/LP. SecondOrder takes zeta = 1/(2Q) and mixes LP/BP/HP.
 */
template<class Mapping>
struct SvfDesign : Mapping {
    using Mapping::Mapping;
    using Mapping::FirstOrder;
    using Mapping::SecondOrder;

    auto Lowpass(float wc) const noexcept { return FirstOrder(wc, 0, 1); }
    auto Highpass(float wc) const noexcept { return FirstOrder(wc, 1, 0); }
    auto Allpass(float wc) const noexcept { return FirstOrder(wc, 1, -1); }

    auto Pass() const noexcept { return SecondOrder(0, 0, 1, 0, 1); }
    auto Lowpass(float wc, float q) const noexcept { return SecondOrder(wc, 0.5f / q, 1, 0, 0); }
    auto Highpass(float wc, float q) const noexcept { return SecondOrder(wc, 0.5f / q, 0, 0, 1); }
    auto Bandpass(float wc, float q) const noexcept { return SecondOrder(wc, 0.5f / q, 0, 1, 0); }
    auto Notch(float wc, float q) const noexcept { return SecondOrder(wc, 0.5f / q, 1, 0, 1); }
    auto Peak(float wc, float q) const noexcept { return SecondOrder(wc, 0.5f / q, -1, 0, 1); }

    auto NormalizedBandpass(float wc, float q) const noexcept {
        float const k = 1 / q;
        return SecondOrder(wc, k / 2, 0, k, 0);
    }

    auto Allpass(float wc, float q) const noexcept {
        float const k = 1 / q;
        return SecondOrder(wc, k / 2, 1, -k, 1);
    }

    auto Bell(float wc, float q, float gain_db) const noexcept {
        float const a = std::pow(10.0f, gain_db / 40);
        float const k = 1 / (q * a);
        return SecondOrder(wc, k / 2, 1, k * a * a, 1);
    }

    auto LowShelf(float wc, float q, float gain_db) const noexcept {
        float const a = std::pow(10.0f, gain_db / 40);
        return SecondOrder(wc, 0.5f / q, a * a, a / q, 1, 1 / std::sqrt(a));
    }

    auto HighShelf(float wc, float q, float gain_db) const noexcept {
        float const a = std::pow(10.0f, gain_db / 40);
        return SecondOrder(wc, 0.5f / q, 1, a / q, a * a, std::sqrt(a));
    }
};
} // namespace detail

/** @brief Prewarped bilinear SVF design for either state realization. */
using BilinearSvfDesign = detail::SvfDesign<detail::BilinearMapping>;
} // namespace qwqdsp_filter
