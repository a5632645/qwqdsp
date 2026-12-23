#pragma once
#include "bilinear_svf_design.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace qwqdsp_filter {
namespace detail {
// Normalize the prototype by w = fs/fc before squaring. pi/w remains finite at DC.
inline double MatchedSvfScale(float wc, float sigma, bool prewarp) noexcept {
    constexpr double kPi = std::numbers::pi_v<double>;
    if (!prewarp || wc > std::numbers::pi_v<float> || wc == 0.0f) {
        return 0.5 * wc;
    }
    double const cot = kPi / std::tan(0.5 * wc);
    return kPi / std::sqrt(cot * cot + static_cast<double>(sigma) * sigma);
}

inline SvfOnePole<double> DesignMatchedSvf1(float wc, double hp, double lp, float sigma, bool prewarp) noexcept {
    double const t = MatchedSvfScale(wc, sigma, prewarp);
    double const s = t * (sigma / std::numbers::pi_v<double>);
    double const inv = 1.0 / std::sqrt(1.0 + s * s);
    double const m = s * lp;
    if (hp == 0.0) {
        return {t * inv, std::abs(m) * inv, lp};
    }
    return {t * inv, std::copysign(std::sqrt(hp * hp + m * m) * inv, hp), lp};
}

struct MatchedSvf2Params {
    double s;
    double inv_v;
    double inv_sqrt_v;
    double g;
    double zeta_z;
};

inline MatchedSvf2Params DesignMatchedSvf2(float wc, double zeta, float sigma, bool prewarp,
                                               float pole_scale = 1.0f) noexcept {
    double const t = MatchedSvfScale(wc, sigma, prewarp) * pole_scale;
    double const s = t * (sigma / std::numbers::pi_v<double>);
    double const d = 1.0 - s * s;
    double const b = 2.0 * zeta * s;
    double const v = std::sqrt(d * d + b * b);
    double const inv_v = 1.0 / v;
    double const kappa = 2.0 * zeta * zeta - d;
    double const zeta_z = std::copysign(std::sqrt(std::max(0.0, 0.5 * (v + kappa) * inv_v)), zeta);
    double const inv_sqrt_v = std::sqrt(inv_v);
    return {s, inv_v, inv_sqrt_v, t * inv_sqrt_v, zeta_z};
}

inline std::array<double, 3> MatchedSvf2Mix(MatchedSvf2Params const& p, double m0, double m1,
                                              double m2) noexcept {
    if (m1 == 0.0 && m2 == 0.0) {
        double const r = std::abs(p.s) * p.inv_sqrt_v;
        return {m0, 2.0 * m0 * r, m0 * r * r};
    }
    double const c = m0 * p.s * p.s - m2;
    double const m = p.s * m1;
    double const b = std::copysign(m1 == 0.0 ? std::abs(c) : std::sqrt(c * c + m * m), m0 != 0.0 ? m0 : m2);
    double const radicand = std::max(0.0, (m1 * m1 + 2.0 * m0 * (c + b)) * p.inv_v);
    return {m0, std::copysign(std::sqrt(radicand), m1 != 0.0 ? m1 : m0), b * p.inv_v};
}

class MatchedMapping {
public:
    constexpr explicit MatchedMapping(float sigma = 2.0f, bool prewarp = false) noexcept
        : sigma_(sigma), prewarp_(prewarp) {}

    SvfOnePole<double> FirstOrder(float wc, float hp, float lp) const noexcept {
        return DesignMatchedSvf1(wc, hp, lp, sigma_, prewarp_);
    }

    SvfTwoPole<double> SecondOrder(float wc, float zeta, float lp, float bp, float hp,
                                   float pole_scale = 1.0f) const noexcept {
        auto const p = DesignMatchedSvf2(wc, zeta, sigma_, prewarp_, pole_scale);
        auto const mix = MatchedSvf2Mix(p, lp, bp, hp);
        return {p.g, 2 * p.zeta_z, mix[0], mix[1], mix[2]};
    }
private:
    float sigma_;
    bool prewarp_;
};
} // namespace detail

/**
 * @brief Ivantsov SVF design for either state realization.
 * @note With sigma = 2, match at Nyquist by default or at wc with prewarp enabled.
 */
using MatchedSvfDesign = detail::SvfDesign<detail::MatchedMapping>;
} // namespace qwqdsp_filter
