#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace qwqdsp_filter {
namespace detail {
inline double MatchedTptSvfOmega(float wc, float sigma, bool prewarp) noexcept {
    double const w = 2.0 * std::numbers::pi_v<double> / static_cast<double>(wc);
    if (!prewarp || !(wc <= std::numbers::pi_v<float>)) {
        return w;
    }
    double const s = static_cast<double>(sigma);
    double const cot = std::numbers::pi_v<double> / std::tan(static_cast<double>(wc) / 2.0);
    return std::hypot(s, cot);
}

struct MatchedTptSvf2Params {
    double w{};
    double sigma{};
    double v{};
    double g{};
    double zeta_z{};
};

inline MatchedTptSvf2Params DesignMatchedTptSvf2(float wc, double zeta, float sigma, bool prewarp) noexcept {
    double const w = MatchedTptSvfOmega(wc, sigma, prewarp);
    double const s = static_cast<double>(sigma);
    double const s2 = s * s;
    double const w2 = w * w;
    double const v = std::hypot(w2 - s2, 2.0 * zeta * w * s);
    double const kappa = w2 * (2.0 * zeta * zeta - 1.0) + s2;
    double const g = std::numbers::pi_v<double> / std::sqrt(v);
    double const zeta_z = std::copysign(std::sqrt(std::max(0.0, (v + kappa) / (2.0 * v))), zeta);
    return {w, s, v, g, zeta_z};
}

/**
 * @return [lowpass, bandpass, highpass] digital mix coefficients
 */
inline std::array<double, 3> MatchedTptSvf2Mix(MatchedTptSvf2Params const& params, double m0, double m1,
                                               double m2) noexcept {
    double const s2 = params.sigma * params.sigma;
    double const w2 = params.w * params.w;
    double const c = m0 * s2 - m2 * w2;
    double const m = params.w * m1;
    double const b_sign = (m0 != 0.0) ? m0 : m2;
    double const b = std::copysign(std::hypot(c, params.sigma * m), b_sign);
    double const m1_radicand = std::max(0.0, (m * m + 2.0 * m0 * (c + b)) / params.v);
    double const m1_sign = (m1 != 0.0) ? m1 : m0;
    double const m1_z = std::copysign(std::sqrt(m1_radicand), m1_sign);
    double const m2_z = b / params.v;
    return {m0, m1_z, m2_z};
}
} // namespace detail

/**
 * @brief First-order Ivantsov matched TPT SVF
 * @note Analog prototype: H_a(S) = (m0 * S + m1) / (1 + S), S = s / (2 * pi * f_c).
 *       m0 is the highpass mix coefficient and m1 is the lowpass mix coefficient.
 *       sigma is the decramping shape parameter.
 * @note Derivation: qwqdsp/notebooks/ivantsovy_1st_svf.ipynb
 */
class MatchedTPTSvf1 {
public:
    static constexpr float kDefaultSigma = 2.0f;

    void Reset() noexcept {
        state_ = 0.0f;
    }

    /**
     * @param wc digital angular frequency (rad/sample), range [0, pi]
     * @param prewarp true: match at wc; false: match at Nyquist
     */
    void SetCoeff(float wc, float m0, float m1, float sigma = kDefaultSigma, bool prewarp = false) noexcept {
        double const w = detail::MatchedTptSvfOmega(wc, sigma, prewarp);
        double const s = static_cast<double>(sigma);
        double const scale = std::hypot(w, s);
        double const g = std::numbers::pi_v<double> / scale;
        double const polarity = (m0 >= 0.0f) ? 1.0 : -1.0;
        double const m0_z = polarity
                          * std::hypot(w * static_cast<double>(m0), s * static_cast<double>(m1))
                          / scale;
        double const m1_z = static_cast<double>(m1);

        g_ = static_cast<float>(g);
        inv_one_plus_g_ = static_cast<float>(1.0 / (1.0 + g));
        mix_hp_ = static_cast<float>(m0_z);
        mix_lp_ = static_cast<float>(m1_z);
    }

    /**
     * @return [highpass, lowpass]
     */
    std::array<float, 2> TickMultiMode(float x) noexcept {
        float const hp = (x - state_) * inv_one_plus_g_;
        float const lp = state_ + g_ * hp;
        state_ = lp + g_ * hp;
        return {hp, lp};
    }

    float Tick(float x) noexcept {
        auto const [hp, lp] = TickMultiMode(x);
        return mix_hp_ * hp + mix_lp_ * lp;
    }
private:
    float g_{};
    float inv_one_plus_g_{1.0f};
    float mix_hp_{};
    float mix_lp_{};
    float state_{};
};

/**
 * @brief Second-order Ivantsov matched TPT SVF
 * @note Analog prototype: H_a(S) = (m0 + m1 * S + m2 * S^2) / (1 + 2 * zeta * S + S^2),
 *       S = s / (2 * pi * f_c), zeta = 1 / (2 * Q). m0 is the lowpass, m1 the bandpass
 *       and m2 the highpass mix coefficient. sigma is the decramping shape parameter.
 * @note Derivation: qwqdsp/notebooks/ivantsovy_2nd_svf.ipynb
 */
class MatchedTPTSvf2 {
public:
    static constexpr float kDefaultSigma = 2.0f;

    void Reset() noexcept {
        s1_ = 0.0f;
        s2_ = 0.0f;
    }

    /**
     * @param wc digital angular frequency (rad/sample), range [0, pi]
     * @param prewarp true: match at wc; false: match at Nyquist
     */
    void SetCoeff(float wc, float zeta, float m0, float m1, float m2, float sigma = kDefaultSigma,
                  bool prewarp = false) noexcept {
        auto const params = detail::DesignMatchedTptSvf2(wc, static_cast<double>(zeta), sigma, prewarp);
        auto const mix = detail::MatchedTptSvf2Mix(params, static_cast<double>(m0), static_cast<double>(m1),
                                                   static_cast<double>(m2));
        double const r2 = 2.0 * params.zeta_z;

        g_ = static_cast<float>(params.g);
        g1_ = static_cast<float>(r2 + params.g);
        d_ = static_cast<float>(1.0 / (1.0 + r2 * params.g + params.g * params.g));
        mix_lp_ = static_cast<float>(mix[0]);
        mix_bp_ = static_cast<float>(mix[1]);
        mix_hp_ = static_cast<float>(mix[2]);
    }

    void SetCoeffQ(float wc, float Q, float m0, float m1, float m2, float sigma = kDefaultSigma,
                   bool prewarp = false) noexcept {
        SetCoeff(wc, 1.0f / (2.0f * Q), m0, m1, m2, sigma, prewarp);
    }

    /**
     * @return [highpass, bandpass, lowpass]
     */
    std::array<float, 3> TickMultiMode(float x) noexcept {
        float const hp = (x - g1_ * s1_ - s2_) * d_;
        float const v1 = g_ * hp;
        float const bp = v1 + s1_;
        float const v2 = g_ * bp;
        float const lp = v2 + s2_;
        s1_ = bp + v1;
        s2_ = lp + v2;
        return {hp, bp, lp};
    }

    float Tick(float x) noexcept {
        auto const [hp, bp, lp] = TickMultiMode(x);
        return mix_hp_ * hp + mix_bp_ * bp + mix_lp_ * lp;
    }
private:
    float g_{};
    float g1_{};
    float d_{1.0f};
    float mix_hp_{};
    float mix_bp_{};
    float mix_lp_{};
    float s1_{};
    float s2_{};
};
} // namespace qwqdsp_filter
