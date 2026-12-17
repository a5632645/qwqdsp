#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace qwqdsp_filter {
namespace detail {
/**
 * @brief Maps digital angular frequency to the matched omega-domain variable
 * @param wc digital angular frequency (rad/sample)
 * @param sigma shape parameter
 * @param prewarp true: match the reference frequency f_c; false: match Nyquist
 * @return matched omega-domain variable
 */
inline double MatchedTptSvfOmega(float wc, float sigma, bool prewarp) noexcept {
    double const w = 2.0 * std::numbers::pi_v<double> / static_cast<double>(wc);
    if (!prewarp || !(wc <= std::numbers::pi_v<float>)) {
        return w;
    }
    double const s = static_cast<double>(sigma);
    double const cot = std::numbers::pi_v<double> / std::tan(static_cast<double>(wc) / 2.0);
    return std::hypot(s, cot);
}
} // namespace detail

/**
 * @brief First-order Ivantsov matched TPT SVF
 * @note Analog prototype: H_a(S) = (m0 * S + m1) / (1 + S), S = s / (2 * pi * f_c).
 *       m0 is the highpass mix coefficient and m1 is the lowpass mix coefficient.
 * @note Derivation: qwqdsp/notebooks/ivantsovy_1st_svf.ipynb
 */
class MatchedTPTSvf1 {
public:
    static constexpr float kDefaultSigma = 2.0f;

    /**
     * @brief Reset the filter state
     */
    void Reset() noexcept {
        state_ = 0.0f;
    }

    /**
     * @brief Set the matched SVF coefficients
     * @param wc digital angular frequency (rad/sample), range [0, pi]
     * @param m0 analog prototype highpass mix coefficient
     * @param m1 analog prototype lowpass mix coefficient
     * @param sigma shape parameter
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
     * @brief Process one sample and return all raw SVF modes
     * @param x input sample
     * @return [highpass, lowpass]
     */
    std::array<float, 2> TickMultiMode(float x) noexcept {
        float const hp = (x - state_) * inv_one_plus_g_;
        float const lp = state_ + g_ * hp;
        state_ = lp + g_ * hp;
        return {hp, lp};
    }

    /**
     * @brief Process one sample and return the matched mixture
     * @param x input sample
     * @return mixture of the highpass and lowpass outputs
     */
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
 *       S = s / (2 * pi * f_c). m0 is the lowpass, m1 the bandpass and m2 the highpass mix coefficient.
 * @note Derivation: qwqdsp/notebooks/ivantsovy_2nd_svf.ipynb
 */
class MatchedTPTSvf2 {
public:
    static constexpr float kDefaultSigma = 2.0f;

    /**
     * @brief Reset the filter state
     */
    void Reset() noexcept {
        s1_ = 0.0f;
        s2_ = 0.0f;
    }

    /**
     * @brief Set the matched SVF coefficients
     * @param wc digital angular frequency (rad/sample), range [0, pi]
     * @param zeta damping ratio, zeta = 1 / (2 * Q)
     * @param m0 analog prototype lowpass mix coefficient
     * @param m1 analog prototype bandpass mix coefficient
     * @param m2 analog prototype highpass mix coefficient
     * @param sigma shape parameter
     * @param prewarp true: match at wc; false: match at Nyquist
     */
    void SetCoeff(float wc, float zeta, float m0, float m1, float m2, float sigma = kDefaultSigma,
                  bool prewarp = false) noexcept {
        double const w = detail::MatchedTptSvfOmega(wc, sigma, prewarp);
        double const s = static_cast<double>(sigma);
        double const s2 = s * s;
        double const w2 = w * w;
        double const z = static_cast<double>(zeta);

        double const v = std::hypot(w2 - s2, 2.0 * z * w * s);
        double const kappa = w2 * (2.0 * z * z - 1.0) + s2;
        double const g = std::numbers::pi_v<double> / std::sqrt(v);
        double const r2 = 2.0 * std::sqrt(std::max(0.0, (v + kappa) / (2.0 * v)));

        double const mo = static_cast<double>(m0);
        double const mi = static_cast<double>(m1);
        double const m2d = static_cast<double>(m2);
        double const c = mo * s2 - m2d * w2;
        double const m = w * mi;
        double const b_sign = (mo != 0.0) ? mo : m2d;
        double const b = std::copysign(std::hypot(c, s * m), b_sign);
        double const m1_radicand = std::max(0.0, (m * m + 2.0 * mo * (c + b)) / v);
        double const m1_sign = (mi != 0.0) ? mi : mo;
        double const m1_z = std::copysign(std::sqrt(m1_radicand), m1_sign);
        double const m2_z = b / v;

        g_ = static_cast<float>(g);
        g1_ = static_cast<float>(r2 + g);
        d_ = static_cast<float>(1.0 / (1.0 + r2 * g + g * g));
        mix_lp_ = static_cast<float>(mo);
        mix_bp_ = static_cast<float>(m1_z);
        mix_hp_ = static_cast<float>(m2_z);
    }

    /**
     * @brief Set the matched SVF coefficients using Q instead of zeta
     * @param wc digital angular frequency (rad/sample), range [0, pi]
     * @param Q quality factor, zeta = 1 / (2 * Q)
     * @param m0 analog prototype lowpass mix coefficient
     * @param m1 analog prototype bandpass mix coefficient
     * @param m2 analog prototype highpass mix coefficient
     * @param sigma shape parameter
     * @param prewarp true: match at wc; false: match at Nyquist
     */
    void SetCoeffQ(float wc, float Q, float m0, float m1, float m2, float sigma = kDefaultSigma,
                   bool prewarp = false) noexcept {
        SetCoeff(wc, 1.0f / (2.0f * Q), m0, m1, m2, sigma, prewarp);
    }

    /**
     * @brief Process one sample and return all raw SVF modes
     * @param x input sample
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

    /**
     * @brief Process one sample and return the matched mixture
     * @param x input sample
     * @return mixture of the highpass, bandpass and lowpass outputs
     */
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
