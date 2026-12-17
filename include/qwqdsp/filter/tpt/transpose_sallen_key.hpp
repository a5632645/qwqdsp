#pragma once
#include "matched_tpt_svf.hpp"
#include <array>
#include <cmath>

namespace qwqdsp_filter {
/**
 * @brief Transpose Sallen-Key filter with Ivantsov matched coefficients
 * @note Analog prototype: H_a(S) = (m0 + m1 * S + m2 * S^2) / (1 + 2 * zeta * S + S^2)
 *       with S = s / (2 * pi * f_c). The outputs lp2, bp2 and hp2 are the matched
 *       lowpass, bandpass (peak gain Q) and highpass modes. sigma is the decramping
 *       shape parameter.
 * @note Derivation: qwqdsp/notebooks/ivantsovy_2nd_svf.ipynb
 */
class TransposeSallenKey {
public:
    static constexpr float kDefaultSigma = 2.0f;

    void Reset() noexcept {
        s1_ = 0;
        s2_ = 0;
    }

    auto Tick(float x) noexcept {
        struct Output {
            float lp2;
            float bp2;
            float hp2;
        } output;

        float const G = (1 + g_);
        float u = x * G * G - G * k_ * s2_ + k_ * s1_;
        u /= (G * G - g_ * k_);
        float const lp1 = TickLpTPT(u, s1_, glp_);
        float const hp1 = u - lp1;
        float const raw_lp = TickLpTPT(lp1, s2_, glp_);
        float const raw_bp = lp1 - raw_lp;
        float const raw_hp = hp1 - raw_bp;

        output.lp2 = Mix(mix_lp_, raw_lp, raw_bp, raw_hp);
        output.bp2 = Mix(mix_bp_, raw_lp, raw_bp, raw_hp);
        output.hp2 = Mix(mix_hp_, raw_lp, raw_bp, raw_hp);
        return output;
    }

    /**
     * @param w digital angular frequency (rad/sample), range [0, pi]
     * @param k analog prototype feedback, [0, 2] maps to [real poles, self-oscillation]
     * @param prewarp true: match at w; false: match at Nyquist
     */
    void Set(float w, float k, float sigma = kDefaultSigma, bool prewarp = true) noexcept {
        double const zeta = 1.0 - 0.5 * static_cast<double>(k);
        auto const params = detail::DesignMatchedTptSvf2(w, zeta, sigma, prewarp);
        auto const lp = detail::MatchedTptSvf2Mix(params, 1.0, 0.0, 0.0);
        auto const bp = detail::MatchedTptSvf2Mix(params, 0.0, 1.0, 0.0);
        auto const hp = detail::MatchedTptSvf2Mix(params, 0.0, 0.0, 1.0);

        g_ = static_cast<float>(params.g);
        glp_ = static_cast<float>(params.g / (1.0 + params.g));
        k_ = static_cast<float>(2.0 * (1.0 - params.zeta_z));
        mix_lp_ = {static_cast<float>(lp[0]), static_cast<float>(lp[1]), static_cast<float>(lp[2])};
        mix_bp_ = {static_cast<float>(bp[0]), static_cast<float>(bp[1]), static_cast<float>(bp[2])};
        mix_hp_ = {static_cast<float>(hp[0]), static_cast<float>(hp[1]), static_cast<float>(hp[2])};
    }
private:
    static float TickLpTPT(float x, float& s, float geps) noexcept {
        float const delta = geps * (x - s);
        s += delta;
        float const y = s;
        s += delta;
        return y;
    }

    static float Mix(std::array<float, 3> const& mix, float lp, float bp, float hp) noexcept {
        return mix[0] * lp + mix[1] * bp + mix[2] * hp;
    }

    float g_{};
    float glp_{};
    float k_{};
    float s1_{};
    float s2_{};
    std::array<float, 3> mix_lp_{};
    std::array<float, 3> mix_bp_{};
    std::array<float, 3> mix_hp_{};
};
} // namespace qwqdsp_filter
