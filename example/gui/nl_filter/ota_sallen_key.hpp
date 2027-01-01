#pragma once

#include <algorithm>
#include <array>
#include <cmath>

#include "qwqdsp/filter/matched_svf_design.hpp"

#include "common.hpp"

namespace qwqdsp_filter {

class OtaSallenKey {
public:
    struct Output {
        float lp2;
        float bp2;
        float hp2;
    };

    void Reset() noexcept {
        s1_ = 0;
        s2_ = 0;
    }

    Output Tick(float x) noexcept {
        auto const [y1, y2] = Solve(x);
        float const v = y1 - y2;
        float const u = x + k_ * v;
        float const raw_lp = y2;
        float const raw_bp = v;
        float const raw_hp = (u - y1) - raw_bp;
        s1_ = 2.0f * y1 - s1_;
        s2_ = 2.0f * y2 - s2_;
        return Output{
            MixMatchedTptSvf2(mix_lp_, raw_lp, raw_bp, raw_hp),
            MixMatchedTptSvf2(mix_bp_, raw_lp, raw_bp, raw_hp),
            MixMatchedTptSvf2(mix_hp_, raw_lp, raw_bp, raw_hp),
        };
    }

    /**
     * @param w [0,pi]
     * @param k [0,2]
     */
    void Set(float w, float k) noexcept {
        auto const params = detail::DesignMatchedSvf2(w, 1.0 - 0.5 * static_cast<double>(k), 2.0f, true);
        auto const lp = detail::MatchedSvf2Mix(params, 1.0, 0.0, 0.0);
        auto const bp = detail::MatchedSvf2Mix(params, 0.0, 1.0, 0.0);
        auto const hp = detail::MatchedSvf2Mix(params, 0.0, 0.0, 1.0);
        g_ = static_cast<float>(params.g);
        k_ = static_cast<float>(2.0 * (1.0 - params.zeta_z));
        inv_det_ = 1.0f / (1.0f + g_ * (2.0f - k_ + g_));
        mix_lp_ = {static_cast<float>(lp[0]), static_cast<float>(lp[1]), static_cast<float>(lp[2])};
        mix_bp_ = {static_cast<float>(bp[0]), static_cast<float>(bp[1]), static_cast<float>(bp[2])};
        mix_hp_ = {static_cast<float>(hp[0]), static_cast<float>(hp[1]), static_cast<float>(hp[2])};
    }

private:
    std::array<float, 2> Solve(float x) const noexcept {
        float const delta = s1_ - s2_;
        float const input = x - s2_;
        float const v = (delta + g_ * input) * inv_det_;

        // The two OTA evaluations are independent in the coupled Newton step.
        // Skip this shortcut when the reduced equation may have multiple roots.
        if (g_ * (k_ - 1.0f) < 1.0f) {
            float y2 = s2_ + g_ * v;
            float y1 = y2 + v;
            for (int i = 0; i < 4; ++i) {
                float const v2 = y1 - y2;
                float const v1 = x - y1 + k_ * v2;
                float const r1 = 1.0f / std::sqrt(1.0f + v1 * v1);
                float const r2 = 1.0f / std::sqrt(1.0f + v2 * v2);
                float const f1 = y1 - s1_ - g_ * (v1 * r1);
                float const f2 = y2 - s2_ - g_ * (v2 * r2);
                float const tol = 1e-7f * (1.0f + std::abs(v2));
                if (std::abs(f1) <= tol && std::abs(f2) <= tol) {
                    return {y1, y2};
                }

                float const a = g_ * r2 * r2 * r2;
                float const b = g_ * r1 * r1 * r1;
                float const inv = 1.0f / (1.0f + a + b * (1.0f + a - k_));
                float const dy1 = ((1.0f + a) * f1 - k_ * b * f2) * inv;
                float const dy2 = (a * f1 + (1.0f + (1.0f - k_) * b) * f2) * inv;
                y1 -= dy1;
                y2 -= dy2;

                // Newton cancels the linear residual. Since |sat''| < 1, the
                // remaining error is at most g * delta_v^2 / 2 in exact arithmetic.
                float const dv = dy1 - dy2;
                float const du = k_ * dv - dy1;
                if (g_ * std::max(du * du, dv * dv) < 2e-7f) {
                    return {y1, y2};
                }
            }
        }
        return SolveBracketed(input, delta, v);
    }

    std::array<float, 2> SolveBracketed(float input, float delta, float v) const noexcept {
        // Allow eight Newton steps, then guarantee interval reduction by bisection.
        // Eliminate both stage outputs using v = y1 - y2 and y2 = s2 + g * sat(v).
        float lo = delta - 2.0f * g_;
        float hi = delta + 2.0f * g_;
        v = std::clamp(v, lo, hi);
        float t2;
        for (int i = 0; ; ++i) {
            float const r2 = 1.0f / std::sqrt(1.0f + v * v);
            t2 = g_ * (v * r2);
            float const v1 = input + (k_ - 1.0f) * v - t2;
            float const r1 = 1.0f / std::sqrt(1.0f + v1 * v1);
            float const f = (v - delta) + t2 - g_ * (v1 * r1);
            if (std::abs(f) <= 1e-7f * (1.0f + std::abs(v)) || i == 32) {
                break;
            }

            // sat'(v) = (1 + v^2)^(-3/2). Reuse both reciprocal square roots.
            float const a = g_ * r2 * r2 * r2;
            float const b = g_ * r1 * r1 * r1;
            float const df = 1.0f + a + b * (1.0f + a - k_);
            if (f > 0.0f) {
                hi = v;
            }
            else {
                lo = v;
            }
            float next = i < 8 && std::abs(df) > 1e-9f ? v - f / df : 0.5f * (lo + hi);
            if (next == v) {
                break;
            }
            if (!(next > lo && next < hi)) {
                next = 0.5f * (lo + hi);
            }
            v = next;
        }

        float const y2 = s2_ + t2;
        return {y2 + v, y2};
    }

    float inv_det_{1.0f};
    float g_{};
    float k_{};
    float s1_{};
    float s2_{};
    std::array<float, 3> mix_lp_{};
    std::array<float, 3> mix_bp_{};
    std::array<float, 3> mix_hp_{};
};

} // namespace qwqdsp_filter
