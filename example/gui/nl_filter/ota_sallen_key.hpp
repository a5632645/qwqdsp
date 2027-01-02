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

    void SetAsymmetry(float amount, float drive = 0.5f) noexcept {
        double const threshold = kThreshold * std::exp2(4.0 * (0.5 - std::clamp(drive, 0.0f, 1.0f)));
        double const ratio = std::exp2(double(std::clamp(amount, -1.0f, 1.0f)));
        positive_threshold_ = float(threshold / ratio);
        negative_threshold_ = float(threshold * ratio);
    }

    Output Tick(float x) noexcept {
        auto const [y1, y2] = Solve(x);
        float const v = y1 - y2;
        auto const feedback = Feedback(y2);
        float const raw_lp = y2;
        float const raw_bp = v;
        // Differentiate the LP feedback through its local slope for the HP tap.
        float const raw_hp = (x - y1) + (feedback.slope - 1.0f) * raw_bp;
        // The first capacitor stores the voltage across it, excluding feedback.
        s1_ = 2.0f * (y1 - feedback.value) - s1_;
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
    struct ClippedFeedback {
        float value;
        float slope;
    };

    ClippedFeedback Feedback(float lp) const noexcept {
        float const v = k_ * lp;
        float const z = v / (v >= 0.0f ? positive_threshold_ : negative_threshold_);
        float const z2 = z * z;
        float const inv = 1.0f / (1.0f + z2 * z2);
        float const r = std::sqrt(std::sqrt(inv));
        // The derivative with respect to LP includes the feedback gain.
        return {v * r, k_ * r * inv};
    }

    std::array<float, 2> Solve(float x) const noexcept {
        float const delta = s1_ - s2_;
        float const input = x - s2_;
        // Eliminate y1 and y2 using v = y1 - y2 and y2 = s2 + g * sat(v).
        // The diode network drives the lower terminal of the first capacitor.
        float const center = delta + Feedback(s2_).value;
        float v = (center + g_ * input) * inv_det_;

        // Each OTA contributes at most g and the feedback slope is bounded by k.
        float const radius = (2.0f + std::abs(k_)) * g_;
        float lo = center - radius;
        float hi = center + radius;
        v = std::clamp(v, lo, hi);
        float t2;
        for (int i = 0; ; ++i) {
            float const r2 = 1.0f / std::sqrt(1.0f + v * v);
            t2 = g_ * (v * r2);
            auto const [feedback, slope] = Feedback(s2_ + t2);
            float const v1 = input - v - t2;
            float const r1 = 1.0f / std::sqrt(1.0f + v1 * v1);
            float const f = (v - delta) + t2 - feedback - g_ * (v1 * r1);
            if (std::abs(f) <= 1e-7f * (1.0f + std::abs(v)) || i == 32) {
                break;
            }

            // sat'(v) = (1 + v^2)^(-3/2). Reuse both reciprocal square roots.
            float const a = g_ * r2 * r2 * r2;
            float const b = g_ * r1 * r1 * r1;
            float const df = 1.0f + a * (1.0f - slope) + b * (1.0f + a);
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

    static constexpr float kThreshold = 0.28402629f;
    float positive_threshold_{kThreshold};
    float negative_threshold_{kThreshold};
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
