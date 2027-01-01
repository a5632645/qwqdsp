#pragma once

#include <algorithm>
#include <array>
#include <cmath>

#include "qwqdsp/filter/matched_svf_design.hpp"

#include "common.hpp"

namespace qwqdsp_filter {

class NaiveCytomicSallenKey {
public:
    struct Output {
        float lp2;
        float bp2;
        float hp2;
    };

    void Set(float w, float k) noexcept {
        auto const params = detail::DesignMatchedSvf2(w, 1.0 - 0.5 * k, 2.0f, true);
        double const g = params.g;
        double const h = 1 + g;
        double const feedback = 2 * (1 - params.zeta_z);
        double const d = 1 / (h * h - g * feedback);
        a1_ = float(feedback * d);
        a2_ = float(h * d);
        a3_ = float(g * h * d);
        a4_ = float(1 / h);
        a5_ = float(g / h);
        feedback_ = float(feedback);

        auto mix = [&](double lp, double bp, double hp) {
            auto const m = detail::MatchedSvf2Mix(params, lp, bp, hp);
            return std::array<float, 3>{float(m[0]), float(m[1]), float(m[2])};
        };
        mix_lp_ = mix(1, 0, 0);
        mix_bp_ = mix(0, 1, 0);
        mix_hp_ = mix(0, 0, 1);
    }

    template <class Func>
    Output Tick(float x, Func&& func) noexcept {
        // Predict the feedback node with Cytomic's linear zero-delay solve.
        float const linear_v1 = a1_ * s2_ + a2_ * s1_ + a3_ * x;
        float const linear_v2 = a4_ * s2_ + a5_ * linear_v1;

        // Saturate the return signal once, then recompute both nodes.
        float const feedback = feedback_ * func(linear_v2);
        float const v1 = a4_ * (s1_ + feedback) + a5_ * x;
        float const v2 = a4_ * s2_ + a5_ * v1;
        s1_ = 2 * (v1 - feedback) - s1_;
        s2_ = 2 * v2 - s2_;

        float const bp = v1 - v2;
        float const hp = x - v2 - (2 - feedback_) * bp;
        return {MixMatchedTptSvf2(mix_lp_, v2, bp, hp),
                MixMatchedTptSvf2(mix_bp_, v2, bp, hp),
                MixMatchedTptSvf2(mix_hp_, v2, bp, hp)};
    }

private:
    float a1_{};
    float a2_{};
    float a3_{};
    float a4_{};
    float a5_{};
    float feedback_{};
    float s1_{};
    float s2_{};
    std::array<float, 3> mix_lp_{};
    std::array<float, 3> mix_bp_{};
    std::array<float, 3> mix_hp_{};
};

class CytomicSallenKeyTrackingHp {
public:
    void Set(float lp_w, float hp_w, float k) noexcept {
        auto const params = detail::DesignMatchedSvf2(lp_w, 1.0 - 0.5 * k, 2.0f, true);
        double const g = params.g;
        double const hp_g = std::tan(0.5 * hp_w);
        lp_gain_ = float(g / (1 + g));
        hp_gain_ = float(hp_g / (1 + hp_g));

        // Normalize at the LP-HP loop's zero-phase frequency and bound direct feedthrough.
        double const critical = 1 + hp_g / g;
        double const gain = critical * (1 - params.zeta_z) / (1 + hp_g);
        feedback_ = float(gain / std::max(1.0, gain * lp_gain_ / 0.9));
        // feedback_ includes the HP feedthrough factor 1 / (1 + hp_g).
        damping_ = float(2 - feedback_ * (1 + hp_g));
        correction_ = float(1 - hp_g / g);
        inverse_ = 1 / (1 - feedback_ * lp_gain_);

        auto mix = [&](double lp, double bp, double hp) {
            auto const m = detail::MatchedSvf2Mix(params, lp, bp, hp);
            return std::array<float, 3>{float(m[0]), float(m[1]), float(m[2])};
        };
        mix_lp_ = mix(1, 0, 0);
        mix_bp_ = mix(0, 1, 0);
        mix_hp_ = mix(0, 0, 1);
    }

    template <class Func>
    NaiveCytomicSallenKey::Output Tick(float x, Func&& func) noexcept {
        // Split the first SK node into LP(x) and a separately tuned HP return.
        float const input_lp = TickLp(x, s1_, lp_gain_);
        float const offset = (1 - lp_gain_) * s2_;
        float const predicted = (offset + lp_gain_ * (input_lp - feedback_ * hp_state_)) * inverse_;

        enum class Placement {
            BeforeHp, // Before HP1, sounds like SK.
            AfterHp,  // After HP1, sounds like Scream.
            AfterSum  // After LP1 + HP1, sounds like TSK.
        };
        static constexpr auto kPlacement = Placement::BeforeHp;

        float feedback;
        float v1;
        float hp_input;
        if constexpr (kPlacement == Placement::BeforeHp) {
            // HP1 must use the same saturated sample for its output and history.
            hp_input = func(predicted);
            feedback = feedback_ * (hp_input - hp_state_);
            v1 = input_lp + feedback;
        }
        else if constexpr (kPlacement == Placement::AfterHp) {
            feedback = func(feedback_ * (predicted - hp_state_));
            v1 = input_lp + feedback;
        }
        else {
            feedback = feedback_ * (predicted - hp_state_);
            v1 = func(input_lp + feedback);
        }

        float const v2 = TickLp(v1, s2_, lp_gain_);
        if constexpr (kPlacement != Placement::BeforeHp) {
            // The unsaturated LP2 output drives HP1 in both remaining topologies.
            hp_input = v2;
        }
        TickLp(hp_input, hp_state_, hp_gain_);
        float const bp = v1 - v2;
        // For fixed linear coefficients HP(v1) = bp + (1 - hp_g/g) * HP(v2).
        // Reuse the saturated return as an approximation when driven.
        float const hp = x - v2 - damping_ * bp + correction_ * feedback;
        return {MixMatchedTptSvf2(mix_lp_, v2, bp, hp),
                MixMatchedTptSvf2(mix_bp_, v2, bp, hp),
                MixMatchedTptSvf2(mix_hp_, v2, bp, hp)};
    }

private:
    static float TickLp(float x, float& state, float gain) noexcept {
        float const delta = gain * (x - state);
        float const y = state + delta;
        state = y + delta;
        return y;
    }

    float lp_gain_{};
    float hp_gain_{};
    float feedback_{};
    float inverse_{};
    float damping_{};
    float correction_{};
    float s1_{};
    float s2_{};
    float hp_state_{};
    std::array<float, 3> mix_lp_{};
    std::array<float, 3> mix_bp_{};
    std::array<float, 3> mix_hp_{};
};

} // namespace qwqdsp_filter
