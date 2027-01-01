#pragma once

#include <array>

#include "qwqdsp/filter/matched_svf_design.hpp"

#include "common.hpp"

namespace qwqdsp_filter {

class NonlinearCytomicSvf {
public:
    void Reset() noexcept {
        s1_ = 0;
        s2_ = 0;
    }

    void SetCoeffSVF(float w, float r2) noexcept {
        auto const params = detail::DesignMatchedSvf2(w, 0.5 * r2, 2.0f, true);
        double const g = params.g;
        double const damping = 2 * params.zeta_z;
        double const a1 = 1 / (1 + g * (g + damping));
        a1_ = float(a1);
        a2_ = float(g * a1);
        g_ = float(g);

        // Fold HP = x - damping * v1 - v2 into each Cytomic output mix.
        auto mix = [&](double lp, double bp, double hp) {
            auto const m = detail::MatchedSvf2Mix(params, lp, bp, hp);
            return std::array<float, 3>{float(m[2]), float(m[1] - damping * m[2]), float(m[0] - m[2])};
        };
        mix_hp_ = mix(0, 0, 1);
        mix_bp_ = mix(0, 1, 0);
        mix_lp_ = mix(1, 0, 0);
    }

    template <class Func>
    std::array<float, 3> TickMultiMode(float x, Func&& func) noexcept {
        float const v3 = x - s2_;
        float const v1 = func(a1_ * s1_ + a2_ * v3);
        // Use the saturated bandpass in the second integrator.
        float const v2 = s2_ + g_ * v1;
        s1_ = 2 * v1 - s1_;
        s2_ = 2 * v2 - s2_;
        auto mix = [&](std::array<float, 3> const& m) {
            return m[0] * x + m[1] * v1 + m[2] * v2;
        };
        return {mix(mix_hp_), mix(mix_bp_), mix(mix_lp_)};
    }

private:
    float a1_{};
    float a2_{};
    float g_{};
    float s1_{};
    float s2_{};
    std::array<float, 3> mix_hp_{};
    std::array<float, 3> mix_bp_{};
    std::array<float, 3> mix_lp_{};
};

} // namespace qwqdsp_filter
