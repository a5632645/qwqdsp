#pragma once

#include <algorithm>
#include <array>
#include <cmath>

#include "qwqdsp/filter/matched_svf_design.hpp"

#include "common.hpp"

namespace qwqdsp_filter {

class TransposeSallenKey {
public:
    void Reset() noexcept {
        s1_ = 0;
        s2_ = 0;
    }

    template <class Func>
    auto Tick(float x, Func&& func) noexcept {
        struct Output {
            float lp2;
            float bp2;
            float hp2;
        } output;

        float const G = (1 + g_);
        float u = x * G * G - G * k_ * s2_ + k_ * s1_;
        u /= (G * G - g_ * k_);
        u = func(u);
        float const lp1 = TickLpTPT(u, s1_, glp_);
        float const hp1 = u - lp1;
        float const raw_lp = TickLpTPT(lp1, s2_, glp_);
        float const raw_bp = lp1 - raw_lp;
        float const raw_hp = hp1 - raw_bp;
        output.lp2 = MixMatchedTptSvf2(mix_lp_, raw_lp, raw_bp, raw_hp);
        output.bp2 = MixMatchedTptSvf2(mix_bp_, raw_lp, raw_bp, raw_hp);
        output.hp2 = MixMatchedTptSvf2(mix_hp_, raw_lp, raw_bp, raw_hp);
        return output;
    }

    /**
     * @param w [0,pi]
     * @param k [0,2] => [实数极点,自震荡]
     */
    void Set(float w, float k) noexcept {
        auto const params = detail::DesignMatchedSvf2(w, 1.0 - 0.5 * static_cast<double>(k), 2.0f, true);
        auto const lp = detail::MatchedSvf2Mix(params, 1.0, 0.0, 0.0);
        auto const bp = detail::MatchedSvf2Mix(params, 0.0, 1.0, 0.0);
        auto const hp = detail::MatchedSvf2Mix(params, 0.0, 0.0, 1.0);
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

    float g_{};
    float glp_{};
    float k_{};
    float s1_{};
    float s2_{};
    std::array<float, 3> mix_lp_{};
    std::array<float, 3> mix_bp_{};
    std::array<float, 3> mix_hp_{};
};

class TransposeSallenKeyTrackingHp {
public:
    void Set(float lp_w, float hp_w, float k) noexcept {
        float const hp_g = std::tan(hp_w * 0.5f);
        auto const params = detail::DesignMatchedSvf2(lp_w, 1.0 - 0.5 * static_cast<double>(k), 2.0f, true);
        auto const lp = detail::MatchedSvf2Mix(params, 1.0, 0.0, 0.0);
        auto const bp = detail::MatchedSvf2Mix(params, 0.0, 1.0, 0.0);
        auto const hp = detail::MatchedSvf2Mix(params, 0.0, 0.0, 1.0);
        lp_coeff_ = static_cast<float>(params.g / (1.0 + params.g));
        hp_lp_coeff_ = hp_g / (1.0f + hp_g);
        // The LP-HP loop reaches zero phase at sqrt(g * hp_g), with magnitude g / (g + hp_g).
        double const critical_gain = 1.0 + hp_g / params.g;
        float const gain = static_cast<float>(critical_gain * (1.0 - params.zeta_z) / (1.0 + hp_g));
        // 保留代数环分母的余量，避免高 LP 截止频率和低 HP 截止频率下出现奇点。
        feedback_gain_ = gain / std::max(1.0f, gain * lp_coeff_ / 0.9f);
        inverse_ = 1.0f / (1.0f - feedback_gain_ * lp_coeff_);
        mix_lp_ = {static_cast<float>(lp[0]), static_cast<float>(lp[1]), static_cast<float>(lp[2])};
        mix_bp_ = {static_cast<float>(bp[0]), static_cast<float>(bp[1]), static_cast<float>(bp[2])};
        mix_hp_ = {static_cast<float>(hp[0]), static_cast<float>(hp[1]), static_cast<float>(hp[2])};
    }

    template <class Func>
    auto Tick(float x, Func&& func) noexcept {
        struct Output {
            float lp2;
            float bp2;
            float hp2;
        };

        // 反馈取自第一级 LP，经独立的一阶 HP 返回输入。
        float const lp1_offset = (1.0f - lp_coeff_) * lp1_state_;
        float const u = func((x + feedback_gain_ * (lp1_offset - hp_state_)) * inverse_);
        float const lp1 = TickLp(u, lp1_state_, lp_coeff_);
        TickLp(lp1, hp_state_, hp_lp_coeff_);
        float const raw_lp = TickLp(lp1, lp2_state_, lp_coeff_);
        float const raw_bp = lp1 - raw_lp;
        float const raw_hp = (u - lp1) - raw_bp;
        return Output{
            MixMatchedTptSvf2(mix_lp_, raw_lp, raw_bp, raw_hp),
            MixMatchedTptSvf2(mix_bp_, raw_lp, raw_bp, raw_hp),
            MixMatchedTptSvf2(mix_hp_, raw_lp, raw_bp, raw_hp),
        };
    }

private:
    static float TickLp(float x, float& state, float coeff) noexcept {
        float const delta = coeff * (x - state);
        float const y = state + delta;
        state = y + delta;
        return y;
    }

    float lp_coeff_{};
    float hp_lp_coeff_{};
    float feedback_gain_{};
    float inverse_{};
    float lp1_state_{};
    float lp2_state_{};
    float hp_state_{};
    std::array<float, 3> mix_lp_{};
    std::array<float, 3> mix_bp_{};
    std::array<float, 3> mix_hp_{};
};

} // namespace qwqdsp_filter
