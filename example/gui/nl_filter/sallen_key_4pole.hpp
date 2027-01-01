#pragma once

#include <array>
#include <cmath>

#include "common.hpp"

namespace qwqdsp_filter {

class TransposeSallenKey4Pole {
public:
    void Set(float w, float zeta) noexcept {
        double const g = std::tan(static_cast<double>(w) * 0.5);
        double const t = std::sqrt(1.0 + zeta);
        bp_gain_ = 4.0 - 2.0 * t;
        hp_gain_ = -2.0 * (t - 1.0) * (t - 1.0);
        coeff_ = g / (1.0 + g);

        double const direct = coeff_ * (1.0 - coeff_);
        inverse_ = 1.0 / (1.0 - bp_gain_ * direct - hp_gain_ * direct * direct);
    }

    template <class Func>
    detail::SallenKey4PoleOutput Tick(float x, Func&& func) noexcept {
        double const lp1_offset = detail::TptLp(0.0, state_[0], coeff_);
        double const lp2_offset = detail::TptLp(lp1_offset, state_[1], coeff_);
        double const lp3_offset = detail::TptLp(lp2_offset, state_[2], coeff_);
        double const lp4_offset = detail::TptLp(lp3_offset, state_[3], coeff_);
        double const bp_offset = lp1_offset - lp2_offset;
        double const hp_offset = (lp2_offset - lp3_offset) - (lp3_offset - lp4_offset);
        double const feedback = bp_gain_ * bp_offset + hp_gain_ * hp_offset;
        double const u = func(static_cast<float>((x + feedback) * inverse_));

        double const lp1 = detail::TickTptLp(u, state_[0], coeff_);
        double const lp2 = detail::TickTptLp(lp1, state_[1], coeff_);
        double const lp3 = detail::TickTptLp(lp2, state_[2], coeff_);
        double const lp4 = detail::TickTptLp(lp3, state_[3], coeff_);
        double const bp4 = (lp2 - lp3) - (lp3 - lp4);
        double const hp4 = (u - lp1) - 3.0 * (lp1 - lp2) + (3.0 * (lp2 - lp3) - (lp3 - lp4));
        return {static_cast<float>(lp4), static_cast<float>(bp4), static_cast<float>(hp4)};
    }

private:
    std::array<double, 4> state_{};
    double bp_gain_{};
    double hp_gain_{};
    double coeff_{};
    double inverse_{};
};

class TransposeSallenKey4PoleTrackingHp {
public:
    void Set(float lp_w, float hp_w, float zeta) noexcept {
        double const lp_g = std::tan(static_cast<double>(lp_w) * 0.5);
        double const hp_g = std::tan(static_cast<double>(hp_w) * 0.5);
        double const hp_ratio = hp_g / lp_g;
        double const t = std::sqrt(1.0 + zeta);
        // Restore the equal-cutoff peak of 1/2 for each LP-HP pair in the feedback paths.
        double const normalization = 0.5 * (1.0 + hp_ratio);
        bp_gain_ = (4.0 - 2.0 * t) * normalization;
        hp_gain_ = -2.0 * (t - 1.0) * (t - 1.0) * normalization * normalization;
        lp_coeff_ = lp_g / (1.0 + lp_g);
        hp_coeff_ = hp_g / (1.0 + hp_g);

        // HP1(LP1(u)) and HP2(LP2(u)) both have direct feedthrough; solve the ZDF loop explicitly.
        double const direct = lp_coeff_ * (1.0 - hp_coeff_);
        inverse_ = 1.0 / (1.0 - bp_gain_ * direct - hp_gain_ * direct * direct);

        hp_mix_ = 1.0 + 2.0 * hp_ratio;
        hp_ratio_squared_ = hp_ratio * hp_ratio;
    }

    template <class Func>
    detail::SallenKey4PoleOutput Tick(float x, Func&& func) noexcept {
        double const lp1_offset = detail::TptLp(0.0, lp_state_[0], lp_coeff_);
        double const lp2_offset = detail::TptLp(lp1_offset, lp_state_[1], lp_coeff_);
        double const hp_lp1_offset = detail::TptLp(lp2_offset, hp_state_[0], hp_coeff_);
        double const hp_lp2_offset = detail::TptLp(hp_lp1_offset, hp_state_[1], hp_coeff_);
        double const bp_hp_lp_offset = detail::TptLp(lp1_offset, bp_state_, hp_coeff_);
        double const bp_offset = lp1_offset - bp_hp_lp_offset;
        double const hp_offset = (lp2_offset - hp_lp1_offset) - (hp_lp1_offset - hp_lp2_offset);
        double const feedback = bp_gain_ * bp_offset + hp_gain_ * hp_offset;
        double const u = func(static_cast<float>((x + feedback) * inverse_));
        double const lp1 = detail::TickTptLp(u, lp_state_[0], lp_coeff_);
        detail::TickTptLp(lp1, bp_state_, hp_coeff_);
        double const lp2 = detail::TickTptLp(lp1, lp_state_[1], lp_coeff_);
        double const hp_branch_lp1 = detail::TickTptLp(lp2, hp_state_[0], hp_coeff_);
        double const hp_branch_lp2 = detail::TickTptLp(hp_branch_lp1, hp_state_[1], hp_coeff_);
        double const lp3 = detail::TickTptLp(lp2, lp_state_[2], lp_coeff_);
        double const lp4 = detail::TickTptLp(lp3, lp_state_[3], lp_coeff_);

        double const bp4 = (lp2 - lp3) - (lp3 - lp4);
        // 使用反馈支路的状态合成 HP4，对应模拟分子 p⁴。
        double const hp4 = (u - lp1) - hp_mix_ * (lp1 - lp2)
                         + hp_ratio_squared_ * (3.0 * (lp2 - hp_branch_lp1)
                                              - (hp_branch_lp1 - hp_branch_lp2));
        return {static_cast<float>(lp4), static_cast<float>(bp4), static_cast<float>(hp4)};
    }

private:
    std::array<double, 4> lp_state_{};
    double bp_state_{};
    std::array<double, 2> hp_state_{};
    double bp_gain_{};
    double hp_gain_{};
    double hp_mix_{};
    double hp_ratio_squared_{};
    double lp_coeff_{};
    double hp_coeff_{};
    double inverse_{};
};

} // namespace qwqdsp_filter
