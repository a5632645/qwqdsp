#pragma once

#include <cmath>
#include <numbers>

namespace qwqdsp_filter {

/**
 * NI Massive "Scream": 低通滤波器 + 内部饱和反馈.
 * 反馈路径把低通输出放大后送进一个高通, 饱和后再与输入相加, 形成强烈的谐波和共振峰.
 * 参考开源复刻 https://github.com/Cure-Audio/Scream
 *  - 低通固定 Q = 1/sqrt(2)
 *  - 高通 Q 随 resonance 从 1/sqrt(2) 变到 sqrt(2)
 *  - 反馈增益随 resonance 从 -12dB 变到 +12dB
 */
class Scream {
public:
    void Reset() noexcept {
        lp_ic1_ = 0;
        lp_ic2_ = 0;
        hp_ic1_ = 0;
        hp_ic2_ = 0;
        feedback_ = 0;
    }

    /**
     * @param lp_w 低通截止频率, [0, pi]
     * @param hp_w 反馈路径高通截止频率, [0, pi]
     * @param res  [0,1]
     */
    void Set(float lp_w, float hp_w, float res) noexcept {
        constexpr float kSqrt2 = std::numbers::sqrt2_v<float>;
        float const lp_q = kSqrt2 * 0.5f;
        float const hp_q = lp_q + res * (kSqrt2 - lp_q);
        float const lp_k = 1.0f / lp_q;
        float const hp_k = 1.0f / hp_q;

        float const lp_g = std::tan(lp_w * 0.5f);
        float const hp_g = std::tan(hp_w * 0.5f);

        lp_a1_ = 1.0f / (1.0f + lp_g * (lp_g + lp_k));
        lp_a2_ = lp_g * lp_a1_;
        lp_a3_ = lp_g * lp_a2_;

        hp_a1_ = 1.0f / (1.0f + hp_g * (hp_g + hp_k));
        hp_a2_ = hp_g * hp_a1_;
        hp_a3_ = hp_g * hp_a2_;
        hp_k_ = hp_k;

        feedback_gain_ = std::pow(10.0f, (res * 24.0f - 12.0f) / 20.0f);
    }

    float Tick(float x) noexcept {
        // 前馈: 输入 + 反馈, 饱和后过低通
        float const u = std::tanh(x + feedback_);
        float const y = ProcessLp(u);

        // 反馈: 低通输出放大 -> 高通 -> 饱和
        feedback_ = std::tanh(ProcessHp(y * feedback_gain_));
        return y;
    }

private:
    float ProcessLp(float x) noexcept {
        float const v3 = x - lp_ic2_;
        float const v1 = lp_a1_ * lp_ic1_ + lp_a2_ * v3;
        float const v2 = lp_ic2_ + lp_a2_ * lp_ic1_ + lp_a3_ * v3;
        lp_ic1_ = 2.0f * v1 - lp_ic1_;
        lp_ic2_ = 2.0f * v2 - lp_ic2_;
        return v2;
    }

    float ProcessHp(float x) noexcept {
        float const v3 = x - hp_ic2_;
        float const v1 = hp_a1_ * hp_ic1_ + hp_a2_ * v3;
        float const v2 = hp_ic2_ + hp_a2_ * hp_ic1_ + hp_a3_ * v3;
        hp_ic1_ = 2.0f * v1 - hp_ic1_;
        hp_ic2_ = 2.0f * v2 - hp_ic2_;
        return x - hp_k_ * v1 - v2;
    }

    float lp_a1_{};
    float lp_a2_{};
    float lp_a3_{};
    float hp_a1_{};
    float hp_a2_{};
    float hp_a3_{};
    float hp_k_{};
    float lp_ic1_{};
    float lp_ic2_{};
    float hp_ic1_{};
    float hp_ic2_{};
    float feedback_{};
    float feedback_gain_{};
};

} // namespace qwqdsp_filter
