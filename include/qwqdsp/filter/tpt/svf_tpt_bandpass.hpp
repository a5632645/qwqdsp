#pragma once
#include <cmath>
#include <complex>

namespace qwqdsp_filter {
/// @brief 二阶低通 SVF 的积分器替换为带通积分器后的 TPT 带通滤波器
/// @note 低通原型为 a*s^2 + b*s + c，极点共轭成对，零点必须位于虚轴上
class SvfTPTBandpass {
public:
    /// @param[in] pole 左半平面极点，与共轭成对
    /// @param[in] zero 虚轴零点，与共轭成对，必须为纯虚数
    /// @param[in] k 原型增益
    SvfTPTBandpass(std::complex<double> pole, std::complex<double> zero, double k) noexcept {
        float const wc = static_cast<float>(std::abs(pole));
        prototype_.wc = wc;
        prototype_.r2 = static_cast<float>(-2.0 * pole.real() / wc);
        float const wz = static_cast<float>(std::abs(zero));
        if (wz > 0.0f) {
            prototype_.hp_mix = static_cast<float>(k);
            prototype_.bp_mix = 0.0f;
            prototype_.lp_mix = static_cast<float>(k) * (wz * wz) / (wc * wc);
        }
        else {
            prototype_.hp_mix = 0.0f;
            prototype_.bp_mix = static_cast<float>(k) / wc;
            prototype_.lp_mix = 0.0f;
        }
    }

    void Reset() noexcept {
        sb1_ = 0;
        sl1_ = 0;
        sb2_ = 0;
        sl2_ = 0;
    }

    /// @brief 设置数字角频率边沿
    /// @param[in] w1 下边沿，范围 (0, w2)，单位 rad/sample
    /// @param[in] w2 上边沿，范围 (w1, pi)，单位 rad/sample
    /// @note 内部按 tan(w/2) 预扭曲，再解 LP->BP 积分器替换后的 ZDF 反馈
    void Set(float w1, float w2) noexcept {
        float const aw1 = std::tan(w1 / 2);
        float const aw2 = std::tan(w2 / 2);
        float const bw = aw2 - aw1;
        float const w0 = std::sqrt(aw1 * aw2);

        g_ = w0;
        float const s = prototype_.wc * bw / g_;
        float const b = s * g_;
        float const d = 1 + g_ * g_;
        float const a = d + prototype_.r2 * b;
        float const inv_det = 1 / (a * d + b * b);

        // Twice the inverse of [a b; -b d] and its g-scaled counterpart.
        a1_ = 2 * d * inv_det;
        a2_ = 2 * b * inv_det;
        a3_ = 2 * a * inv_det;
        a4_ = g_ * a1_;
        a5_ = g_ * a2_;
        a6_ = g_ * a3_;

        float const c1 = 0.5f * s * (prototype_.bp_mix - prototype_.r2 * prototype_.hp_mix);
        float const c2 = 0.5f * s * (prototype_.lp_mix - prototype_.hp_mix);
        m1_ = c1 * a1_ + c2 * a2_;
        m2_ = c2 * a3_ - c1 * a2_;
    }

    /** @brief Update all four TPT states independently from the same two inputs. */
    float Tick(float x) noexcept {
        float const u = sb1_ + g_ * (x - sl1_);
        float const v = sb2_ - g_ * sl2_;

        sb1_ = (a1_ * u - sb1_) - a2_ * v;
        sb2_ = (a3_ * v - sb2_) + a2_ * u;
        sl1_ = (sl1_ + a4_ * u) - a5_ * v;
        sl2_ = (sl2_ + a6_ * v) + a5_ * u;

        return prototype_.hp_mix * x + m1_ * u + m2_ * v;
    }
private:
    struct Prototype {
        float wc;
        float r2;
        float hp_mix;
        float bp_mix;
        float lp_mix;
    };

    Prototype prototype_{};
    float g_{};
    float a1_{};
    float a2_{};
    float a3_{};
    float a4_{};
    float a5_{};
    float a6_{};
    float m1_{};
    float m2_{};
    // 两个带通积分器各用零阻尼 SVF 实现：b 为 BP 输出，l 为 LP 输出
    float sb1_{};
    float sl1_{};
    float sb2_{};
    float sl2_{};
};
} // namespace qwqdsp_filter
