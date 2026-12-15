#pragma once
#include "blep_coeff.hpp"
#include <algorithm>

namespace qwqdsp_oscillator {
template <qwqdsp_oscillator::blep_coeff::CBlepCoeff TCoeff>
class PolyBlep {
public:
    static constexpr float kRangeMultiply = TCoeff::kHalfLen;
    static constexpr float kInvHalfLen = 1.0f / TCoeff::kHalfLen;

    void SetFreq(float f, float fs) noexcept {
        phase_inc_ = f / fs;
        phase_inc_inv_ = fs / f;
    }

    void SetPWM(float width) noexcept {
        pwm_ = width;
    }

    float Sawtooth() noexcept {
        phase_ += phase_inc_;
        phase_ -= std::floor(phase_);
        return Sawtooth(phase_, phase_inc_, phase_inc_inv_);
    }

    static float Sawtooth(float phase, float phase_inc) noexcept {
        return Sawtooth(phase, phase_inc, 1.0f / phase_inc);
    }

    float Sqaure() noexcept {
        phase_ += phase_inc_;
        phase_ -= std::floor(phase_);
        return Sqaure(phase_, phase_inc_, phase_inc_inv_);
    }

    static float Sqaure(float phase, float phase_inc) noexcept {
        return Sqaure(phase, phase_inc, 1.0f / phase_inc);
    }

    float PWM_NoDC() noexcept {
        phase_ += phase_inc_;
        phase_ -= std::floor(phase_);
        return PWM_NoDC(phase_, phase_inc_, phase_inc_inv_, pwm_);
    }

    static float PWM_NoDC(float phase, float phase_inc, float pwm) noexcept {
        return PWM_NoDC(phase, phase_inc, 1.0f / phase_inc, pwm);
    }

    float PWM_Classic() noexcept {
        phase_ += phase_inc_;
        phase_ -= std::floor(phase_);
        return PWM_Classic(phase_, phase_inc_, phase_inc_inv_, pwm_);
    }

    /**
     * @note 如果是faster代码,该波形需要限制pwm在[phase_inc*blep_len,1-phase_inc*blep_len]之间
     */
    static float PWM_Classic(float phase, float phase_inc, float pwm) noexcept {
        return PWM_Classic(phase, phase_inc, 1.0f / phase_inc, pwm);
    }

    float Triangle() noexcept {
        phase_ += phase_inc_;
        phase_ -= std::floor(phase_);
        return Triangle(phase_, phase_inc_, phase_inc_inv_);
    }

    static float Triangle(float phase, float phase_inc) noexcept {
        return Triangle(phase, phase_inc, 1.0f / phase_inc);
    }

private:
    static float Sawtooth(float phase, float phase_inc, float inv_phase_inc) noexcept {
        phase += phase_inc;
        phase -= std::floor(phase);
        // -------------------- high quality --------------------
        float const t = phase * 2 - 1;
        float const blep = 2 * Blep(phase, inv_phase_inc);
        return t - blep;
        // -------------------- faster --------------------
        // float dt = std::min(phase_inc_, 0.5f * kInvHalfLen);
        // float naive = Frac(phase_ + 0.5f);
        // float blep = BlepOffset(phase_, dt, 0.5f);
        // return 2 * (naive - blep) - 1;
    }

    static float Sqaure(float phase, float phase_inc, float inv_phase_inc) noexcept {
        phase += phase_inc;
        phase -= std::floor(phase);
        float const t = phase < static_cast<float>(0.5) ? 1 : -1;
        // -------------------- high quality --------------------
        // float dt = phase_inc_;
        // float const blep = Blep(phase_, phase_inc_)
        //     - BlepOffset(phase_, dt, 0.5f)
        //     - BlepOffset(phase_, dt, 1.5f)
        //     - BlepOffset(phase_, dt, -0.5f);
        // -------------------- fast --------------------
        float const inv_dt = std::max(inv_phase_inc, 2.0f * TCoeff::kHalfLen);
        float const blep = Blep(phase, inv_phase_inc) - BlepOffset(phase, inv_dt, 0.5f);
        return t + 2 * blep;
    }

    static float PWM_NoDC(float phase, float phase_inc, float inv_phase_inc, float pwm) noexcept {
        phase += phase_inc;
        phase -= std::floor(phase);
        float const t = phase * 2 - 1;
        float const saw1 = t - 2 * Blep(phase, inv_phase_inc);
        float const phase2 = phase + pwm;
        float const phase2_wrap = phase2 - std::floor(phase2);
        float const t2 = phase2_wrap * 2 - 1;
        float const saw2 = t2 - 2 * Blep(phase2_wrap, inv_phase_inc);
        return saw1 - saw2;
    }

    static float PWM_Classic(float phase, float phase_inc, float inv_phase_inc, float pwm) noexcept {
        phase += phase_inc;
        phase -= std::floor(phase);
        // -------------------- faster --------------------
        // float const t = phase_ < static_cast<float>(pwm_) ? 1 - pwm : -pwm;
        // float const blep = Blep(phase_, phase_inc_) - BlepOffset(phase_, phase_inc_, pwm_);
        // -------------------- faster auto clamp --------------------
        float const dt = std::min(phase_inc, 0.5f * kInvHalfLen);
        float const inv_dt = std::max(inv_phase_inc, 2.0f * TCoeff::kHalfLen);
        pwm = std::clamp(pwm, TCoeff::kHalfLen * dt, 1 - TCoeff::kHalfLen * dt);
        float const t = phase < static_cast<float>(pwm) ? 1 - pwm : -pwm;
        float const blep = Blep(phase, inv_phase_inc) - BlepOffset(phase, inv_dt, pwm);
        // -------------------- high quality --------------------
        // float const t = phase_ < static_cast<float>(pwm_) ? 1 - pwm : pwm;
        // float const blep = Blep(phase_, phase_inc_)
        //     - BlepOffset(phase_, phase_inc_, pwm_)
        //     - BlepOffset(phase_, phase_inc_, pwm_ + 1)
        //     - BlepOffset(phase_, phase_inc_, pwm_ - 1);
        auto v = t + blep;
        return v * 2;
    }

    static float Triangle(float phase, float phase_inc, float inv_phase_inc) noexcept {
        phase += phase_inc;
        phase -= std::floor(phase);
        float t = 0;
        if (phase < static_cast<float>(0.5)) {
            t = 1 - 4 * phase;
        }
        else {
            t = 4 * phase - 3;
        }
        float const phase2 = phase + static_cast<float>(0.5);
        float const phase2_wrap = phase2 - std::floor(phase2);
        return t + 8 * phase_inc * (-Blamp(phase, inv_phase_inc) + Blamp(phase2_wrap, inv_phase_inc));
    }

    /**
     * @param t [0..1]
     * @param inv_dt inverse phase increment
     */
    static constexpr float Blep(float t, float inv_dt) noexcept {
        float const scale = inv_dt * kInvHalfLen;
        float const t1 = std::min(t * scale, 1.0f);
        float const t2 = std::min((1.0f - t) * scale, 1.0f);
        return TCoeff::GetBlepHalf(t1) - TCoeff::GetBlepHalf(t2);
    }

    /**
     * @brief 以offset为0的blep
     */
    static float BlepOffset(float t, float inv_dt, float offset) noexcept {
        float x = (t - offset) * inv_dt * kInvHalfLen;
        x = std::clamp(x, -1.0f, 1.0f);
        return -std::copysign(TCoeff::GetBlepHalf(std::abs(x)), x);
    }

    static constexpr float Blamp(float t, float inv_dt) noexcept {
        float const scale = inv_dt * kInvHalfLen;
        float const t1 = std::min(t * scale, 1.0f);
        float const t2 = std::min((1.0f - t) * scale, 1.0f);
        return TCoeff::GetBlampHalf(t1) + TCoeff::GetBlampHalf(t2);
    }

    float phase_{};
    float phase_inc_{0.00001f};
    float phase_inc_inv_{1.0f / 0.00001f};
    float pwm_{};
};
} // namespace qwqdsp_oscillator
