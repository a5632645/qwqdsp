#pragma once
#include "../misc/integrator.hpp"
#include "dsf.hpp"

namespace qwqdsp_oscillator {
/** PWM impulse train with harmonic weights a^(k-1) sin(k pi width), k >= 1. */
class BlitPWM {
public:
    /** Return the peak-normalized impulse train. */
    float Impluse() noexcept {
        auto const sample = spectrum_.Tick();
        return width_gain_ == 0 ? 0 : sample.imag() * spectrum_.NormalizeGain();
    }

    float PWM() noexcept {
        return pwm_g_ * pwm_inte_.Tick(width_gain_ * spectrum_.Tick().imag());
    }

    /** @param w Fundamental frequency in radians per sample, in [0, pi]. */
    void SetW(float w) noexcept {
        spectrum_.SetW0(w);
        spectrum_.SetWSpace(w);
        pwm_g_ = pwm_inte_.Gain(w);
        if (!std::isfinite(pwm_g_))
            pwm_g_ = 0;
    }

    /** @param amp Geometric decay ratio before PWM weighting, clamped to [0, 1]. */
    void SetAmp(float amp) noexcept {
        spectrum_.SetAmpFactor(amp);
    }

    /** @param width Pulse duty cycle in [0, 1]. */
    void SetPWM(float width) noexcept {
        width = std::clamp(width, 0.0f, 1.0f);
        double const angle = width * std::numbers::pi;
        spectrum_.SetPoleAngle(static_cast<float>(angle));
        // The two-pole response already divides each weight by sin(angle).
        width_gain_ = width == 1 ? 0 : static_cast<float>(std::sin(angle));
    }

    /** @param n Maximum harmonic count, including the fundamental. */
    void SetNLimit(uint32_t n) noexcept {
        spectrum_.SetN(n);
    }

    /** Cache the numerical peak search before rendering an impulse block. */
    void PrepareImpulse() const noexcept {
        spectrum_.NormalizeGain();
    }

private:
    DSFTwoPole<> spectrum_;
    float width_gain_{};
    qwqdsp_misc::IntegratorTrapezoidalLeak<float> pwm_inte_;
    float pwm_g_{};
};
} // namespace qwqdsp_oscillator
