#pragma once
#include <cmath>
#include <complex>
#include <numbers>
#include <type_traits>

namespace qwqdsp_oscillator {

/**
 * @brief Vicanek/Levine正交振荡器，等振幅正交输出，衰减慢
 * @tparam kFlip Fold rotations beyond a quarter turn to keep |tan(w/2)| <= 1.
 * @tparam kNewtonPeriod Samples between Newton corrections, or zero to disable.
 * @ref https://vicanek.de/articles/QuadOsc.pdf
 */
template <bool kFlip = false, unsigned kNewtonPeriod = 0>
class VicSineOscT {
public:
    void Reset() noexcept {
        if constexpr (kNewtonPeriod != 0) count_ = 0;
        u_ = 1.0f;
        v_ = 0.0f;
    }

    /**
     * @param phase [0, 2pi]
     */
    void Reset(float phase) noexcept {
        if constexpr (kNewtonPeriod != 0) count_ = 0;
        u_ = std::cos(phase);
        v_ = std::sin(phase);
    }

    void KeepAmp() noexcept {
        float g = 1.0f / std::sqrt(u_ * u_ + v_ * v_);
        u_ *= g;
        v_ *= g;
    }

    /// One inverse-square-root Newton step from unity. Requires near-unit amplitude.
    void KeepAmpNewton() noexcept {
        float g = 1.5f - 0.5f * (u_ * u_ + v_ * v_);
        u_ *= g;
        v_ *= g;
    }

    /**
     * @return sine
     */
    float Tick() noexcept {
        float w = u_ - k1_ * v_;
        v_ = v_ + k2_ * w;
        u_ = w - k1_ * v_;
        if constexpr (kFlip) {
            if (flip_) {
                u_ = -u_;
                v_ = -v_;
            }
        }
        if constexpr (kNewtonPeriod != 0) {
            if (++count_ == kNewtonPeriod) {
                KeepAmpNewton();
                count_ = 0;
            }
        }
        return v_;
    }

    float Cosine() const noexcept {
        return u_;
    }

    float Sine() const noexcept {
        return v_;
    }

    /**
     * @param f Frequency in Hz, in [-fs/2, fs/2].
     * @param fs sample rate
     */
    void SetFreq(float f, float fs) noexcept {
        if constexpr (kFlip) {
            f = Fold(f, fs * 0.5f);
        }
        auto omega = f / fs * std::numbers::pi_v<float> * 2.0f;
        SetCoefficients(omega);
    }

    /**
     * @param w [-pi, pi]
     */
    void SetFreq(float w) noexcept {
        if constexpr (kFlip) {
            w = Fold(w, std::numbers::pi_v<float>);
        }
        SetCoefficients(w);
    }

    std::complex<float> GetCpx() const noexcept {
        return {u_, v_};
    }
private:
    float Fold(float value, float half_turn) noexcept requires (kFlip) {
        flip_ = std::abs(value) > half_turn * 0.5f;
        return flip_ ? value - std::copysign(half_turn, value) : value;
    }

    void SetCoefficients(float w) noexcept {
        k1_ = std::tan(w / 2.0f);
        k2_ = 2 * k1_ / (1 + k1_ * k1_);
    }

    struct NoFlip {};
    struct NoCounter {};
    [[no_unique_address]] std::conditional_t<kFlip, bool, NoFlip> flip_{};
    [[no_unique_address]] std::conditional_t<kNewtonPeriod != 0, unsigned, NoCounter> count_{};
    float k1_{};
    float k2_{};
    float u_{1.0f};
    float v_{};
};

using VicSineOsc = VicSineOscT<>;

} // namespace qwqdsp_oscillator
