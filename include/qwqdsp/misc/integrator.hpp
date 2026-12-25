#pragma once
#include <algorithm>
#include <cmath>

namespace qwqdsp_misc {
/** First-order leaky integrator with unit input gain. */
template <class T>
class LeakyIntegrator {
public:
    void Reset() noexcept {
        sum_ = T(0);
    }

    T Tick(T x) noexcept {
        sum_ = leak_ * sum_ + x;
        return sum_;
    }

    /** @param leak Feedback coefficient in [0, 1). */
    void SetLeak(T leak) noexcept {
        leak_ = leak;
    }

    /** Returns the inverse magnitude response at w radians per sample. */
    T InverseGain(T w) const noexcept {
        T const a = T(1) - leak_;
        T const b = T(2) * std::sin(w * T(0.5));
        return std::sqrt(a * a + leak_ * b * b);
    }

private:
    T sum_{};
    T leak_{T(0.997)};
};

/**
 * Stable two-pole approximation to the magnitude of 1/(j w).
 * The fit targets 20 Hz to Nyquist with less than 0.08 dB magnitude
 * error. DC gain is finite and phase is unconstrained.
 */
template <class T>
class TwoPoleIntegrator {
public:
    TwoPoleIntegrator() noexcept {
        SetSampleRate(T(48000));
    }

    /** Set the sample rate in Hz, clamped to [8000, 768000]. Preserves state. */
    void SetSampleRate(T sample_rate) noexcept {
        // Linear fits to free-pole Remez solutions in units of Nyquist.
        double const x = 40.0 / std::clamp(double(sample_rate), 8000.0, 768000.0);
        double const p = 1 - x * (0.6031761074652155 + 1.1584470293463933 * x);
        double const q = -0.6659363725667566 - 0.22731907946904684 * x;
        b0_ = T(0.8652294974678324 - 0.23776297026479537 * x);
        b1_ = T(0.7332386983817732 + 0.038478517397269305 * x);
        b2_ = T(0.08261423789510007 + 0.06363767948289473 * x);
        a1_ = T(-(p + q));
        a2_ = T(p * q);
    }

    void Reset() noexcept {
        s1_ = s2_ = T(0);
    }

    T Tick(T x) noexcept {
        T const y = b0_ * x + s1_;
        s1_ = b1_ * x - a1_ * y + s2_;
        s2_ = b2_ * x - a2_ * y;
        return y;
    }

    /** Returns the inverse magnitude response at w radians per sample. */
    T InverseGain(T w) const noexcept {
        double const c = std::cos(double(w));
        double const s = std::sin(double(w));
        auto power = [c, s](double b0, double b1, double b2) {
            double const re = (b0 + b2) * c + b1;
            double const im = (b0 - b2) * s;
            return re * re + im * im;
        };
        return T(std::sqrt(power(1, a1_, a2_) / power(b0_, b1_, b2_)));
    }

private:
    T b0_{}, b1_{}, b2_{};
    T a1_{}, a2_{};
    T s1_{};
    T s2_{};
};
} // namespace qwqdsp_misc
