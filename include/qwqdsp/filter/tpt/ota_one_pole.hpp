#pragma once
#include <algorithm>
#include <cmath>

namespace qwqdsp_filter {
/**
 * @brief OTA-style nonlinear 1-pole lowpass.
 *
 * Analog prototype: y' = sat(x - y), where sat(v) = v / sqrt(1 + v^2).
 * Using a trapezoidal (TPT) integrator gives the implicit equation
 *   y = s + g * sat(x - y)
 * which is solved for v = x - y with safeguarded Newton iteration.
 */
class OTAOnePole {
public:
    void Reset() noexcept {
        s_ = 0;
    }

    void Set(float w) noexcept {
        g_ = std::tan(w / 2);
    }

    float Tick(float x) noexcept {
        // Solve v + g * sat(v) = d, where d = x - s and v = x - y.
        float const d = x - s_;

        // The root lies between d and d - g * sign(d), clamped to 0.
        float lo;
        float hi;
        if (d >= 0) {
            lo = std::max(0.0f, d - g_);
            hi = d;
        }
        else {
            lo = d;
            hi = std::min(0.0f, d + g_);
        }

        float v = std::clamp(d / (1.0f + g_), lo, hi);
        for (int i = 0; i < kNewtonIterations; ++i) {
            float const r = std::sqrt(1.0f + v * v);
            float const sat = v / r;
            float const f = v + g_ * sat - d;
            if (f == 0) {
                break;
            }
            if (f > 0) {
                hi = v;
            }
            else {
                lo = v;
            }
            float const df = 1.0f + g_ / (r * r * r);
            float next = v - f / df;
            if (!(next > lo && next < hi)) {
                next = 0.5f * (lo + hi);
            }
            if (next == v) {
                break;
            }
            v = next;
        }

        float const u = g_ * v / std::sqrt(1.0f + v * v);
        s_ += u;
        float const y = s_;
        s_ += u;
        return y;
    }
private:
    static constexpr int kNewtonIterations = 8;

    float s_{};
    float g_{};
};
} // namespace qwqdsp_filter
