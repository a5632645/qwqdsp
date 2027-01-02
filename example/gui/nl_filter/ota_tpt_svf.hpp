#pragma once

#include <algorithm>
#include <array>
#include <cmath>

#include "qwqdsp/filter/bilinear_svf_design.hpp"

namespace qwqdsp_filter {

class OtaTptSvf {
public:
    void Reset() noexcept {
        bp_state_ = 0;
        lp_state_ = 0;
    }

    void SetCoeffSVF(float w, float damping) noexcept {
        g_ = BilinearSvfDesign::Gain(w);
        feedback_ = 2.0 - damping;
        inv_det_ = 1.0 / (1.0 + g_ * (damping + g_));
    }

    void SetAsymmetry(float amount, float drive = 0.5f) noexcept {
        double const threshold = kThreshold * std::exp2(4.0 * (0.5 - std::clamp(drive, 0.0f, 1.0f)));
        double const ratio = std::exp2(double(std::clamp(amount, -1.0f, 1.0f)));
        positive_threshold_ = threshold / ratio;
        negative_threshold_ = threshold * ratio;
    }

    std::array<float, 3> TickMultiMode(float x) noexcept {
        // Capacitor outputs are BP + LP and LP. Their differential inputs
        // are HP + BP and BP after local feedback at each OTA.
        auto const [hp, bp, lp] = Solve(x);
        bp_state_ = 2.0 * bp - bp_state_;
        lp_state_ = 2.0 * lp - lp_state_;
        return {float(hp), float(bp), float(lp)};
    }

private:
    std::array<double, 3> Solve(double x) const noexcept {
        // BP = bp_state + g * (sat(HP + BP) - sat(BP)).
        // Start at the linear TPT solution and bound both OTA currents.
        double lo = bp_state_ - 2.0 * g_;
        double hi = bp_state_ + 2.0 * g_;
        double const input = x - lp_state_;
        double bp = std::clamp((bp_state_ + g_ * input) * inv_det_, lo, hi);
        for (int i = 0; ; ++i) {
            double const rb = 1.0 / std::sqrt(1.0 + bp * bp);
            double const lp = lp_state_ + g_ * (bp * rb);

            // Clip only the positive feedback. For D(v) = v * r, D'(v) = r^5.
            double const v = feedback_ * bp;
            double const z = v / (v >= 0.0 ? positive_threshold_ : negative_threshold_);
            double const z2 = z * z;
            double const inv = 1.0 / (1.0 + z2 * z2);
            double const r = std::sqrt(std::sqrt(inv));
            double const u = x + v * r - bp - lp;
            double const ru = 1.0 / std::sqrt(1.0 + u * u);
            double const f = (bp - bp_state_) + g_ * (bp * rb - u * ru);
            if (std::abs(f) <= 1e-12 * (1.0 + std::abs(bp)) || i == 48) {
                return {u - bp, bp, lp};
            }
            if (f > 0.0) {
                hi = bp;
            }
            else {
                lo = bp;
            }
            double const a = g_ * rb * rb * rb;
            double const slope = feedback_ * r * inv;
            double const df = 1.0 + a + g_ * ru * ru * ru * (1.0 + a - slope);
            double const next = i < 8 && df > 0.0 ? bp - f / df : 0.5 * (lo + hi);
            if (next == bp) {
                return {u - bp, bp, lp};
            }
            bp = next > lo && next < hi ? next : 0.5 * (lo + hi);
        }
    }

    static constexpr double kThreshold = 0.28402629;
    double positive_threshold_{kThreshold};
    double negative_threshold_{kThreshold};
    double g_{};
    double feedback_{2.0};
    double inv_det_{1.0};
    double bp_state_{};
    double lp_state_{};
};

} // namespace qwqdsp_filter
