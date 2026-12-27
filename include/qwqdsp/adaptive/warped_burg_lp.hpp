#pragma once
#include "burg_lp.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <numbers>
#include <span>
#include <vector>

namespace qwqdsp_adaptive {
class WarpedBurgLP {
public:
    static constexpr float kDefaultRidge = 1e-4f;

    /**
     * Signed coefficients for (a + z^-1) / (1 + a z^-1).
     * Nonlinear presets approximate log(1 + f / b), normalized at Nyquist.
     * Fits minimize squared normalized phase error uniformly in Hz at 48 kHz.
     * At other sample rates the frequency axis scales with the sample rate.
     */
    static constexpr float kWarpLinear = 0.0f;        ///< Exact unit delay.
    static constexpr float kWarpMel = -0.5946141f;    ///< Mel, b = 700 Hz.
    static constexpr float kWarpErb = -0.6999608f;    ///< ERB rate, b = 1 / 0.00437 Hz.
    static constexpr float kWarpLog = -0.8379078f;    ///< Log scale with a 20 Hz offset.

    /** Allocate independent streaming analysis and synthesis histories. */
    void Init(std::size_t order) {
        stages_.assign(order, Stage{});
    }

    /** Set the signed allpass coefficient without clearing either history. */
    void SetWarp(float allpass_coeff) noexcept {
        warp_ = ClampWarp(allpass_coeff);
        UpdateStages();
    }

    /** Clear allpass history without changing coefficients. */
    void Reset() noexcept {
        for (auto& stage : stages_) {
            stage.analysis_state_ = 0;
            stage.synthesis_state_ = 0;
        }
    }

    /**
     * Update the model without clearing history or allocating.
     * @param reflection Reflection coefficients in increasing order, one per stage.
     *        Use magnitudes strictly below one for stable fixed-model synthesis.
     */
    void SetCoefficients(std::span<const float> reflection) noexcept {
        assert(reflection.size() == stages_.size());
        for (std::size_t i = 0; i < stages_.size(); ++i) {
            assert(std::abs(reflection[i]) <= 1);
            stages_[i].k_ = reflection[i];
        }
        UpdateStages();
    }

    /** Return the unnormalized forward prediction error. */
    float Analyze(float input) noexcept {
        double f = input;
        double b = input;
        for (auto& stage : stages_) {
            double const d = warp_ * b + stage.analysis_state_;
            stage.analysis_state_ = b - warp_ * d;
            b = d + stage.k_ * f;
            f += stage.k_ * d;
        }
        return static_cast<float>(f);
    }

    /**
     * Reset before decoding an independent residual frame from AnalyzeBlock.
     * Recover one sample from a forward error in O(order) time.
     * The two sweeps solve all direct feedback paths without a delay approximation.
     */
    float Synthesize(float excitation) noexcept {
        // At each stage input b = slope * f + offset. Propagate the known
        // offsets first, then recover f from the last stage to the first.
        double offset = 0;
        for (auto& stage : stages_) {
            stage.offset_ = offset;
            stage.direct_ = warp_ * offset + stage.synthesis_state_;
            offset = stage.offset_gain_ * stage.direct_;
        }
        double f = excitation;
        for (auto it = stages_.rbegin(); it != stages_.rend(); ++it) {
            auto& stage = *it;
            f = (f - stage.k_ * stage.direct_) * stage.inverse_;
            double const b = stage.slope_ * f + stage.offset_;
            stage.synthesis_state_ = b - warp_ * (warp_ * b + stage.synthesis_state_);
        }
        return static_cast<float>(f);
    }

    /**
     * Fit one independent frame and replace its samples with the forward residual.
     * The size of latticek determines the order and must not exceed the frame length.
     * Nonpositive or nonfinite ridge values select kDefaultRidge.
     * This overload allocates a temporary backward error buffer.
     */
    static void AnalyzeBlock(std::span<float> x, std::span<float> latticek,
                             float warp, float ridge = kDefaultRidge) {
        std::vector<float> backward(x.size());
        AnalyzeBlock(x, latticek, backward, warp, ridge);
    }

    /**
     * Allocation-free frame analysis with caller-provided scratch space.
     * The three spans must be disjoint. backward needs at least x.size() samples.
     */
    static void AnalyzeBlock(std::span<float> x, std::span<float> latticek,
                             std::span<float> backward, float warp, float ridge = kDefaultRidge) noexcept {
        assert(backward.size() >= x.size());
        assert(x.size() >= latticek.size());
        warp = ClampWarp(warp);
        if (!std::isfinite(ridge) || ridge <= 0.0f) {
            ridge = kDefaultRidge;
        }

        std::copy(x.begin(), x.end(), backward.begin());
        for (auto& k : latticek) {
            float up{};
            float down{};
            float allpass_state{};
            for (std::size_t i = 0; i < x.size(); ++i) {
                // 一阶全通 A(z) = (a + z^-1) / (1 + a*z^-1)
                float const y = warp * backward[i] + allpass_state;
                allpass_state = backward[i] - warp * y;
                backward[i] = y;

                up += x[i] * y;
                down += x[i] * x[i];
                down += y * y;
            }
            constexpr float kLimit = 1.0f - std::numeric_limits<float>::epsilon();
            k = std::clamp(-2.0f * up / (down + ridge), -kLimit, kLimit);

            for (std::size_t i = 0; i < x.size(); ++i) {
                float const upgo = x[i] + backward[i] * k;
                float const downgo = backward[i] + x[i] * k;
                x[i] = upgo;
                backward[i] = downgo;
            }
        }
    }

    /**
     * Decode one independent residual frame in place with zero initial history.
     * Allocates a temporary lattice. Use Synthesize for continuous streams.
     */
    static void SynthesizeBlock(std::span<float> residual, std::span<const float> reflection, float warp) {
        WarpedBurgLP model;
        model.Init(reflection.size());
        model.SetWarp(warp);
        model.SetCoefficients(reflection);
        for (float& sample : residual) {
            sample = model.Synthesize(sample);
        }
    }

    /**
     * Evaluate the complex synthesis response for unit excitation gain.
     * @param reflection Reflection coefficients returned by AnalyzeBlock, in stage order.
     * @param freq_hz Physical frequency in Hz.
     * @param sample_rate Positive sample rate in Hz.
     * @param warp Signed allpass coefficient used for analysis.
     * @return The reciprocal forward error response. Its magnitude is the LPC envelope.
     */
    [[nodiscard]] static std::complex<double> FrequencyResponse(std::span<const float> reflection,
                                                               double freq_hz, double sample_rate,
                                                               float warp) noexcept {
        auto const delay = DelayResponse(freq_hz, sample_rate, warp);
        std::complex<double> forward{1.0};
        std::complex<double> backward{1.0};
        for (double k : reflection) {
            auto const delayed = delay * backward;
            backward = delayed + k * forward;
            forward += k * delayed;
        }
        return 1.0 / forward;
    }

private:
    static std::complex<double> DelayResponse(double freq_hz, double sample_rate, float warp) noexcept {
        assert(sample_rate > 0);
        double const a = ClampWarp(warp);
        auto const zinv = std::polar(1.0, -2.0 * std::numbers::pi * freq_hz / sample_rate);
        return (a + zinv) / (1.0 + a * zinv);
    }

    static float ClampWarp(float warp) noexcept {
        return std::clamp(warp, -0.999f, 0.999f);
    }

    struct Stage {
        double k_{}, slope_{1}, inverse_{1}, offset_gain_{1};
        double analysis_state_{}, synthesis_state_{}, offset_{}, direct_{};
    };

    void UpdateStages() noexcept {
        double slope = 1;
        for (auto& stage : stages_) {
            stage.slope_ = slope;
            stage.inverse_ = 1 / (1 + stage.k_ * warp_ * slope);
            slope = (stage.k_ + warp_ * slope) * stage.inverse_;
            stage.offset_gain_ = 1 - stage.k_ * slope;
        }
    }

    std::vector<Stage> stages_;
    float warp_{kWarpLinear};
};
} // namespace qwqdsp_adaptive
