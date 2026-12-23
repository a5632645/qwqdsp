#pragma once
#include "../interpolation.hpp"
#include "../window/kaiser.hpp"
#include "minimax_sinc.hpp"
#include "minimum_phase_sinc.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <concepts>
#include <numbers>
#include <type_traits>
#include <vector>

namespace qwqdsp_fx {
enum class DelayLineInterp {
    None,
    Lagrange3rd,
    PCHIP,
    Linear,
    /// Minimum delay is half the tap count before Push, one sample less after Push.
    Sinc,
    /// Causal anti-aliasing with additional frequency-dependent delay.
    MinimumPhaseSinc
};

template <class WindowType>
struct DelayLineSincKernel {
    static constexpr size_t kTaps = 16;
    static constexpr size_t kPhases = 128;
    using Row = std::array<float, kTaps>;

    static inline const auto kTable = [] {
        std::array<Row, kPhases + 1> table{};
        constexpr size_t kRadius = kTaps / 2;
        constexpr size_t kCenter = kRadius * kPhases;
        std::array<float, 2 * kCenter + 1> kernel{};
        if constexpr (std::same_as<WindowType, qwqdsp_window::Kaiser>)
            WindowType::Window(kernel, qwqdsp_window::Kaiser::Beta(60.0f), false);
        else
            WindowType::Window(kernel, false);
        for (size_t phase = 0; phase <= kPhases; ++phase) {
            auto& row = table[phase];
            float sum{};
            for (size_t i = 0; i < kTaps; ++i) {
                size_t const index = i * kPhases + phase;
                double const angle = std::numbers::pi * (static_cast<double>(index) - kCenter) / kPhases;
                double const sinc = index == kCenter ? 1.0 : std::sin(angle) / angle;
                row[i] = static_cast<float>(kernel[index] * sinc);
                sum += row[i];
            }
            for (float& weight : row)
                weight /= sum;
        }
        return table;
    }();
};

/**
 * For Sinc interpolation, Kernel supplies kTaps, kPhases and kTable[phase][tap].
 * Row p reads from floor(position) + kTaps/2 backwards at fraction p/kPhases.
 * Include the endpoint row at p = kPhases for linear interpolation.
 * MinimumPhaseSinc uses a causal kLength-sample table at kDensity points per
 * sample, padded with one leading and two trailing zeros.
 */
template <DelayLineInterp INTERPOLATION_TYPE = DelayLineInterp::Lagrange3rd,
          class Kernel = std::conditional_t<INTERPOLATION_TYPE == DelayLineInterp::MinimumPhaseSinc,
                                           MinimumPhaseSincKernel,
                                           MinimaxSincKernel>>
class DelayLine {
    static constexpr bool kFractional = INTERPOLATION_TYPE == DelayLineInterp::Sinc;
    static constexpr bool kCausal = INTERPOLATION_TYPE == DelayLineInterp::MinimumPhaseSinc;
public:
    void Init(float max_ms, float fs, float max_speed = 1.0f) {
        float d = max_ms * fs / 1000.0f;
        if constexpr (kCausal)
            InitSamples(static_cast<size_t>(std::ceil(d)), max_speed);
        else if constexpr (kFractional)
            Init(static_cast<size_t>(std::ceil(d)) + Kernel::kTaps / 2 + 1);
        else
            Init(static_cast<size_t>(std::ceil(d)) + 4);
    }

    void Init(size_t max_samples) {
        if constexpr (kCausal)
            InitSamples(max_samples, 1.0f);
        else
            Resize(max_samples);
    }

    /** Reserve history for the largest absolute read speed, in input samples per output sample. */
    void InitSamples(size_t max_delay, float max_speed) requires(kCausal) {
        assert(std::isfinite(max_speed) && max_speed >= 0.0f);
        Resize(max_delay + 1 + static_cast<size_t>(std::ceil(Kernel::kLength * std::max(1.0f, max_speed))));
    }

    void Reset() noexcept {
        wpos_ = 0;
        std::fill(buffer_.begin(), buffer_.end(), 0.0f);
    }

    void Push(float x) noexcept {
        buffer_[wpos_++] = x;
        wpos_ &= mask_;
    }

    /// MinimumPhaseSinc assumes unity speed when speed is omitted.
    float GetAfterPush(float delay_samples) noexcept {
        return Get(delay_samples + 1);
    }

    /**
     * @param delay_samples 此处不能小于1，否则为非因果滤波器（或者被绕回读取max_samples处）
     */
    float GetBeforePush(float delay_samples) noexcept {
        return Get(delay_samples);
    }

    /**
     * @param delay_samples 此处不能小于1，否则为非因果滤波器（或者被绕回读取max_samples处）
     */
    template <std::integral T>
    float GetBeforePush(T delay_samples) noexcept {
        if constexpr (kCausal)
            return Get(static_cast<float>(delay_samples));
        int rpos = wpos_ + buffer_.size() - delay_samples;
        int irpos = static_cast<int>(rpos) & mask_;
        return buffer_[irpos];
    }

    /** Signed read speed is 1 - (delay[n] - delay[n-1]). Delay excludes filter group delay. */
    float GetBeforePush(float delay_samples, float speed) const noexcept requires(kCausal) {
        return ReadCausal(delay_samples, speed);
    }

    float GetAfterPush(float delay_samples, float speed) const noexcept requires(kCausal) {
        return ReadCausal(delay_samples + 1.0f, speed);
    }

private:
    void Resize(size_t max_samples) {
        size_t a = 1;
        while (a < max_samples) {
            a *= 2;
        }
        if (buffer_.size() < a) {
            buffer_.resize(a);
        }
        mask_ = a - 1;
        Reset();
    }

    float ReadCausal(float delay, float speed) const noexcept requires(kCausal) {
        assert(std::isfinite(delay) && delay >= 1.0f && std::isfinite(speed));
        double const stretch = std::max(1.0, std::abs(static_cast<double>(speed)));
        double const length = Kernel::kLength * stretch;
        if (delay + length > mask_ + 1) {
            assert(false && "Reserve more history with InitSamples(max_delay, max_speed)");
            return 0.0f;
        }
        size_t const first = static_cast<size_t>(std::ceil(delay));
        double const offset = static_cast<double>(first) - delay;
        double const step = Kernel::kDensity / stretch;
        double sum{};
        double gain{};
        for (size_t i = 0; i + offset < length; ++i) {
            double const pos = (i + offset) * step;
            size_t const index = std::min(static_cast<size_t>(pos), Kernel::kLength * Kernel::kDensity - 1);
            auto const* h = Kernel::kTable.data() + index;
            // Lagrange3rd uses the first point as origin. The interval starts at h[1].
            float const w = qwqdsp::Interpolation::Lagrange3rd(h[0], h[1], h[2], h[3],
                                                               1.0f + static_cast<float>(pos - index));
            sum += w * buffer_[(wpos_ - first - i) & mask_];
            gain += w;
        }
        return static_cast<float>(sum / gain);
    }

    float Get(float delay) noexcept {
        if constexpr (kCausal) {
            return ReadCausal(delay, 1.0f);
        }
        else if constexpr (INTERPOLATION_TYPE == DelayLineInterp::None) {
            float rpos = wpos_ + buffer_.size() - delay;
            int irpos = static_cast<int>(std::round(rpos)) & mask_;
            return buffer_[irpos];
        }
        else {
            float rpos = wpos_ + buffer_.size() - delay;
            int irpos = static_cast<int>(rpos) & mask_;
            [[maybe_unused]] int inext1 = (irpos + 1) & mask_;
            [[maybe_unused]] int inext2 = (irpos + 2) & mask_;
            [[maybe_unused]] int inext3 = (irpos + 3) & mask_;
            [[maybe_unused]] int iprev1 = (irpos - 1) & mask_;
            [[maybe_unused]] float t = rpos - static_cast<int>(rpos);
            if constexpr (INTERPOLATION_TYPE == DelayLineInterp::Lagrange3rd) {
                return qwqdsp::Interpolation::Lagrange3rd(buffer_[irpos], buffer_[inext1], buffer_[inext2],
                                                          buffer_[inext3], t);
            }
            else if constexpr (INTERPOLATION_TYPE == DelayLineInterp::Linear) {
                return qwqdsp::Interpolation::Linear(buffer_[irpos], buffer_[inext1], t);
            }
            else if constexpr (INTERPOLATION_TYPE == DelayLineInterp::PCHIP) {
                return qwqdsp::Interpolation::PCHIP(buffer_[iprev1], buffer_[irpos], buffer_[inext1], buffer_[inext2],
                                                    t);
            }
            else if constexpr (kFractional) {
                using Sinc = Kernel;
                static_assert(Sinc::kTaps > 0 && Sinc::kTaps % 2 == 0 && Sinc::kPhases > 0);
                float const phase = t * Sinc::kPhases;
                size_t const lower = static_cast<size_t>(phase);
                float const frac = phase - lower;
                auto const& a = Sinc::kTable[lower];
                auto const& b = Sinc::kTable[lower + 1];
                size_t const start = irpos + Sinc::kTaps / 2;
                float sum{};
                for (size_t i = 0; i < Sinc::kTaps; ++i) {
                    float const weight = qwqdsp::Interpolation::Linear(a[i], b[i], frac);
                    sum += weight * buffer_[(start - i) & mask_];
                }
                return sum;
            }
        }
    }

    std::vector<float> buffer_;
    size_t wpos_{};
    size_t mask_{};
};
} // namespace qwqdsp_fx
