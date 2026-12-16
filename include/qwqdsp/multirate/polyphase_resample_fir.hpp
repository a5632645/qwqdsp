#pragma once
#include "polyphase_resample_fir_coeff.hpp"
#include <array>
#include <cassert>
#include <cstddef>
#include <span>
#include <tuple>
#include <type_traits>
#include <vector>

namespace qwqdsp_multirate {
// ------------------------------------------------------------
// downsample
// ------------------------------------------------------------
class PolyphaseDownsamplerFir {
public:
    void Init(std::span<const float> coeff, int downsample) {
        downsample_ = downsample;

        int len_coeff = static_cast<int>(coeff.size());
        each_phase_len_ = len_coeff / downsample;
        if (len_coeff % downsample != 0) {
            ++each_phase_len_;
        }

        phase_coeffs_.resize(downsample * each_phase_len_);
        for (int i = 0; i < downsample; ++i) {
            // 反转子滤波器的求值顺序
            auto dst_it = phase_coeffs_.begin() + (downsample - i - 1) * each_phase_len_;
            for (int j = 0; j < each_phase_len_; ++j) {
                int idx = j * downsample + i;
                if (idx < coeff.size()) {
                    *dst_it = coeff[idx];
                }
                else {
                    *dst_it = 0;
                }
                ++dst_it;
            }
        }

        phase_state_.resize(phase_coeffs_.size());
    }

    void Reset() noexcept {
        std::fill(phase_state_.begin(), phase_state_.end(), 0);
    }

    float Tick(std::span<float> x) noexcept {
        assert(x.size() == downsample_);

        float y = 0;
        for (int i = 0; i < downsample_; ++i) {
            auto* lag_it = phase_state_.data() + i * each_phase_len_;
            auto* coeff_it = phase_coeffs_.data() + i * each_phase_len_;
            y += TransposeFir(lag_it, coeff_it, x[i], each_phase_len_);
        }
        return y;
    }

    std::vector<float> Process(std::span<float> x) {
        std::vector<float> out;

        int full_loop_count = x.size() / downsample_;
        int scalar_count = x.size() - full_loop_count * downsample_;
        out.reserve(scalar_count == 0 ? full_loop_count : full_loop_count + 1);

        for (int block = 0; block < full_loop_count; ++block) {
            int const block_start = block * downsample_;
            float y = 0;
            for (int j = 0; j < downsample_; ++j) {
                auto* lag_it = phase_state_.data() + j * each_phase_len_;
                auto* coeff_it = phase_coeffs_.data() + j * each_phase_len_;
                y += TransposeFir(lag_it, coeff_it, x[block_start + j], each_phase_len_);
            }
            out.push_back(y);
        }

        if (scalar_count != 0) {
            int const block_start = full_loop_count * downsample_;
            float y = 0;
            for (int j = 0; j < scalar_count; ++j) {
                auto* lag_it = phase_state_.data() + j * each_phase_len_;
                auto* coeff_it = phase_coeffs_.data() + j * each_phase_len_;
                y += TransposeFir(lag_it, coeff_it, x[block_start + j], each_phase_len_);
            }
            for (int j = scalar_count; j < downsample_; ++j) {
                auto* lag_it = phase_state_.data() + j * each_phase_len_;
                auto* coeff_it = phase_coeffs_.data() + j * each_phase_len_;
                y += TransposeFir(lag_it, coeff_it, 0, each_phase_len_);
            }
            out.push_back(y);
        }

        return out;
    }
private:
    static float TransposeFir(float* lag, float const* coeff, float x, int len) noexcept {
        float const y = coeff[0] * x + lag[0];
        for (size_t i = 0; i < len - 1; ++i) {
            lag[i] = lag[i + 1] + coeff[i + 1] * x;
        }
        lag[len - 1] = coeff[len - 1] * x;
        return y;
    }

    int downsample_{};
    int each_phase_len_{};
    std::vector<float> phase_coeffs_;
    std::vector<float> phase_state_;
};

// ------------------------------------------------------------
// upsample
// ------------------------------------------------------------
class PolyphaseUpsamplerFir {
public:
    void Init(std::span<const float> coeff, int upsample) {
        upsample_ = upsample;

        int len_coeff = static_cast<int>(coeff.size());
        each_phase_len_ = len_coeff / upsample;
        if (len_coeff % upsample != 0) {
            ++each_phase_len_;
        }

        phase_coeffs_.resize(upsample * each_phase_len_);
        for (int i = 0; i < upsample; ++i) {
            auto dst_it = phase_coeffs_.begin() + i * each_phase_len_;
            for (int j = 0; j < each_phase_len_; ++j) {
                int idx = j * upsample + i;
                if (idx < coeff.size()) {
                    *dst_it = coeff[idx] * upsample;
                }
                else {
                    *dst_it = 0;
                }
                ++dst_it;
            }
        }

        phase_state_.resize(each_phase_len_);
    }

    void Reset() noexcept {
        std::fill(phase_state_.begin(), phase_state_.end(), 0);
    }

    void Tick(float x, std::span<float> y) noexcept {
        assert(y.size() == upsample_);

        PushFirState(x);
        for (int i = 0; i < upsample_; ++i) {
            auto* coeff_it = phase_coeffs_.data() + i * each_phase_len_;
            y[i] = Fir(coeff_it);
        }
    }

    std::vector<float> Process(std::span<float> x) {
        std::vector<float> out;
        out.reserve(x.size() * upsample_);

        for (auto s : x) {
            PushFirState(s);
            for (int i = 0; i < upsample_; ++i) {
                auto* coeff_it = phase_coeffs_.data() + i * each_phase_len_;
                out.push_back(Fir(coeff_it));
            }
        }

        return out;
    }
private:
    float Fir(float const* coeff) noexcept {
        float sum = 0;
        for (int i = 0; i < each_phase_len_; ++i) {
            sum += phase_state_[i] * coeff[i];
        }
        return sum;
    }

    void PushFirState(float x) noexcept {
        for (int i = each_phase_len_ - 1; i > 0; --i) {
            phase_state_[i] = phase_state_[i - 1];
        }
        phase_state_[0] = x;
    }

    int upsample_{};
    int each_phase_len_{};
    std::vector<float> phase_coeffs_;
    std::vector<float> phase_state_;
};

// ------------------------------------------------------------
// rational resampler
// ------------------------------------------------------------
namespace detail {
template <class TCoeff>
concept CResampleFirDoubleKernel = requires {
    requires static_cast<bool>(TCoeff::kUseDoubleKernel);
};

template <class TCoeff, bool = CResampleFirDoubleKernel<TCoeff>>
inline constexpr bool kResampleFirCoeffDoubleKernel = false;
template <class TCoeff>
inline constexpr bool kResampleFirCoeffDoubleKernel<TCoeff, true> = TCoeff::kUseDoubleKernel;

template <class T, class TCoeff>
inline constexpr bool kResampleFirDoubleKernel =
    std::is_same_v<T, double> || kResampleFirCoeffDoubleKernel<TCoeff>;

template <class T, class TCoeff>
constexpr auto MakeResampleFirPhaseCoeffs() noexcept {
    constexpr std::size_t kL = static_cast<std::size_t>(TCoeff::kL);
    constexpr std::size_t kNumTaps = std::tuple_size_v<std::remove_cvref_t<decltype(TCoeff::kCoeffs)>>;
    constexpr std::size_t kPhaseLen = (kNumTaps + kL - 1) / kL;
    std::array<T, kL * kPhaseLen> phases{};
    for (std::size_t phase = 0; phase < kL; ++phase) {
        for (std::size_t tap = 0; tap < kPhaseLen; ++tap) {
            std::size_t const idx = tap * kL + phase;
            if (idx < kNumTaps) {
                // Upsampling by L needs L-times gain to keep passband gain at unity.
                phases[phase * kPhaseLen + tap] =
                    static_cast<T>(static_cast<double>(TCoeff::kCoeffs[idx]) * static_cast<double>(kL));
            }
        }
    }
    return phases;
}
} // namespace detail

/**
 * @brief Polyphase FIR rational resampler with compile-time coefficients.
 *
 * Converts a stream from fs to fs * kL / kM using a single lowpass prototype
 * kCoeffs designed at the high rate kL * fs (unity DC gain, cutoff
 * min(1/kL, 1/kM) / 2 in cycles per prototype sample). The class scales the
 * prototype by kL internally, so inject an ordinary unity-gain FIR designed
 * with e.g. Remez exchange or a windowed sinc. When TCoeff sets kUseDoubleKernel
 * (or T is double), the history, phase accumulator and dot product run in double
 * while the interface sample type T stays unchanged.
 *
 * @tparam T sample type
 * @tparam TCoeff compile-time coefficient set from polyphase_resample_fir_coeff
 */
template <
    class T = float,
    polyphase_resample_fir_coeff::CResampleFirCoeff TCoeff = polyphase_resample_fir_coeff::Kaiser44100To48000>
class PolyphaseResamplerFir {
public:
    static constexpr std::size_t kL = static_cast<std::size_t>(TCoeff::kL);
    static constexpr std::size_t kM = static_cast<std::size_t>(TCoeff::kM);
    static constexpr std::size_t kNumTaps = std::tuple_size_v<std::remove_cvref_t<decltype(TCoeff::kCoeffs)>>;
    static constexpr std::size_t kPhaseLen = (kNumTaps + kL - 1) / kL;
    static constexpr std::size_t kMaxOutputsPerTick = (kL + kM - 1) / kM;
    using KernelSample = std::conditional_t<detail::kResampleFirDoubleKernel<T, TCoeff>, double, T>;

    static_assert(kL >= 1 && kM >= 1, "kL and kM must be positive");
    static_assert(kNumTaps >= 1, "kCoeffs must not be empty");

    void Reset() noexcept {
        history_.fill(KernelSample{});
        phase_ = 0;
    }

    /**
     * @brief Push one input sample and emit the outputs it completes.
     * @param out caller buffer with room for at least kMaxOutputsPerTick samples
     * @return number of written output samples, in [0, kMaxOutputsPerTick]
     */
    std::size_t Tick(T x, std::span<T> out) noexcept {
        assert(out.size() >= kMaxOutputsPerTick);

        for (std::size_t tap = kPhaseLen - 1; tap > 0; --tap) {
            history_[tap] = history_[tap - 1];
        }
        history_[0] = static_cast<KernelSample>(x);

        std::size_t count = 0;
        while (phase_ < kL) {
            KernelSample const* coeff = kPhaseCoeffs.data() + phase_ * kPhaseLen;
            KernelSample sum{};
            for (std::size_t tap = 0; tap < kPhaseLen; ++tap) {
                sum += coeff[tap] * history_[tap];
            }
            out[count++] = static_cast<T>(sum);
            phase_ += kM;
        }
        phase_ -= kL;
        return count;
    }

    /**
     * @brief Process one whole input buffer. Call Reset() before each pass.
     * @return ceil(x.size() * kL / kM) outputs
     */
    std::vector<T> Process(std::span<const T> x) {
        std::vector<T> out;
        if (x.empty()) {
            return out;
        }
        out.reserve((x.size() * kL + kM - 1) / kM);

        std::array<T, kMaxOutputsPerTick> block{};
        for (T const v : x) {
            std::size_t const n = Tick(v, block);
            out.insert(out.end(), block.begin(), block.begin() + static_cast<std::ptrdiff_t>(n));
        }
        return out;
    }
private:
    static constexpr auto kPhaseCoeffs = detail::MakeResampleFirPhaseCoeffs<KernelSample, TCoeff>();
    std::array<KernelSample, kPhaseLen> history_{};
    std::size_t phase_{};
};
} // namespace qwqdsp_multirate
