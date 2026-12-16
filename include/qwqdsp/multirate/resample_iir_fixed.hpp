#pragma once
#include "resample_iir_fixed_coeff.hpp"
#include <array>
#include <cassert>
#include <complex>
#include <cstddef>
#include <span>
#include <tuple>
#include <type_traits>
#include <vector>

namespace qwqdsp_multirate {
namespace detail {
template <class TCoeff>
concept CFixedIirDoubleKernel = requires {
    requires static_cast<bool>(TCoeff::kUseDoubleKernel);
};

template <class TCoeff, bool = CFixedIirDoubleKernel<TCoeff>>
inline constexpr bool kFixedIirCoeffDoubleKernel = false;
template <class TCoeff>
inline constexpr bool kFixedIirCoeffDoubleKernel<TCoeff, true> = TCoeff::kUseDoubleKernel;

template <class T, class TCoeff>
inline constexpr bool kFixedIirDoubleKernel =
    std::is_same_v<T, double> || kFixedIirCoeffDoubleKernel<TCoeff>;

template <class T, std::size_t kN>
constexpr std::array<std::complex<T>, kN> ConvertFixedIirComplexArray(
    std::array<std::complex<double>, kN> const& src) noexcept {
    std::array<std::complex<T>, kN> dst{};
    for (std::size_t i = 0; i < kN; ++i) {
        dst[i] = std::complex<T>{static_cast<T>(src[i].real()), static_cast<T>(src[i].imag())};
    }
    return dst;
}
} // namespace detail

/**
 * @brief Fixed-ratio Holters-Parker IIR resampler with compile-time phase tables.
 *
 * Each input sample advances a parallel bank of first-order complex states by
 * exp(p_m) and each output evaluates the continuous impulse response at a
 * precomputed fractional phase, so no runtime LUT interpolation is involved.
 * Unlike ResampleIIR, the ratio is fixed at compile time and the prototype
 * frequency scaling is baked into the coefficients. When TCoeff sets
 * kUseDoubleKernel (or T is double), the complex state bank and output sums run
 * in double while the interface sample type T stays unchanged.
 *
 * @tparam T sample type
 * @tparam TCoeff compile-time coefficient set from resample_iir_fixed_coeff
 */
template <
    class T = float,
    resample_iir_fixed_coeff::CFixedResampleIirCoeff TCoeff = resample_iir_fixed_coeff::Elliptic44100To48000>
class ResampleIIRFixed {
public:
    using KernelSample = std::conditional_t<detail::kFixedIirDoubleKernel<T, TCoeff>, double, T>;
    using Complex = std::complex<KernelSample>;

    static constexpr std::size_t kL = static_cast<std::size_t>(TCoeff::kL);
    static constexpr std::size_t kM = static_cast<std::size_t>(TCoeff::kM);
    static constexpr std::size_t kNumPoles = std::tuple_size_v<std::remove_cvref_t<decltype(TCoeff::kPoleSteps)>>;
    static constexpr std::size_t kMaxOutputsPerTick = (kL + kM - 1) / kM;

    static_assert(kL >= 1 && kM >= 1, "kL and kM must be positive");
    static_assert(kNumPoles >= 1, "kPoleSteps must not be empty");

    void Reset() noexcept {
        state_.fill(Complex{});
        phase_ = 0;
    }

    /**
     * @brief Push one input sample and emit the outputs it completes.
     * @param out caller buffer with room for at least kMaxOutputsPerTick samples
     * @return number of written output samples, in [0, kMaxOutputsPerTick]
     */
    std::size_t Tick(T x, std::span<T> out) noexcept {
        assert(out.size() >= kMaxOutputsPerTick);

        KernelSample const xk = static_cast<KernelSample>(x);
        for (std::size_t m = 0; m < kNumPoles; ++m) {
            Complex const step = kPoleSteps_[m];
            Complex const s = state_[m];
            KernelSample const re = step.real() * s.real() - step.imag() * s.imag() + xk;
            KernelSample const im = step.real() * s.imag() + step.imag() * s.real();
            state_[m] = Complex{re, im};
        }

        std::size_t count = 0;
        while (phase_ < kL) {
            Complex const* coeff = kPhaseCoeffs_.data() + phase_ * kNumPoles;
            KernelSample sum{};
            for (std::size_t m = 0; m < kNumPoles; ++m) {
                Complex const s = state_[m];
                sum += coeff[m].real() * s.real() - coeff[m].imag() * s.imag();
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
    static constexpr auto kPoleSteps_ =
        detail::ConvertFixedIirComplexArray<KernelSample, kNumPoles>(TCoeff::kPoleSteps);
    static constexpr auto kPhaseCoeffs_ =
        detail::ConvertFixedIirComplexArray<KernelSample, kL * kNumPoles>(TCoeff::kPhaseCoeffs);
    std::array<Complex, kNumPoles> state_{};
    std::size_t phase_{};
};
} // namespace qwqdsp_multirate
