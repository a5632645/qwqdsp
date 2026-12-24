#pragma once
#include "table_sine.hpp"
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>

namespace qwqdsp_oscillator {

/// Sum of N partials exp(i*u) * (r*exp(i*(v+phi)))^k, starting at k=0.
/// Each Tick advances both phases before sampling. Frequencies are nonnegative
/// and partials at or above Nyquist in DDS phase units are excluded.
/// The default unscaled output requires amplitudes representable in float.
/// @tparam Lut Float sine table with a full turn represented by uint32_t.
template<class Lut = TableSine<float>>
class DSF {
public:
    /// RMS normalizes the sum of squared partial amplitudes, assuming distinct frequencies.
    enum class Normalization { None, Peak, RMS };

    /// Set carrier and spacing phases in radians without changing the spectrum.
    void Reset(double phase = 0, double spacing_phase = 0) noexcept {
        carrier_ = Phase(phase);
        spacing_ = Phase(spacing_phase);
    }

    /// Set both frequencies in Hz. The sample rate must be positive.
    void SetFreq(float base, float spacing, float sample_rate) noexcept {
        SetSteps(Step(double(base) / sample_rate), Step(double(spacing) / sample_rate));
    }

    /// Set both angular frequencies in radians per sample.
    void SetOmega(float base, float spacing) noexcept {
        SetSteps(AngularStep(base), AngularStep(spacing));
    }

    void SetW0(float w0) noexcept { SetSteps(AngularStep(w0), spacing_step_); }
    void SetWSpace(float w) noexcept { SetSteps(carrier_step_, AngularStep(w)); }

    /// Request an integer number of partials. Zero produces silence.
    void SetN(uint32_t n) noexcept {
        requested_ = n;
        requested_weight_ = 1;
        UpdatePartialCount();
    }

    /// A fractional part linearly weights the next partial.
    void SetPartialCount(double count) noexcept {
        count = std::clamp(count, 0.0, double(UINT32_MAX));
        requested_ = static_cast<uint32_t>(std::ceil(count));
        requested_weight_ = requested_ ? count - (requested_ - 1) : 1;
        UpdatePartialCount();
    }

    /// Fade the highest partial over one spacing below Nyquist using smoothstep.
    /// Zero spacing disables the fade. FM sidebands are not filtered.
    /// Normalization preserves the fade when only the carrier remains.
    void SetSmoothBandlimit(bool enabled) noexcept {
        smooth_ = enabled;
        UpdatePartialCount();
    }

    /// Effective count including a partially weighted last term.
    uint32_t GetN() const noexcept { return count_; }

    double GetPartialCount() const noexcept {
        return count_ ? count_ - 1 + weight_ : 0;
    }

    /// Negative real factors add pi to the phase difference between partials.
    void SetAmpFactor(float factor, double phase = 0) noexcept {
        SetAmpPhase(phase);
        SetAmpGain(factor);
    }

    void SetAmpPhase(double phase) noexcept { offset_ = Phase(phase); }

    void SetAmpGain(float gain) noexcept {
        sign_phase_ = gain < 0 ? kNyquist : 0;
        double const magnitude = std::abs(gain);
        if (magnitude == magnitude_) return;
        magnitude_ = magnitude;
        reverse_ = magnitude > 1;
        ratio_ = reverse_ ? 1 / magnitude : magnitude;
        UpdatePowers();
    }

    /// Use internal normalization for growing spectra to avoid overflowing the raw sum.
    void SetNormalization(Normalization mode) noexcept {
        mode_ = mode;
        UpdateGains();
    }

    /// Multipliers for unscaled output. May underflow for large growing spectra.
    float PeakGain() const noexcept { return static_cast<float>(peak_ * inverse_scale_); }
    float RmsGain() const noexcept { return static_cast<float>(rms_ * inverse_scale_); }
    float NormalizeGain() const noexcept { return PeakGain(); }

    std::complex<float> Tick() noexcept { return Next<Output::Both>(); }
    float TickReal() noexcept { return Next<Output::Real>(); }
    float TickImag() noexcept { return Next<Output::Imag>(); }

private:
    using Complex = std::complex<float>;
    enum class Output { Both, Real, Imag };
    static constexpr uint32_t kNyquist = 1u << 31;
    static constexpr double kTau = 2 * std::numbers::pi;
    static constexpr double kRadians = kTau / 0x1p32;

    static uint32_t Phase(double angle) noexcept {
        return static_cast<uint32_t>(std::llround(std::remainder(angle, kTau) / kRadians));
    }

    static uint32_t Step(double cycles) noexcept {
        return static_cast<uint32_t>(std::clamp(cycles, 0.0, 0.5) * 0x1p32);
    }

    static uint32_t AngularStep(float w) noexcept {
        return Lut::Omega2PhaseInc(std::clamp(w, 0.0f, std::numbers::pi_v<float>));
    }

    void SetSteps(uint32_t base, uint32_t spacing) noexcept {
        if (carrier_step_ == base && spacing_step_ == spacing) return;
        carrier_step_ = base;
        spacing_step_ = spacing;
        UpdatePartialCount();
    }

    void UpdatePartialCount() noexcept {
        uint32_t const room = kNyquist - carrier_step_;
        uint32_t n = room ? requested_ : 0;
        if (room && spacing_step_)
            n = std::min(n, 1 + (room - 1) / spacing_step_);

        double weight = n == requested_ ? requested_weight_ : 1;
        if (smooth_ && n && spacing_step_) {
            uint32_t const gap = room - (n - 1) * spacing_step_;
            if (gap < spacing_step_) {
                double const t = double(gap) / spacing_step_;
                weight *= t * t * (3 - 2 * t);
            }
        }
        double const first_weight = n == 1 && requested_ == 1 ? requested_weight_ : 1;
        if (count_ == n && weight_ == weight && first_weight_ == first_weight) return;
        first_weight_ = first_weight;
        count_ = n;
        weight_ = weight;
        uint32_t const full = n && weight < 1 ? n - 1 : n;
        if (full_ != full) {
            full_ = full;
            UpdatePowers();
        } else {
            UpdateGains();
        }
    }

    void UpdatePowers() noexcept {
        // Reverse growing series around their highest term. The unscaled
        // multiplier can overflow, but it never enters the normalized path.
        inverse_scale_ = 1;
        if (ratio_ == 1 || !full_) {
            power_ = 1;
            loss_ = 0;
            sum_ = sum_sq_ = full_;
        } else {
            double const exponent = ratio_ ? full_ * std::log(ratio_) : -std::numeric_limits<double>::infinity();
            power_ = std::exp(exponent);
            if (reverse_) inverse_scale_ = full_ == 1 ? 1 : power_ / ratio_;
            loss_ = -std::expm1(exponent);
            sum_ = loss_ / (1 - ratio_);
            sum_sq_ = sum_ * (1 + power_) / (1 + ratio_);
        }
        UpdateGains();
    }

    void UpdateGains() noexcept {
        double const tail = count_ == full_ ? 0 : weight_ * (reverse_ && full_ ? magnitude_ : power_);
        peak_ = count_ ? 1 / (sum_ + tail) : 0;
        rms_ = count_ ? 1 / std::sqrt(sum_sq_ + tail * tail) : 0;
        if (count_ == 1) peak_ = rms_ = 1 / first_weight_;
        double gain = peak_;
        if (mode_ == Normalization::RMS) gain = rms_;
        if (mode_ == Normalization::None)
            gain = inverse_scale_ ? 1 / inverse_scale_ : std::numeric_limits<double>::infinity();
        gain_ = float(gain);
        tail_gain_ = tail ? float(tail * gain) : 0;
    }

    static Complex Unit(uint32_t p) noexcept { return Lut::GetCpx(p); }

    template<Output kOutput>
    static auto Project(Complex z) noexcept {
        if constexpr (kOutput == Output::Real) return z.real();
        else if constexpr (kOutput == Output::Imag) return z.imag();
        else return z;
    }

    template<Output kOutput>
    static auto Wave(uint32_t phase) noexcept {
        if constexpr (kOutput == Output::Real) return Lut::Cosine(phase);
        else if constexpr (kOutput == Output::Imag) return Lut::Sine(phase);
        else return Unit(phase);
    }

    template<Output kOutput>
    auto Dirichlet(uint32_t u, uint32_t v) const noexcept {
        // Retain the extra bit until after halving to preserve the sign across wraps.
        int64_t const step = int32_t(v);
        int64_t const product = int64_t(full_) * step;
        uint32_t const center = u + uint32_t((product - step) >> 1);
        double const half = step * (0.5 * kRadians);
        if (std::abs(half) < 0.015625) {
            double const angle = (product % (1LL << 33)) * (0.5 * kRadians);
            return Wave<kOutput>(center) * float(std::sin(angle) / std::sin(half));
        }
        return Wave<kOutput>(center) * (Lut::Sine(uint32_t(product >> 1)) / Lut::Sine(uint32_t(step >> 1)));
    }

    Complex StableSum(uint32_t u, uint32_t v) const noexcept {
        auto difference = [](double r, double loss, uint32_t phase) {
            double const angle = int32_t(phase) * kRadians;
            double const s = std::sin(angle / 2);
            return std::complex<double>{loss + 2 * r * s * s, -r * std::sin(angle)};
        };
        auto const num = difference(power_, loss_, full_ * v);
        auto const den = difference(ratio_, 1 - ratio_, v);
        return Unit(u) * Complex(num / den);
    }

    template<Output kOutput>
    auto Sum(uint32_t u, uint32_t v) const noexcept {
        if (full_ == 1 || !ratio_) return Wave<kOutput>(u);
        if (!v) return Wave<kOutput>(u) * float(sum_);
        if (ratio_ == 1) return Dirichlet<kOutput>(u, v);
        if (ratio_ > 0.96 && (v < 0x01400000u || -v < 0x01400000u))
            return Project<kOutput>(StableSum(u, v));

        auto const den = 1.0f - float(ratio_) * Unit(v);
        auto const p = Unit(u) - float(power_) * Unit(u + full_ * v);
        float const inv = 1.0f / std::norm(den);
        return Project<kOutput>({(p.real() * den.real() + p.imag() * den.imag()) * inv,
                                 (p.imag() * den.real() - p.real() * den.imag()) * inv});
    }

    template<Output kOutput>
    auto Next() noexcept {
        carrier_ += carrier_step_;
        spacing_ += spacing_step_;
        if (!count_) return Project<kOutput>({});
        uint32_t const v = spacing_ + offset_ + sign_phase_;
        if (!full_) return Wave<kOutput>(carrier_) * tail_gain_;
        auto const sum = reverse_ ? Sum<kOutput>(carrier_ + (full_ - 1) * v, -v)
                                  : Sum<kOutput>(carrier_, v);
        auto result = sum * gain_;
        if (tail_gain_) result += Wave<kOutput>(carrier_ + full_ * v) * tail_gain_;
        return result;
    }

    uint32_t carrier_{}, spacing_{}, carrier_step_{}, spacing_step_{};
    uint32_t offset_{}, sign_phase_{};
    uint32_t requested_{1}, count_{1}, full_{1};
    double requested_weight_{1}, weight_{1}, first_weight_{1};
    double magnitude_{}, ratio_{}, power_{}, loss_{1};
    double sum_{1}, sum_sq_{1}, inverse_scale_{1};
    double peak_{1}, rms_{1};
    float gain_{1}, tail_gain_{};
    bool reverse_{}, smooth_{};
    Normalization mode_{};
};

template<std::size_t kLookupTableFrac = 13>
using DSFClassic = DSF<TableSine<float, kLookupTableFrac>>;

template<std::size_t kLookupTableFrac = 13>
using DSFComplexFactor = DSF<TableSine<float, kLookupTableFrac>>;

} // namespace qwqdsp_oscillator
