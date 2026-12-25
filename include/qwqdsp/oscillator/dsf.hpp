#pragma once
#include "table_sine_v3.hpp"
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>

namespace qwqdsp_oscillator {
namespace dsf_detail {
using Complex = std::complex<double>;

inline double Radians(uint32_t phase) noexcept {
    return static_cast<int32_t>(phase) * (std::numbers::pi / 2147483648.0);
}

// Real coefficients give an even magnitude response. Refine competing maxima
// on [0, pi] using the same wrapping phase representation as the oscillator.
template<class Response>
float PeakGain(uint32_t n, Response response, uint32_t seed = 0) noexcept {
    constexpr uint64_t kPi = 1ull << 31;
    uint64_t const steps = std::clamp<uint64_t>(12ull * n, 64, 65536);
    auto power = [&](uint32_t phase) { return std::norm(response(phase)); };
    double best = power(seed);
    auto refine = [&](uint32_t lo, uint32_t hi) {
        while (hi - lo > 3) {
            uint32_t const delta = (hi - lo) / 3;
            double const left = power(lo + delta);
            double const right = power(hi - delta);
            best = std::max({best, left, right});
            if (left < right)
                lo += delta;
            else
                hi -= delta;
        }
    };

    double prev = power(0);
    double mid = power(kPi / steps);
    best = std::max({best, prev, mid});
    for (uint64_t i = 2; i <= steps; ++i) {
        double const next = power(i * kPi / steps);
        best = std::max(best, next);
        // Skip flat regions and lobes well below the best sampled peak.
        if (mid - prev > 1e-13 * best && mid >= next && mid >= 0.98 * best)
            refine((i - 2) * kPi / steps, i * kPi / steps);
        prev = mid;
        mid = next;
    }
    if (best == 0)
        return 1;
    return static_cast<float>(std::min(1.0 / std::sqrt(best), static_cast<double>(std::numeric_limits<float>::max())));
}

struct Geometric {
    double radius{};
    double power{};

    void Update(uint32_t n) noexcept {
        power = std::pow(radius, n);
    }

    float Gain(uint32_t n) const noexcept {
        if (radius == 1.0)
            return 1.0f / static_cast<float>(n);
        return static_cast<float>((1.0 - radius) / (1.0 - power));
    }

    template<class Table>
    std::complex<float> Sum(uint32_t phase, uint32_t n) const noexcept {
        if (radius == 1.0) [[unlikely]] {
            if (phase == 0)
                return {static_cast<float>(n), 0};
            double const half = Radians(phase) * 0.5;
            auto const center = static_cast<int64_t>(static_cast<int32_t>(phase)) * (n - 1) / 2;
            return Table::GetCpx(static_cast<uint32_t>(center))
                * static_cast<float>(std::sin(n * half) / std::sin(half));
        }
        // Avoid cancellation in both differences near the removable singularity.
        if (radius > 0.99 && std::abs(Radians(phase)) < 0.01) {
            auto const top = 1.0 - std::polar(power, Radians(n * phase));
            auto const bottom = 1.0 - std::polar(radius, Radians(phase));
            return static_cast<std::complex<float>>(top / bottom);
        }
        return (1.0f - static_cast<float>(power) * Table::GetCpx(n * phase))
            / (1.0f - static_cast<float>(radius) * Table::GetCpx(phase));
    }
};

template<size_t kBits, class Shape>
class Oscillator {
protected:
    using Table = TableSine<float, kBits, CubicInterpolation>;
    Shape shape_{};
    uint32_t n_{1};
    uint32_t phase_{};

    void UpdateShape() noexcept {
        shape_.Update(n_);
        gain_ = 0;
    }

    std::complex<float> Advance() noexcept {
        phase_ += spacing_;
        carrier_ += increment_;
        return Table::GetCpx(carrier_);
    }

public:
    /** Reset both phase accumulators without changing the spectrum. */
    void Reset() noexcept {
        phase_ = carrier_ = 0;
    }

    /** @param w0 Carrier frequency in radians per sample, in [0, pi]. */
    void SetW0(float w0) noexcept {
        increment_ = Table::Omega2PhaseInc(w0);
        UpdateCount();
    }

    /** @param w Partial spacing in radians per sample, in [0, pi]. */
    void SetWSpace(float w) noexcept {
        spacing_ = Table::Omega2PhaseInc(w);
        UpdateCount();
    }

    /** @param n Requested number of partials including the carrier. */
    void SetN(uint32_t n) noexcept {
        requested_ = std::max(n, uint32_t{1});
        UpdateCount();
    }

    /** @param a Pole radius, clamped to [0, 1]. */
    void SetAmpFactor(float a) noexcept {
        shape_.radius = std::clamp(a, 0.0f, 1.0f);
        UpdateShape();
    }

    /**
     * Reciprocal peak magnitude over all spacing phases for the active partials.
     * Returns unity for silence. Non-geometric shapes use a numerical search
     * cached until the spectrum changes. Call after parameter edits, outside Tick().
     */
    float NormalizeGain() const noexcept {
        if (gain_ == 0)
            gain_ = shape_.Gain(n_);
        return gain_;
    }

private:
    mutable float gain_{};

    void UpdateCount() noexcept {
        // Count the carrier and include a partial exactly at Nyquist.
        uint32_t count = requested_;
        if (spacing_ != 0)
            count = std::min(count, 1u + (0x80000000u - increment_) / spacing_);
        if (count != n_) {
            n_ = count;
            UpdateShape();
        }
    }

    uint32_t requested_{1};
    uint32_t carrier_{};
    uint32_t increment_{};
    uint32_t spacing_{};
};
} // namespace dsf_detail

/** Finite geometric spectrum with partial weights a^k. */
template<size_t kLookupTableFrac = 13>
class DSFClassic : public dsf_detail::Oscillator<kLookupTableFrac, dsf_detail::Geometric> {
    using Base = dsf_detail::Oscillator<kLookupTableFrac, dsf_detail::Geometric>;
public:
    /** Advance one sample and return the complex sum. */
    std::complex<float> Tick() noexcept {
        auto const carrier = this->Advance();
        return carrier * this->shape_.template Sum<typename Base::Table>(this->phase_, this->n_);
    }
};

namespace dsf_detail {
struct FirstOrderAllpass : Geometric {
    void Update(uint32_t n) noexcept {
        Geometric::Update(n - 1);
    }

    float Gain(uint32_t n) const noexcept {
        if (radius == 1 || power == 0)
            return 1;
        return PeakGain(n, [&](uint32_t phase) {
            auto const y = std::polar(1.0, Radians(phase));
            auto const tail = 1.0 - std::polar(power, Radians((n - 1) * phase));
            return (1 - radius * radius) * y * tail / (1.0 - radius * y) - radius;
        });
    }
};
} // namespace dsf_detail

/** First N impulse coefficients of (y - r) / (1 - r y). Truncation changes the modulus. */
template<size_t kLookupTableFrac = 13>
class DSFOnePoleAllpass : public dsf_detail::Oscillator<kLookupTableFrac, dsf_detail::FirstOrderAllpass> {
    using Base = dsf_detail::Oscillator<kLookupTableFrac, dsf_detail::FirstOrderAllpass>;
    using Table = typename Base::Table;
public:
    /** Advance one sample and return the truncated allpass response times the carrier. */
    std::complex<float> Tick() noexcept {
        auto const carrier = this->Advance();
        auto const& s = this->shape_;
        float const r = static_cast<float>(s.radius);
        if (this->n_ == 1 || r == 1)
            return -r * carrier;
        auto const tail = s.template Sum<Table>(this->phase_, this->n_ - 1);
        return carrier * (static_cast<float>(1 - s.radius * s.radius) * Table::GetCpx(this->phase_) * tail - r);
    }
};

namespace dsf_detail {
// Sum a^i b^j for i+j < n without dividing by a small denominator.
// Split a triangle of size 2m into a square and two triangles of size m.
inline Complex Triangle(Complex a, Complex b, uint32_t n) noexcept {
    Complex sum{}, ga{}, gb{};
    Complex pa = 1, pb = 1;
    for (uint32_t bit = 0x80000000u; bit; bit >>= 1) {
        sum = (pa + pb) * sum + ga * gb;
        ga *= 1.0 + pa;
        gb *= 1.0 + pb;
        pa *= pa;
        pb *= pb;
        if (n & bit) {
            ga += pa;
            gb += pb;
            sum = a * sum + gb;
            pa *= a;
            pb *= b;
        }
    }
    return sum;
}

enum class SecondOrderType { TwoPole, DampedCos, DampedSin, Allpass };

template<SecondOrderType kType>
struct SecondOrder {
    static constexpr bool kAllpass = kType == SecondOrderType::Allpass;
    static constexpr bool kCos = kType == SecondOrderType::DampedCos;
    static constexpr bool kSin = kType == SecondOrderType::DampedSin;
    double b0{kSin || kAllpass ? 0.0 : 1.0};
    double b1{};
    double radius{};
    double angle{};
    double d1{};
    double d2{};
    double tail{};
    double next{};

    double Impulse(uint32_t k) const noexcept {
        double const m = k + 1.0;
        double const theta = std::min(angle, std::numbers::pi - angle);
        double const scale = theta == 0 ? m : std::sin(m * theta) / std::sin(theta);
        double const value = std::pow(radius, k) * scale;
        return angle > std::numbers::pi / 2 && (k & 1) ? -value : value;
    }

    void Update(uint32_t n) noexcept {
        d1 = -2 * radius * std::cos(angle);
        d2 = radius * radius;
        if constexpr (kCos)
            b1 = d1 * 0.5;
        if constexpr (kSin)
            b1 = angle == std::numbers::pi ? 0.0 : radius * std::sin(angle);
        if constexpr (kAllpass) {
            b0 = d2;
            b1 = d1;
        }
        if (n < 3)
            return;
        // Multiplying the truncated series by the denominator leaves two boundary terms.
        double const last = Impulse(n - 1);
        double const prev = Impulse(n - 2);
        // tail = -h[n], next = d2 * h[n-1] for the selected numerator.
        tail = b0 * (d1 * last + d2 * prev) - b1 * last;
        next = d2 * (b0 * last + b1 * prev);
        if constexpr (kAllpass) {
            tail -= prev;
            next += d2 * Impulse(n - 3);
        }
    }

    float Gain(uint32_t n) const noexcept {
        if (kAllpass && n >= 3 && (radius == 1 || (tail == 0 && next == 0)))
            return 1;
        struct ExactPhase {
            static Complex GetCpx(uint32_t phase) noexcept {
                return std::polar(1.0, Radians(phase));
            }
        };
        auto const seed = static_cast<uint32_t>(angle * (2147483648.0 / std::numbers::pi));
        return PeakGain(n, [&](uint32_t phase) {
            return Sum<ExactPhase>(phase, n);
        }, seed);
    }

    template<class Table>
    Complex Sum(uint32_t phase, uint32_t n) const noexcept {
        Complex const y = Table::GetCpx(phase);
        if (n <= 2) {
            return n == 1 ? Complex{b0} : b0 + (b1 - d1 * b0) * y;
        }
        if (kSin && b1 == 0)
            return 0;
        if (kAllpass && radius == 1)
            return 1;
        // Divide numerator and denominator by y to avoid computing y^2.
        Complex const den{(1 + d2) * y.real() + d1, (d2 - 1) * y.imag()};
        if (std::norm(den) < 1e-10) [[unlikely]] {
            double const phi = Radians(phase);
            auto const a = std::polar(radius, phi + angle);
            auto const b = std::polar(radius, phi - angle);
            if constexpr (kSin)
                return b1 * std::polar(1.0, phi) * Triangle(a, b, n - 1);
            auto const h = Triangle(a, b, n);
            if constexpr (kCos)
                return h + b1 * std::polar(1.0, phi) * Triangle(a, b, n - 1);
            if constexpr (kAllpass)
                return 1.0 + (1 - d2) * (std::polar(1.0, 2 * phi) * Triangle(a, b, n - 2) - h);
            return h;
        }
        Complex const num = kAllpass ? std::conj(den) : b0 * std::conj(y) + b1;
        return (num + Table::GetCpx(n * phase) * (tail * std::conj(y) + next)) / den;
    }
};

template<size_t kBits, SecondOrderType kType>
class PolePair : public Oscillator<kBits, SecondOrder<kType>> {
public:
    /** @param angle Conjugate pole angle in radians, clamped to [0, pi]. */
    void SetPoleAngle(float angle) noexcept {
        this->shape_.angle = std::clamp(static_cast<double>(angle), 0.0, std::numbers::pi);
        this->UpdateShape();
    }

    /** Advance one sample and return the carrier times the finite response. */
    std::complex<float> Tick() noexcept {
        auto const carrier = this->Advance();
        auto const sum = this->shape_.template Sum<TableSineV3<double, kBits>>(this->phase_, this->n_);
        return carrier * static_cast<std::complex<float>>(sum);
    }
};
} // namespace dsf_detail

/** Finite spectrum with real partial weights r^k cos(k angle). */
template<size_t kLookupTableFrac = 13>
using DSFDampedCos = dsf_detail::PolePair<kLookupTableFrac, dsf_detail::SecondOrderType::DampedCos>;

/** Finite spectrum with real partial weights r^k sin(k angle). The carrier has zero weight. */
template<size_t kLookupTableFrac = 13>
using DSFDampedSin = dsf_detail::PolePair<kLookupTableFrac, dsf_detail::SecondOrderType::DampedSin>;

/** First N coefficients of 1 / (1 - 2 r cos(angle) y + r^2 y^2). */
template<size_t kLookupTableFrac = 13>
using DSFTwoPole = dsf_detail::PolePair<kLookupTableFrac, dsf_detail::SecondOrderType::TwoPole>;

/** First N coefficients of the conjugate-pole allpass. Truncation changes the modulus. */
template<size_t kLookupTableFrac = 13>
using DSFTwoPoleAllpass = dsf_detail::PolePair<kLookupTableFrac, dsf_detail::SecondOrderType::Allpass>;

} // namespace qwqdsp_oscillator
