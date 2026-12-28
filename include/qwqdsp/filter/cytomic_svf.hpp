#pragma once
#include <array>

namespace qwqdsp_filter {
namespace detail {
template<class T> struct SvfOnePole;
template<class T> struct SvfTwoPole;
} // namespace detail

template<int Order>
class CytomicSvf;

/** @brief One Cytomic integrator per channel. Prepare coefficients once per parameter change. */
template<>
class CytomicSvf<1> {
public:
    struct Coeffs {
        float a, m0, m1;
    };

    template<class T>
    static Coeffs Prepare(detail::SvfOnePole<T> const& p) noexcept {
        return {float(p.g / (1 + p.g)), float(p.hp), float(p.lp - p.hp)};
    }

    void Reset() noexcept { state_ = 0; }

    float Tick(float x, Coeffs const& c) noexcept {
        float const delta = c.a * (x - state_);
        float const lp = state_ + delta;
        state_ = lp + delta;
        return c.m0 * x + c.m1 * lp;
    }
private:
    float state_{};
};

/** @brief Two Cytomic integrators per channel. Coefficients may be shared across channels. */
template<>
class CytomicSvf<2> {
public:
    struct Coeffs {
        float a1, a2, a3, m0, m1, m2;
    };

    /** @brief Integrator coefficients and damping for simultaneous mode outputs. */
    struct ModeCoeffs {
        float a1;
        float a2;
        float a3;
        float k;
    };

    /** @brief Prepare raw modes independently of the design's output mix. */
    template<class T>
    static ModeCoeffs PrepareModes(detail::SvfTwoPole<T> const& p) noexcept {
        auto const a1 = 1 / (1 + p.g * (p.g + p.k));
        auto const a2 = p.g * a1;
        return {float(a1), float(a2), float(p.g * a2), float(p.k)};
    }

    template<class T>
    static Coeffs Prepare(detail::SvfTwoPole<T> const& p) noexcept {
        auto const c = PrepareModes(p);
        // HP = input - k BP - LP.
        return {c.a1, c.a2, c.a3, float(p.hp), float(p.bp - p.k * p.hp), float(p.lp - p.hp)};
    }

    void Reset() noexcept { s1_ = s2_ = 0; }

    float Tick(float x, Coeffs const& c) noexcept {
        auto const [bp, lp] = Integrate(x, c);
        return c.m0 * x + c.m1 * bp + c.m2 * lp;
    }

    /** @return Raw HP, BP and LP signals before the design's output mix. */
    std::array<float, 3> TickModes(float x, ModeCoeffs const& c) noexcept {
        auto const [bp, lp] = Integrate(x, c);
        return {x - c.k * bp - lp, bp, lp};
    }
private:
    template<class C>
    std::array<float, 2> Integrate(float x, C const& c) noexcept {
        float const v3 = x - s2_;
        float const v1 = c.a1 * s1_ + c.a2 * v3;
        float const v2 = s2_ + c.a2 * s1_ + c.a3 * v3;
        s1_ = 2 * v1 - s1_;
        s2_ = 2 * v2 - s2_;
        return {v1, v2};
    }
    float s1_{};
    float s2_{};
};
} // namespace qwqdsp_filter
