#pragma once
#include <array>

namespace qwqdsp_filter {
namespace detail {
template<class T> struct SvfOnePole;
template<class T> struct SvfTwoPole;
} // namespace detail

template<int Order>
class TptSvf;

/** @brief One TPT integrator per channel. Prepare coefficients once per parameter change. */
template<>
class TptSvf<1> {
public:
    struct Coeffs {
        float g, d, hp, lp;
    };

    template<class T>
    static Coeffs Prepare(detail::SvfOnePole<T> const& p) noexcept {
        return {float(p.g), float(1 / (1 + p.g)), float(p.hp), float(p.lp)};
    }

    void Reset() noexcept { state_ = 0; }

    float Tick(float x, Coeffs const& c) noexcept {
        float const hp = (x - state_) * c.d;
        float const delta = c.g * hp;
        float const lp = state_ + delta;
        state_ = lp + delta;
        return c.hp * hp + c.lp * lp;
    }
private:
    float state_{};
};

/** @brief Two TPT integrators per channel. Coefficients may be shared across channels. */
template<>
class TptSvf<2> {
public:
    struct Coeffs {
        float g, g1, d, lp, bp, hp;
    };

    template<class T>
    static Coeffs Prepare(detail::SvfTwoPole<T> const& p) noexcept {
        auto const g1 = p.g + p.k;
        return {float(p.g), float(g1), float(1 / (1 + p.g * g1)), float(p.lp), float(p.bp), float(p.hp)};
    }

    void Reset() noexcept { s1_ = s2_ = 0; }

    /** @return Raw HP, BP and LP signals before the design's output mix. */
    std::array<float, 3> TickModes(float x, Coeffs const& c) noexcept {
        float const hp = (x - c.g1 * s1_ - s2_) * c.d;
        float const v1 = c.g * hp;
        float const bp = v1 + s1_;
        float const v2 = c.g * bp;
        float const lp = v2 + s2_;
        s1_ = bp + v1;
        s2_ = lp + v2;
        return {hp, bp, lp};
    }

    float Tick(float x, Coeffs const& c) noexcept {
        auto const [hp, bp, lp] = TickModes(x, c);
        return c.hp * hp + c.bp * bp + c.lp * lp;
    }
private:
    float s1_{}, s2_{};
};
} // namespace qwqdsp_filter
