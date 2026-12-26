#pragma once
#include <array>

namespace qwqdsp_filter::detail {
template<class T> struct SvfTwoPole;

/** @brief Shared state and numerator mixing for non-transposed Sallen-Key filters. */
template<class Kernel>
class SallenKeyFilter {
public:
    using Core = Kernel;

    struct Mix {
        float hp, bp, lp;
    };

    struct Coeffs {
        Core core;
        Mix mix;
    };

    struct ModeCoeffs {
        Core core;
        Mix lp, bp, hp;
    };

    struct Output {
        float lp2, bp2, hp2;
    };

    template<class T>
    static Coeffs Prepare(SvfTwoPole<T> const& p) noexcept {
        return {Core::Prepare(p.g, p.k), GetMix(p)};
    }

    /** @brief Prepare simultaneous LP, BP (peak gain Q) and HP for one cutoff and Q. */
    template<class Design>
    static ModeCoeffs PrepareModes(Design const& design, float wc, float q) noexcept {
        auto const lp = Prepare(design.Lowpass(wc, q));
        return {lp.core, lp.mix, GetMix(design.Bandpass(wc, q)), GetMix(design.Highpass(wc, q))};
    }

    void Reset() noexcept { s1_ = s2_ = 0; }

    /** @return Raw HP, BP and LP before applying the design's numerator. */
    std::array<float, 3> TickModes(float x, Coeffs const& c) noexcept {
        return c.core.Process(x, s1_, s2_);
    }

    float Tick(float x, Coeffs const& c) noexcept {
        return Apply(c.mix, c.core.Process(x, s1_, s2_));
    }

    /** @return All three designed responses from one state update. */
    Output Tick(float x, ModeCoeffs const& c) noexcept {
        auto const modes = c.core.Process(x, s1_, s2_);
        return {Apply(c.lp, modes), Apply(c.bp, modes), Apply(c.hp, modes)};
    }

private:
    template<class T>
    static Mix GetMix(SvfTwoPole<T> const& p) noexcept {
        return {float(p.hp), float(p.bp), float(p.lp)};
    }

    static float Apply(Mix const& mix, std::array<float, 3> const& modes) noexcept {
        return mix.hp * modes[0] + mix.bp * modes[1] + mix.lp * modes[2];
    }

    float s1_{}, s2_{};
};
} // namespace qwqdsp_filter::detail
