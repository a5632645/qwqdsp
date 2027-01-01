#pragma once

#include <array>
#include <cmath>

namespace qwqdsp_filter {

inline float MixMatchedTptSvf2(std::array<float, 3> const& mix, float lp, float bp, float hp) noexcept {
    return mix[0] * lp + mix[1] * bp + mix[2] * hp;
}

namespace detail {

struct SallenKey4PoleOutput {
    float lp4;
    float bp4;
    float hp4;
};

inline double TptLp(double x, double state, double coeff) noexcept {
    return state + coeff * (x - state);
}

inline double TickTptLp(double x, double& state, double coeff) noexcept {
    double const y = TptLp(x, state, coeff);
    state = 2.0 * y - state;
    return y;
}

} // namespace detail

} // namespace qwqdsp_filter
