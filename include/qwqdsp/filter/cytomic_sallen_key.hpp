#pragma once
#include "detail/sallen_key_filter.hpp"

namespace qwqdsp_filter {
namespace detail {
struct CytomicSallenKeyCore {
    float a1, a2, a3, a4, a5, feedback;

    static CytomicSallenKeyCore Prepare(double g, double damping) noexcept {
        double const feedback = 2 - damping;
        double const h = 1 + g;
        double const d = 1 / (1 + g * (g + damping));
        return {float(feedback * d), float(h * d), float(g * h * d),
                float(1 / h), float(g / h), float(feedback)};
    }

    std::array<float, 3> Process(float x, float& s1, float& s2) const noexcept {
        float const v1 = a1 * s2 + a2 * s1 + a3 * x;
        float const v2 = a4 * s2 + a5 * v1;
        s1 = 2 * (v1 - feedback * v2) - s1;
        s2 = 2 * v2 - s2;
        float const bp = v1 - v2;
        return {x - v2 - (2 - feedback) * bp, bp, v2};
    }
};
} // namespace detail

/**
 * @brief Non-transposed Sallen-Key using Cytomic's SkfLinearTrapOptimised2, page 3.
 * @note Accepts second-order BilinearSvfDesign and MatchedSvfDesign prototypes.
 *       Coefficients can be shared across channels. Each Tick advances one sample.
 */
class CytomicSallenKey : public detail::SallenKeyFilter<detail::CytomicSallenKeyCore> {};
} // namespace qwqdsp_filter
