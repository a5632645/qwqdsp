#pragma once
#include "../detail/sallen_key_filter.hpp"

namespace qwqdsp_filter {
namespace detail {
struct ZavalishinSallenKeyCore {
    float gain, complement, inv_loop, feedback;

    static ZavalishinSallenKeyCore Prepare(double g, double damping) noexcept {
        double const feedback = 2 - damping;
        double const gain = g / (1 + g);
        double const complement = 1 / (1 + g);
        double const inv_loop = 1 / (1 - feedback * gain * complement);
        return {float(gain), float(complement), float(inv_loop), float(feedback)};
    }

    std::array<float, 3> Process(float x, float& s1, float& s2) const noexcept {
        // Solve v1 = LP(x - feedback * v2) + feedback * v2, v2 = LP(v1).
        float const open_loop = gain * x + complement * s1;
        float const history = complement * s2;
        float const v1 = (open_loop + complement * feedback * history) * inv_loop;
        float const v2 = gain * v1 + history;
        s1 += 2 * gain * (x - feedback * v2 - s1);
        s2 += 2 * gain * (v1 - s2);
        float const bp = v1 - v2;
        return {x - v2 - (2 - feedback) * bp, bp, v2};
    }
};
} // namespace detail

/**
 * @brief Non-transposed Sallen-Key with two TPT one-poles and explicit feedback resolution.
 * @note Accepts second-order BilinearSvfDesign and MatchedSvfDesign prototypes.
 *       Coefficients can be shared across channels. Each Tick advances one sample.
 */
class ZavalishinSallenKey : public detail::SallenKeyFilter<detail::ZavalishinSallenKeyCore> {};
} // namespace qwqdsp_filter
