#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>

namespace vocoder_svf::detail::bell_fit {
struct Band {
    float w1;
    float w2;
};

// Ordered digital edges in Hz, strictly between DC and Nyquist.
// Order indices 0..3 correspond to 4, 8, 16 and 24 poles per Bell.
template<std::size_t Size>
auto Design(std::array<float, Size> const& edges, double fs, int index) noexcept {
    static_assert(Size >= 3);
    constexpr int kBands = int(Size) - 1;
    std::array<Band, kBands> bands{};
    if (index == 0) {
        // N = 4 uses the original analysis band edges.
        constexpr float kTwoPi = 2.0f * std::numbers::pi_v<float>;
        for (int i = 0; i < kBands; ++i) {
            bands[i].w1 = kTwoPi * edges[i] / static_cast<float>(fs);
            bands[i].w2 = kTwoPi * edges[i + 1] / static_cast<float>(fs);
        }
        return bands;
    }
    static constexpr double kFit[3][12] = {
        { // N = 8
            0.925877495346, -0.0869976384612, -0.536614957488, 0.0682948654995,
            -0.0114676097218, -0.00497154064657, 0.530906783697, 0.000929416649339, 0.0845346711344,
            0.19983799909, -0.057864478706, 0.0321959611879,
        },
        { // N = 16
            -0.405537197635, -0.137080113206, 0.480165198426, 0.0639778396572,
            -0.00257541197879, -0.000570256863869, 0.086495474917, 0.000247783156065, 0.0175511635968,
            0.149225350769, -0.0437675979741, 0.0505019281384,
        },
        { // N = 24
            -0.2444398431, -0.127861937362, 0.681096660496, 0.211775040109,
            -0.00120643474372, 0.000158698793146, 0.00446922174061, -3.90617543204e-05, 0.00147431256147,
            0.118954448094, -0.0493702067035, 0.027088629306,
        },
    };
    auto const& p = kFit[index - 1];
    // Log of the prewarped frequency makes the correction independent of Hz units.
    std::array<double, Size> x{};
    std::array<double, kBands> w{};
    for (int i = 0; i <= kBands; ++i) {
        x[i] = std::log(std::tan(std::numbers::pi * edges[i] / fs));
        if (i) w[i - 1] = x[i] - x[i - 1];
    }
    std::array<double, kBands> lower{};
    std::array<double, kBands> upper{};
    for (int i = 0; i < kBands - 1; ++i) {
        double const l = w[i];
        double const r = w[i + 1];
        double const z = (r - l) / (r + l);
        double const b = 2 * l * r / (l + r);
        double const left = std::exp(-i / 1.7);
        double const right = std::exp(-(kBands - 2 - i) / 1.7);
        double const diff = left - right;
        double const sum = left + right;
        // Shift moves the shared boundary, overlap adjusts the gap between Bells.
        double const shift = p[0]*z + p[1]*diff + p[2]*sum*z + p[3]*diff*b;
        double const overlap = p[4] + p[5]*b + p[6]*z*z + p[7]*sum + p[8]*diff*z;
        upper[i] = std::clamp((shift + overlap)*b/l, -0.14, 0.14);
        lower[i+1] = std::clamp((overlap - shift)*b/r, -0.14, 0.14);
        if (i == 0) lower.front() = std::clamp(p[9] + p[10]*l + p[11]*z, 0., 0.65);
        if (i == kBands-2) upper.back() = std::clamp(p[9] + p[10]*r - p[11]*z, 0., 0.65);
    }
    for (int i = 0; i < kBands; ++i) {
        bands[i].w1 = float(2 * std::atan(std::exp(x[i] - w[i]*lower[i])));
        bands[i].w2 = float(2 * std::atan(std::exp(x[i+1] + w[i]*upper[i])));
    }
    return bands;
}
} // namespace vocoder_svf::detail::bell_fit
