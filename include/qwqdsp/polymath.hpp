#pragma once
#include <algorithm>
#include <cmath>
#include <numbers>

namespace qwqdsp::polymath {
/**
 * @brief 最快，最不精确
 * @param x [-pi, pi]
 * @ref https://www.cnblogs.com/sun11086/archive/2009/03/20/1417944.html
 */
template <class T>
static inline constexpr T SinParabola(T x) noexcept {
    constexpr T pi = std::numbers::pi_v<T>;
    constexpr T B = 4 / pi;
    constexpr T C = -4 / (pi * pi);
    T const y = B * x + C * x * std::abs(x);
    constexpr T P = static_cast<T>(0.225);
    return y + P * (y * std::abs(y) - y);
}

/**
 * @brief poly sin approximate from minimax_sine::7. -125.83dB at 7th harmonic
 * @note x from 0.5 is sin, 0 is cos
 * @param x [0.0, 1.0]
 */
static inline constexpr float SinReaktor(float x) noexcept {
    x = std::abs(x - 0.5f) - 0.25f;
    float const x2 = x * x;
    float u = -71.47469428207048f * x2 + 81.39535863002158f;
    u = u * x2 - 41.33894249844385f;
    u = u * x2 + 6.283179406633833f;
    return u * x;
}

/**
 * @param x [0..1]
 * @return [-1..1]
 */
static inline float Triangle(float x) noexcept {
    return 4.0f * std::abs(x - 0.5f) - 1.0f;
}

// ----------------------------------------
// waveshapers
// ----------------------------------------
// -------------------- tanh --------------------
/// C2 soft clipper with unit slope at zero and saturation at +/-3.
static inline constexpr float TanhFast(float x) noexcept {
    x = std::clamp(x, -3.0f, 3.0f);
    float const z = x * x;
    return x * (27.0f + z) / (27.0f + 9.0f * z);
}

/// C2 rational tanh approximation with about 2.11e-4 peak absolute error.
static inline constexpr float Tanh(float x) noexcept {
    constexpr float kLimit = 5.08335828f;
    x = std::clamp(x, -kLimit, kLimit);
    float const z = x * x;
    float const numerator = 1.0f + z * (0.097998778f + z * 0.00055216839f);
    float const denominator = 1.0f + z * (0.430498677f + z * 0.011540656f);
    return x * numerator / denominator;
}

/// C3 soft clipper obtained by integrating (1 - (x / limit)^2)^3.
static inline constexpr float PolySaturate(float x) noexcept {
    constexpr float kLimit = 35.0f / 16.0f;
    x = std::clamp(x, -kLimit, kLimit);
    float const t = x * (1.0f / kLimit);
    float const z = t * t;
    return x * (1.0f + z * (-1.0f + z * (0.6f - z * (1.0f / 7.0f))));
}

// -------------------- arctan --------------------
/**
 * @brief Arctangent approximation with unit slope at zero.
 * @ref https://math.stackexchange.com/questions/490652/about-a-function-approximating-the-arctanx
 * @return Approximate angle in radians.
 */
static inline float ArctanFast(float x) noexcept {
    constexpr float m = 16 / std::numbers::pi_v<float>;
    constexpr float m2 = m * m;
    return 8 * x / (3 + std::sqrt(25 + m2 * x * x));
}

static inline float ParabolaWaveshape(float x) noexcept {
    x = std::clamp(x, -2.0f, 2.0f);
    return x * (1.0f - std::abs(x) * 0.25f);
}

static inline float UnboundSaturate(float x) noexcept {
    return 2.0f * x / (1.0f + std::sqrt(1.0f + 4.0f * std::abs(x)));
}

static inline float HardClip(float x) noexcept {
    return std::clamp(x, -1.0f, 1.0f);
}

static inline float UnknowWaveshape(float x) noexcept {
    return x / (1.0f + std::abs(x));
}

static inline float AlgebraicWaveshaper(float x) noexcept {
    return x / std::sqrt(1 + x * x);
}
} // namespace qwqdsp::polymath
