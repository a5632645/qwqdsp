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
/**
 * 12.071x cycle
 * @ref https://math.stackexchange.com/questions/107292/rapid-approximation-of-tanhx
 * @param x [-5,+5] have a error less than -80dB
 */
static inline constexpr float TanhSlow(float x) noexcept {
    float x2 = x * x;
    float a = x * (135135.0f + x2 * (17325.0f + x2 * (378.0f + x2)));
    float b = 135135.0f + x2 * (62370.0f + x2 * (3150.0f + x2 * 28.0f));
    return a / b;
}

/**
 * 7.757x cycle
 * @ref https://math.stackexchange.com/questions/107292/rapid-approximation-of-tanhx
 * @param x [-1,+1] have a error less than -70dB
 */
static inline constexpr float TanhFastest(float x) noexcept {
    float x2 = x * x;
    return x / (1 + x2 / (3 + x2 * 0.2f));
}

/**
 * 10.918x cycle
 * @ref https://math.stackexchange.com/questions/107292/rapid-approximation-of-tanhx
 * @param x [-5.5,+5.5] have a error less than -70dB
 */
static inline constexpr float TanhFast(float x) noexcept {
    float x2 = x * x;
    float x4 = x2 * x2;
    float x6 = x4 * x2;
    float up = x * (10 + x2) * (60 + x2);
    float down = 600 + 270 * x2 + 11 * x4 + x6 / 24;
    return up / down;
}

// -------------------- arctan --------------------
/**
 * 8.122x cycle -Ofast, slower than Pade -O2
 * @ref https://math.stackexchange.com/questions/490652/about-a-function-approximating-the-arctanx
 * @param x a peak -40dB erro at 3.1
 */
static inline float ArctanFast(float x) noexcept {
    constexpr float m = 16 / std::numbers::pi_v<float>;
    constexpr float m2 = m * m;
    return 8 * x / (3 + std::sqrt(25 + m2 * x * x));
}

/**
 * 9.064x cycle
 * @ref https://pmc.ncbi.nlm.nih.gov/articles/PMC5285437/
 * @param x [-1,1] have a error less than -59dB
 * @note 这个函数不是发散而是有界的,inf趋近于0
 *       最大值 (2.64575, 1.1024)
 */
static inline constexpr float ArctanPade(float x) noexcept {
    float x2 = x * x;
    float x3 = x2 * x;
    float x4 = x2 * x2;
    return (55 * x3 + 105 * x) / (9 * x4 + 90 * x2 + 105);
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
