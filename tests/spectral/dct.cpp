#include <qwqdsp/spectral/backend/fft_dct.hpp>
#include <qwqdsp/spectral/dct.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <iostream>
#include <numbers>
#include <random>
#include <span>
#include <string_view>
#include <vector>

namespace {
int g_failures = 0;

void Check(bool ok, std::string_view what, double got, double limit) {
    if (!ok) {
        ++g_failures;
        std::cout << std::format("  FAIL {}: got {:.3e}, limit {:.3e}\n", what, got, limit);
    }
}

std::vector<float> RandomSignal(size_t n, uint32_t seed) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<float> dist(-1.0f, 1.0f);
    std::vector<float> x(n);
    for (auto& v : x) {
        v = dist(rng);
    }
    return x;
}

std::vector<double> RefDct2(const std::vector<float>& x) {
    constexpr double kPi = std::numbers::pi_v<double>;
    size_t const n = x.size();
    std::vector<double> y(n);
    for (size_t k = 0; k < n; ++k) {
        double sum = 0.0;
        for (size_t i = 0; i < n; ++i) {
            sum += x[i] * std::cos(kPi * static_cast<double>(k) * (static_cast<double>(i) + 0.5)
                                   / static_cast<double>(n));
        }
        y[k] = sum;
    }
    return y;
}

std::vector<double> RefDct3(const std::vector<float>& x) {
    constexpr double kPi = std::numbers::pi_v<double>;
    size_t const n = x.size();
    std::vector<double> y(n);
    for (size_t k = 0; k < n; ++k) {
        double sum = 0.5 * x[0];
        for (size_t i = 1; i < n; ++i) {
            sum += x[i] * std::cos(kPi * static_cast<double>(i) * (static_cast<double>(k) + 0.5)
                                   / static_cast<double>(n));
        }
        y[k] = sum;
    }
    return y;
}

std::vector<double> RefDct4(const std::vector<float>& x) {
    constexpr double kPi = std::numbers::pi_v<double>;
    size_t const n = x.size();
    std::vector<double> y(n);
    for (size_t k = 0; k < n; ++k) {
        double sum = 0.0;
        for (size_t i = 0; i < n; ++i) {
            sum += x[i] * std::cos(kPi * (static_cast<double>(i) + 0.5) * (static_cast<double>(k) + 0.5)
                                   / static_cast<double>(n));
        }
        y[k] = sum;
    }
    return y;
}

template <class T>
void CallDct2(T& t, const float* in, float* out, size_t n) {
    if constexpr (requires { t.Dct2(std::span<const float>{in, n}, std::span<float>{out, n}); }) {
        t.Dct2(std::span<const float>{in, n}, std::span<float>{out, n});
    }
    else {
        t.Dct2(in, out);
    }
}

template <class T>
void CallDct3(T& t, const float* in, float* out, size_t n) {
    if constexpr (requires { t.Dct3(std::span<const float>{in, n}, std::span<float>{out, n}); }) {
        t.Dct3(std::span<const float>{in, n}, std::span<float>{out, n});
    }
    else {
        t.Dct3(in, out);
    }
}

template <class T>
void CallDct4(T& t, const float* in, float* out, size_t n) {
    if constexpr (requires { t.Dct4(std::span<const float>{in, n}, std::span<float>{out, n}); }) {
        t.Dct4(std::span<const float>{in, n}, std::span<float>{out, n});
    }
    else {
        t.Dct4(in, out);
    }
}

template <class Transform>
void CheckTransform(std::string_view name, Transform& transform, size_t n) {
    auto const x = RandomSignal(n, static_cast<uint32_t>(n * 131 + 7));
    auto const r2 = RefDct2(x);
    auto const r3 = RefDct3(x);
    auto const r4 = RefDct4(x);

    auto check = [&](std::string_view what, auto const& call, const std::vector<double>& ref) {
        std::vector<float> y(n);
        call(x.data(), y.data());
        double err = 0.0;
        double limit = 0.0;
        for (size_t i = 0; i < n; ++i) {
            err = std::max(err, std::abs(static_cast<double>(y[i]) - ref[i]));
            limit = std::max(limit, std::abs(ref[i]));
        }
        double const tol = 3e-4 * (1.0 + limit);
        Check(err <= tol, std::format("{} size={} {}", name, n, what), err, tol);
        return y;
    };
    check("Dct2", [&](const float* in, float* out) { CallDct2(transform, in, out, n); }, r2);
    check("Dct3", [&](const float* in, float* out) { CallDct3(transform, in, out, n); }, r3);
    check("Dct4", [&](const float* in, float* out) { CallDct4(transform, in, out, n); }, r4);

    {
        std::vector<float> y(n);
        CallDct2(transform, x.data(), y.data(), n);
        std::vector<float> inplace = x;
        CallDct2(transform, inplace.data(), inplace.data(), n);
        double err = 0.0;
        for (size_t i = 0; i < n; ++i) {
            err = std::max(err, static_cast<double>(std::abs(inplace[i] - y[i])));
        }
        Check(err < 1e-5, std::format("{} size={} Dct2 原位", name, n), err, 1e-5);
    }

    {
        std::vector<float> y2(n);
        std::vector<float> x2(n);
        CallDct2(transform, x.data(), y2.data(), n);
        CallDct3(transform, y2.data(), x2.data(), n);
        double err = 0.0;
        for (size_t i = 0; i < n; ++i) {
            err = std::max(err, static_cast<double>(std::abs(x2[i] - static_cast<float>(n) * 0.5f * x[i])));
        }
        Check(err < 2e-3f * (1.0f + static_cast<float>(n)), std::format("{} size={} Dct3(Dct2)", name, n), err,
              2e-3f * (1.0f + static_cast<float>(n)));
    }

    {
        std::vector<float> y4(n);
        std::vector<float> x4(n);
        CallDct4(transform, x.data(), y4.data(), n);
        CallDct4(transform, y4.data(), x4.data(), n);
        double err = 0.0;
        for (size_t i = 0; i < n; ++i) {
            err = std::max(err, static_cast<double>(std::abs(x4[i] - static_cast<float>(n) * 0.5f * x[i])));
        }
        Check(err < 2e-3f * (1.0f + static_cast<float>(n)), std::format("{} size={} Dct4(Dct4)", name, n), err,
              2e-3f * (1.0f + static_cast<float>(n)));
    }
}
} // namespace

int main() {
    for (size_t n : {size_t{2}, size_t{4}, size_t{8}, size_t{16}, size_t{32}, size_t{64}, size_t{128}}) {
        {
            qwqdsp_spectral::DCT dct;
            dct.Init(n);
            if (dct.Size() != n) {
                ++g_failures;
                std::cout << std::format("  FAIL DCT::Size size={}\n", n);
            }
            CheckTransform("DCT", dct, n);
        }
        {
            qwqdsp_spectral::FftDCT dct;
            dct.Init(n);
            CheckTransform("FftDCT", dct, n);
        }
    }

    if (g_failures != 0) {
        std::cout << std::format("{} failure(s)\n", g_failures);
        return 1;
    }
    std::cout << "PASS\n";
    return 0;
}
