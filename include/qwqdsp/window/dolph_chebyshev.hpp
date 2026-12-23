#pragma once
#include <cassert>
#include <cmath>
#include <complex>
#include <cstddef>
#include <numbers>
#include <span>
#include <vector>

namespace qwqdsp_window {
/**
 * @brief Dolph-Chebyshev window, optimal mainlobe width for an equiripple sidelobe level
 * @ref F. J. Harris, "On the use of windows for harmonic analysis with the DFT", Proc. IEEE, 1978
 */
struct DolphChebyshev {
    // Half mainlobe width in DFT bins, f = width / N
    static float MainLobeWidth(float side_lobe, size_t N) noexcept {
        double const beta = Beta(side_lobe, N);
        return static_cast<float>(static_cast<double>(N) * std::acos(1.0 / beta) / std::numbers::pi);
    }
    static constexpr float kSidelobeRolloff = 0.0f;

    /**
     * @param side_lobe sidelobe attenuation in dB, >0
     * @param N symmetric window length
     */
    static double Beta(float side_lobe, size_t N) noexcept {
        assert(side_lobe > 0.0f);
        double const ratio = std::pow(10.0, static_cast<double>(side_lobe) / 20.0);
        if (N < 2) {
            return ratio;
        }
        return std::cosh(std::acosh(ratio) / static_cast<double>(N - 1));
    }

    static void Window(std::span<float> x, float side_lobe, bool for_analyze_not_fir) noexcept {
        Generate<false>(x, side_lobe, for_analyze_not_fir);
    }

    static void ApplyWindow(std::span<float> x, float side_lobe, bool for_analyze_not_fir) noexcept {
        Generate<true>(x, side_lobe, for_analyze_not_fir);
    }

private:
    template <bool multiply>
    static void Generate(std::span<float> x, float side_lobe, bool for_analyze_not_fir) noexcept {
        const size_t N = x.size();
        if (N == 0) {
            return;
        }
        if (N == 1) {
            if constexpr (!multiply) {
                x[0] = 1.0f;
            }
            return;
        }
        assert(side_lobe > 0.0f);

        // A periodic window of length N is a symmetric window of length N+1 with the last sample dropped.
        const size_t M = for_analyze_not_fir ? N + 1 : N;
        const size_t order = M - 1;
        const double ratio = std::pow(10.0, static_cast<double>(side_lobe) / 20.0);
        const double beta = std::cosh(std::acosh(ratio) / static_cast<double>(order));
        const double order_d = static_cast<double>(order);
        const double M_d = static_cast<double>(M);
        constexpr double kPi = std::numbers::pi;

        auto const cheb = [order, order_d, ratio](double v) noexcept -> double {
            if (v > 1.0) {
                return std::cosh(order_d * std::acosh(v)) / ratio;
            }
            if (v < -1.0) {
                double const sign = (order & 1) ? -1.0 : 1.0;
                return sign * std::cosh(order_d * std::acosh(-v)) / ratio;
            }
            return std::cos(order_d * std::acos(v)) / ratio;
        };

        const size_t K = (M - 1) / 2;
        std::vector<double> p(K + 1);
        p[0] = 1.0;
        for (size_t k = 1; k <= K; ++k) {
            p[k] = cheb(beta * std::cos(kPi * static_cast<double>(k) / M_d));
        }

        const bool odd = (M & 1) != 0;
        auto const half = [&](size_t d) noexcept -> double {
            double sum = p[0];
            if (K == 0) {
                return sum;
            }
            double const base = odd
                ? (2.0 * kPi * static_cast<double>(d) / M_d)
                : (kPi * (1.0 - 2.0 * static_cast<double>(d)) / M_d);
            std::complex<double> const step{std::cos(base), std::sin(base)};
            std::complex<double> z = step;
            for (size_t k = 1; k <= K; ++k) {
                sum += 2.0 * p[k] * z.real();
                z *= step;
            }
            return sum;
        };

        const size_t d_first = odd ? 0 : 1;
        const size_t d_last = M / 2;
        std::vector<double> h(d_last - d_first + 1);
        double peak = 0.0;
        for (size_t d = d_first; d <= d_last; ++d) {
            double const value = half(d);
            h[d - d_first] = value;
            if (d == d_first || value > peak) {
                peak = value;
            }
        }
        for (size_t d = d_first; d <= d_last; ++d) {
            float const value = static_cast<float>(h[d - d_first] / peak);
            size_t left;
            size_t right;
            if (odd) {
                left = M / 2 - d;
                right = M / 2 + d;
            }
            else {
                left = M / 2 - d;
                right = M / 2 - 1 + d;
            }
            auto const write = [&x, N, value](size_t index) noexcept {
                if (index >= N) {
                    return;
                }
                if constexpr (multiply) {
                    x[index] *= value;
                }
                else {
                    x[index] = value;
                }
            };
            write(left);
            if (right != left) {
                write(right);
            }
        }
    }
};
} // namespace qwqdsp_window
