#include <qwqdsp/adaptive/warped_burg_lp.hpp>
#include <array>
#include <cmath>
#include <complex>
#include <numbers>
#include <iostream>
#include <limits>
#include <random>

using qwqdsp_adaptive::WarpedBurgLP;

int main() {
    std::mt19937 rng(42);
    std::uniform_real_distribution<float> random(-1, 1);
    std::array<float, 1024> input{};
    std::array<float, 18> reflection{};
    WarpedBurgLP::AnalyzeBlock(input, reflection, 0.0f);
    for (auto k : reflection) {
        if (k != 0) return 1;
    }

    // A low-energy frame distinguishes a positive ridge from an unregularized fit.
    auto check_ridge = [](float expected, float ridge = WarpedBurgLP::kDefaultRidge) {
        std::array<float, 2> frame{0.01f, 0.01f};
        std::array<float, 1> k{};
        WarpedBurgLP::AnalyzeBlock(frame, k, 0.0f, ridge);
        return std::abs(k[0] - expected) < 1e-6f;
    };
    if (!check_ridge(-0.5f)) return 7;
    if (!check_ridge(-0.4f, 2e-4f)) return 8;
    for (float invalid : {0.0f, -1.0f, std::numeric_limits<float>::quiet_NaN(),
                          std::numeric_limits<float>::infinity()}) {
        if (!check_ridge(-0.5f, invalid)) return 9;
    }

    WarpedBurgLP burg;
    burg.Init(reflection.size());
    std::array<float, 1024> scratch{};
    float peak = 0;
    static constexpr std::array kWarps{
        WarpedBurgLP::kWarpLinear, WarpedBurgLP::kWarpMel, WarpedBurgLP::kWarpErb,
        WarpedBurgLP::kWarpLog, -0.75f, 0.6f, -0.9f
    };
    // Compare the complex lattice response against the explicit LPC polynomial.
    static constexpr std::array kReflection{0.5f, -0.25f, 0.125f, -0.375f};
    std::array<float, kReflection.size()+1> coeff{}, reverse{};
    qwqdsp_adaptive::BurgLP::Lattice2Tf_KeepK(kReflection, coeff, reverse);
    for (float a : kWarps) {
        for (int bin = 0; bin <= 512; ++bin) {
            double const freq = bin * 24000.0 / 512;
            auto const q = std::polar(1.0, -2.0 * std::numbers::pi * freq / 48000.0);
            auto const delay = (double(a) + q) / (1.0 + double(a) * q);
            std::complex<double> denominator{}, power{1.0};
            for (double c : coeff) {
                denominator += c * power;
                power *= delay;
            }
            auto const response = WarpedBurgLP::FrequencyResponse(kReflection, freq, 48000, a);
            if (!(std::abs(response - 1.0 / denominator) < 1e-12)) return 11;
        }
    }
    for (float a : kWarps) {
        for (std::size_t i = 0; i < input.size(); ++i) {
            input[i] = 0.5f * std::sin(0.07f * i) + 0.2f * random(rng);
        }
        auto residual = input;
        burg.SetWarp(a);
        WarpedBurgLP::AnalyzeBlock(residual, reflection, scratch, a);
        burg.SetCoefficients(reflection);
        auto decoded = residual;
        WarpedBurgLP::SynthesizeBlock(decoded, reflection, a);
        burg.Reset();
        for (std::size_t i = 0; i < input.size(); ++i) {
            if (!(std::abs(burg.Analyze(input[i]) - residual[i]) < 1e-5f)) return 2;
            float const error = std::abs(burg.Synthesize(residual[i]) - input[i]);
            if (!(std::abs(decoded[i] - input[i]) < 1e-4f)) return 10;
            if (!(error < 1e-4f)) return 3;
            peak = std::max(peak, error);
        }
    }

    burg.Reset();
    for (int i = 0; i < 8192; ++i) {
        if (i % 128 == 0) {
            for (auto& k : reflection) k = 0.25f * random(rng);
            float const a = 0.8f * random(rng);
            burg.SetCoefficients(reflection);
            burg.SetWarp(a);
        }
        float const x = random(rng);
        if (!(std::abs(burg.Synthesize(burg.Analyze(x)) - x) < 1e-5f)) return 4;
    }

    burg.Init(1);
    burg.SetWarp(-0.75f);
    burg.SetCoefficients(std::array{0.5f});
    if (std::abs(burg.Synthesize(1) - 1.6f) > 1e-6f) return 5;
    burg.Init(0);
    if (burg.Synthesize(0.5f) != 0.5f) return 6;
    std::cout << "PASS, peak block reconstruction error " << peak << '\n';
}
