#include <qwqdsp/filter/cytomic_svf.hpp>
#include <qwqdsp/filter/tpt_svf.hpp>
#include <qwqdsp/filter/matched_svf_design.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <iostream>
#include <numbers>
#include <vector>

namespace {
using qwqdsp_filter::BilinearSvfDesign;
using qwqdsp_filter::MatchedSvfDesign;
using qwqdsp_filter::CytomicSvf;
using qwqdsp_filter::TptSvf;

constexpr double kPi = std::numbers::pi_v<double>;

int g_failures = 0;

void Check(bool ok, std::string_view what, double got, double limit) {
    if (!ok) {
        ++g_failures;
        std::cout << std::format("  FAIL {}: got {:.3e}, limit {:.3e}\n", what, got, limit);
    }
}

double MatchedOmega(double wc, double sigma, bool prewarp) {
    double const w = 2.0 * kPi / wc;
    if (!prewarp || wc > kPi) {
        return w;
    }
    return std::hypot(sigma, kPi / std::tan(wc / 2.0));
}

struct Coeff1 {
    double g;
    double m0;
    double m1;
};

Coeff1 Match1(double wc, double m0, double m1, double sigma, bool prewarp) {
    double const w = MatchedOmega(wc, sigma, prewarp);
    double const scale = std::hypot(w, sigma);
    double const polarity = (m0 >= 0.0) ? 1.0 : -1.0;
    return {
        kPi / scale,
        polarity * std::hypot(w * m0, sigma * m1) / scale,
        m1,
    };
}

std::vector<double> ExpectedImpulse1(Coeff1 const& c, size_t n) {
    double const a0 = 1.0 + c.g;
    double const a1 = 1.0 - c.g;
    double const b0 = c.m0 + c.g * c.m1;
    double const b1 = -c.m0 + c.g * c.m1;
    std::vector<double> y(n);
    double x1 = 0.0;
    double y1 = 0.0;
    for (size_t i = 0; i < n; ++i) {
        double const x0 = (i == 0) ? 1.0 : 0.0;
        double const yn = (b0 * x0 + b1 * x1 + a1 * y1) / a0;
        y[i] = yn;
        x1 = x0;
        y1 = yn;
    }
    return y;
}

struct Coeff2 {
    double g;
    double r2;
    double m0;
    double m1;
    double m2;
};

Coeff2 Match2(double wc, double zeta, double m0, double m1, double m2, double sigma, bool prewarp) {
    double const w = MatchedOmega(wc, sigma, prewarp);
    double const s2 = sigma * sigma;
    double const w2 = w * w;
    double const v = std::hypot(w2 - s2, 2.0 * zeta * w * sigma);
    double const kappa = w2 * (2.0 * zeta * zeta - 1.0) + s2;
    double const g = kPi / std::sqrt(v);
    double const zeta_z = std::sqrt((v + kappa) / (2.0 * v));
    double const c = m0 * s2 - m2 * w2;
    double const m = w * m1;
    double const b = std::copysign(std::hypot(c, sigma * m), m0 != 0.0 ? m0 : m2);
    double const radicand = std::max(0.0, (m * m + 2.0 * m0 * (c + b)) / v);
    double const m1_z = std::copysign(std::sqrt(radicand), m1 != 0.0 ? m1 : m0);
    return {g, 2.0 * zeta_z, m0, m1_z, b / v};
}

std::vector<double> ExpectedImpulse2(Coeff2 const& c, size_t n) {
    double const a0 = c.g * c.g + c.r2 * c.g + 1.0;
    double const a1 = 2.0 * (c.g * c.g - 1.0);
    double const a2 = c.g * c.g - c.r2 * c.g + 1.0;
    double const b0 = c.g * c.g * c.m0 + c.g * c.m1 + c.m2;
    double const b1 = 2.0 * (c.g * c.g * c.m0 - c.m2);
    double const b2 = c.g * c.g * c.m0 - c.g * c.m1 + c.m2;
    std::vector<double> y(n);
    double x1 = 0.0;
    double x2 = 0.0;
    double y1 = 0.0;
    double y2 = 0.0;
    for (size_t i = 0; i < n; ++i) {
        double const x0 = (i == 0) ? 1.0 : 0.0;
        double const yn = (b0 * x0 + b1 * x1 + b2 * x2 - a1 * y1 - a2 * y2) / a0;
        y[i] = yn;
        x2 = x1;
        x1 = x0;
        y2 = y1;
        y1 = yn;
    }
    return y;
}

template<class State, class Coeff>
void CheckImpulse(Coeff const& coeff, std::vector<double> const& expected, std::string_view tag) {
    State state;
    double error = 0.0;
    for (size_t i = 0; i < expected.size(); ++i) {
        float const y = state.Tick(i == 0 ? 1.0f : 0.0f, coeff);
        if (!std::isfinite(y)) {
            Check(false, tag, y, 2e-4);
            return;
        }
        error = std::max(error, std::abs(y - expected[i]));
    }
    Check(error <= 2e-4, tag, error, 2e-4);
    state.Reset();
    Check(state.Tick(0.0f, coeff) == 0.0f, "SVF reset", error, 0);
}

void Test1() {
    constexpr size_t kN = 256;
    double const fs = 48000.0;
    double const sigmas[] = {2.0, 2.5, kPi * std::sqrt(2.0 / 3.0)};
    double const fcs[] = {100.0, 1000.0, 10000.0, 20000.0};
    double const mixes[][2] = {
        {0.0, 1.0},
        {1.0, 0.0},
        {1.0, -1.0},
        {1.0, 2.5},
        {-0.8, 0.7},
        {0.3, -1.2},
    };
    for (double sigma : sigmas) {
        for (double fc : fcs) {
            for (bool prewarp : {false, true}) {
                for (auto const& mix : mixes) {
                    double const wc = 2.0 * kPi * fc / fs;
                    Coeff1 const expected = Match1(wc, mix[0], mix[1], sigma, prewarp);
                    auto const expected_y = ExpectedImpulse1(expected, kN);

                    MatchedSvfDesign const design{float(sigma), prewarp};
                    auto const params = design.FirstOrder(wc, mix[0], mix[1]);
                    auto const tag = std::format("matched 1 fc={} sigma={} prewarp={}", fc, sigma, prewarp);
                    CheckImpulse<TptSvf<1>>(TptSvf<1>::Prepare(params), expected_y, tag);
                    CheckImpulse<CytomicSvf<1>>(CytomicSvf<1>::Prepare(params), expected_y, tag);
                    if (!prewarp) {
                        auto const blt = BilinearSvfDesign{}.FirstOrder(wc, mix[0], mix[1]);
                        auto const y = ExpectedImpulse1({std::tan(wc / 2), mix[0], mix[1]}, kN);
                        CheckImpulse<TptSvf<1>>(TptSvf<1>::Prepare(blt), y, "bilinear TPT 1");
                        CheckImpulse<CytomicSvf<1>>(CytomicSvf<1>::Prepare(blt), y, "bilinear Cytomic 1");
                    }
                }
            }
        }
    }
}

void Test2() {
    constexpr size_t kN = 256;
    double const fs = 48000.0;
    double const sigmas[] = {2.0, 2.5};
    double const fcs[] = {250.0, 6000.0, 20000.0};
    double const zetas[] = {0.25, std::numbers::sqrt2_v<double> / 2.0, 1.0, 1.4};
    double const db = 12.0;
    double const a = std::pow(10.0, db / 40.0);
    struct Mix {
        char const* name;
        double m0;
        double m1;
        double m2;
    };
    Mix const mixes[] = {
        {"LP", 1.0, 0.0, 0.0},
        {"Negative LP", -1.5, 0.0, 0.0},
        {"HP", 0.0, 0.0, 1.0},
        {"BP", 0.0, 2.0, 0.0},
        {"BP Q", 0.0, 1.0, 0.0},
        {"Notch", 1.0, 0.0, 1.0},
        {"AP", 1.0, -2.0, 1.0},
        {"Peak", 1.0, 2.0 * a, 1.0},
        {"LS", a * a, 2.0 * a, 1.0},
        {"HS", 1.0, 2.0 * a, a * a},
        {"Tilt", 1.0 / a, 2.0, a},
        {"Signed", -0.8, 0.3, -1.2},
        {"Zero at DC", 0.0, 0.7, -0.8},
        {"Zero mix", 0.0, 0.0, 0.0},
    };
    for (double sigma : sigmas) {
        for (double fc : fcs) {
            for (double zeta : zetas) {
                for (bool prewarp : {false, true}) {
                    for (Mix const& mix : mixes) {
                        double const wc = 2.0 * kPi * fc / fs;
                        Coeff2 const expected = Match2(wc, zeta, mix.m0, mix.m1, mix.m2, sigma, prewarp);
                        auto const expected_y = ExpectedImpulse2(expected, kN);

                        MatchedSvfDesign const design{float(sigma), prewarp};
                        auto const params = design.SecondOrder(wc, zeta, mix.m0, mix.m1, mix.m2);
                        auto const tag = std::format("matched 2 {} fc={} zeta={} prewarp={}", mix.name, fc, zeta, prewarp);
                        CheckImpulse<TptSvf<2>>(TptSvf<2>::Prepare(params), expected_y, tag);
                        CheckImpulse<CytomicSvf<2>>(CytomicSvf<2>::Prepare(params), expected_y, tag);
                        if (!prewarp) {
                            auto const blt = BilinearSvfDesign{}.SecondOrder(wc, zeta, mix.m0, mix.m1, mix.m2);
                            auto const y = ExpectedImpulse2({std::tan(wc / 2), 2*zeta, mix.m0, mix.m1, mix.m2}, kN);
                            CheckImpulse<TptSvf<2>>(TptSvf<2>::Prepare(blt), y, "bilinear TPT 2");
                            CheckImpulse<CytomicSvf<2>>(CytomicSvf<2>::Prepare(blt), y, "bilinear Cytomic 2");
                        }
                    }
                }
            }
        }
    }
}

void TestPresets() {
    constexpr float kW = 1.25f;
    constexpr float kQ = 0.8f;
    constexpr double kDamping = 1.0 / kQ;
    constexpr size_t kN = 256;
    BilinearSvfDesign const blt;
    MatchedSvfDesign const matched;
    auto check = [&](auto bilinear, auto ivantsov, double k, double lp, double bp, double hp, double scale) {
        auto const ref = ExpectedImpulse2({std::tan(kW / 2.0) * scale, k, lp, bp, hp}, kN);
        auto const mapped = ExpectedImpulse2(Match2(kW * scale, k / 2, lp, bp, hp, 2, false), kN);
        CheckImpulse<TptSvf<2>>(TptSvf<2>::Prepare(bilinear), ref, "TPT preset");
        CheckImpulse<CytomicSvf<2>>(CytomicSvf<2>::Prepare(bilinear), ref, "Cytomic preset");
        CheckImpulse<TptSvf<2>>(TptSvf<2>::Prepare(ivantsov), mapped, "matched TPT preset");
        CheckImpulse<CytomicSvf<2>>(CytomicSvf<2>::Prepare(ivantsov), mapped, "matched Cytomic preset");
    };
    check(blt.Pass(), matched.Pass(), kDamping, 1, kDamping, 1, 1);
    check(blt.Peak(kW, kQ), matched.Peak(kW, kQ), kDamping, -1, 0, 1, 1);
    check(blt.Notch(kW, kQ), matched.Notch(kW, kQ), kDamping, 1, 0, 1, 1);
    check(blt.Allpass(kW, kQ), matched.Allpass(kW, kQ), kDamping, 1, -kDamping, 1, 1);
    check(blt.NormalizedBandpass(kW, kQ), matched.NormalizedBandpass(kW, kQ), kDamping, 0, kDamping, 0, 1);
    for (float db : {-12.f, 0.f, 12.f}) {
        double const a = std::pow(10.0, db / 40.0);
        check(blt.Bell(kW, kQ, db), matched.Bell(kW, kQ, db), kDamping / a, 1, kDamping * a, 1, 1);
        check(blt.LowShelf(kW, kQ, db), matched.LowShelf(kW, kQ, db),
              kDamping, a * a, kDamping * a, 1, 1 / std::sqrt(a));
        check(blt.HighShelf(kW, kQ, db), matched.HighShelf(kW, kQ, db),
              kDamping, 1, kDamping * a, a * a, std::sqrt(a));
    }
}

void TestSwitching() {
    CytomicSvf<2> cytomic;
    TptSvf<2> tpt;
    for (int i = 0; i < 4096; ++i) {
        float const w = (i % 2) ? 0.007f : 2.6f;
        float const x = std::sin(0.01f * i);
        auto const p = MatchedSvfDesign{}.Lowpass(w, 0.7f);
        double const error = std::abs(cytomic.Tick(x, cytomic.Prepare(p)) - tpt.Tick(x, tpt.Prepare(p)));
        Check(error < 1e-5, "switching", error, 1e-5);
    }
    for (float w : {0.f, std::numbers::pi_v<float>}) {
        auto const c1 = CytomicSvf<1>::Prepare(BilinearSvfDesign{}.Lowpass(w));
        auto const c2 = CytomicSvf<2>::Prepare(BilinearSvfDesign{}.Lowpass(w, 0.7f));
        float const expected = w == 0 ? 0.0f : 1.0f;
        Check(c1.a == expected && std::abs(c2.a3 - expected) < 1e-6, "bilinear endpoints", c2.a3, expected);
        for (bool prewarp : {false, true}) {
            MatchedSvfDesign const design{2, prewarp};
            CytomicSvf<1> first;
            float const y1 = first.Tick(1, first.Prepare(design.Lowpass(w)));
            float const y2 = cytomic.Tick(1, cytomic.Prepare(design.Lowpass(w, 0.7f)));
            Check(std::isfinite(y1) && std::isfinite(y2), "endpoints", y2, 0);
        }
    }
}
} // namespace

int main() {
    Test1();
    Test2();
    TestPresets();
    TestSwitching();

    if (g_failures != 0) {
        std::cout << std::format("{} failure(s)\n", g_failures);
        return 1;
    }
    std::cout << "PASS\n";
    return 0;
}
