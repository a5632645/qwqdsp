// Compare finite DSF outputs with independent partial sums.
#include "qwqdsp/oscillator/dsf.hpp"
#include "qwqdsp/oscillator/blit.hpp"
#include "qwqdsp/oscillator/blit_pwm.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <format>
#include <iostream>
#include <numbers>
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

struct Ref {
    std::complex<double> a;
    double w0;
    double w;
    size_t n;
    bool use_sin;
};

double Naive(Ref const& ref, size_t sample) {
    double const u = static_cast<double>(sample + 1) * ref.w0;
    double const v = static_cast<double>(sample + 1) * ref.w;
    std::complex<double> acc{};
    std::complex<double> amp{1.0};
    for (size_t m = 0; m < ref.n; ++m) {
        double const angle = u + static_cast<double>(m) * v;
        acc += amp * (ref.use_sin ? std::sin(angle) : std::cos(angle));
        amp *= ref.a;
    }
    return ref.use_sin ? acc.imag() : acc.real();
}

template <class Osc>
void Compare(char const* name, Osc& osc, Ref const& ref) {
    constexpr size_t kNumSamples = 1024;
    auto reference = [&] {
        std::vector<double> r(kNumSamples);
        for (size_t i = 0; i < kNumSamples; ++i) {
            r[i] = Naive(ref, i);
        }
        return r;
    }();

    std::vector<float> got(kNumSamples);
    for (auto& s : got) {
        auto const sample = osc.Tick();
        s = ref.use_sin ? sample.imag() : sample.real();
    }

    double max_err = 0.0;
    double peak = 0.0;
    for (size_t i = 0; i < kNumSamples; ++i) {
        max_err = std::max(max_err, std::abs(static_cast<double>(got[i]) - reference[i]));
        peak = std::max(peak, std::abs(reference[i]));
    }
    double const rel = max_err / (peak + 1e-30);
    // 闭式解里的分母 1+a²−2a·cos(v) 在 a→1、v→0 时很小，浮点误差被放大，故留 1e-2 量级余量。
    Check(rel < 5e-3, std::format("{} 相对误差", name), rel, 5e-3);
}
template<class Osc>
void CheckPeak(Osc osc, std::string_view name) {
    constexpr float kPi = std::numbers::pi_v<float>;
    constexpr unsigned kSamples = 32768;
    osc.SetWSpace(2 * kPi / kSamples);
    auto verify = [&] {
        osc.Reset();
        float const gain = osc.NormalizeGain();
        float peak = 0;
        for (unsigned i = 0; i < kSamples; ++i) {
            float const magnitude = std::abs(osc.Tick()) * gain;
            if (!std::isfinite(magnitude)) {
                Check(false, name, magnitude, 1);
                return;
            }
            peak = std::max(peak, magnitude);
        }
        Check(peak == 0 ? gain == 1 : std::abs(peak - 1) < 2e-4f, name, peak, 1);
    };
    verify();
    osc.SetN(53);
    osc.SetAmpFactor(0.97f);
    verify();
    if constexpr (requires { osc.SetPoleAngle(0.0f); }) {
        osc.SetPoleAngle(0.735f);
        verify();
    }
    osc.SetAmpFactor(1);
    verify();
    osc.SetW0(kPi - 4 * kPi / kSamples);
    verify();
    osc.SetWSpace(0);
    float const restored = osc.NormalizeGain();
    osc.SetW0(0);
    osc.SetWSpace(2 * kPi / kSamples);
    Check(restored == osc.NormalizeGain(), name, restored, osc.NormalizeGain());
    osc.SetN(2);
    osc.SetAmpFactor(0.6f);
    verify();
    osc.SetN(1);
    verify();
    osc.SetAmpFactor(0);
    verify();
}

void CheckBlitIntegration() {
    using namespace qwqdsp_oscillator;
    constexpr double kPi = std::numbers::pi;
    for (int period : {8, 128, 2048}) {
        double const w = 2 * kPi / period;
        auto check = [=](auto osc, auto tick, double expected, std::string_view name) {
            osc.SetNLimit(1);
            osc.SetW(static_cast<float>(w));
            // Let both stages settle before measuring one period.
            for (int i = 0; i < 8192; ++i)
                (osc.*tick)();
            std::complex<double> fundamental{};
            for (int i = 0; i < period; ++i)
                fundamental += std::polar(1., w * i) * double((osc.*tick)());
            double const amplitude = 2 * std::abs(fundamental) / period;
            Check(std::abs(amplitude - expected) < 1e-4, name, amplitude, expected);
        };
        check(Blit{}, &Blit::Sawtooth, 2 / kPi, "Saw fundamental");
        check(Blit{}, &Blit::Sqaure, 4 / kPi, "Square fundamental");
        check(Blit{}, &Blit::Triangle, 8 / (kPi * kPi), "Triangle fundamental");
        BlitPWM pwm;
        pwm.SetPWM(0.25f);
        check(pwm, &BlitPWM::PWM, 4 * std::sin(kPi / 4) / kPi, "PWM fundamental");
    }
}

void CheckBlitDecay() {
    using namespace qwqdsp_oscillator;
    constexpr float kW = std::numbers::pi_v<float> / 64;
    for (float a : {-0.5f, 0.f, 0.5f, 0.99999f, 1.f, 1.5f}) {
        for (unsigned n : {1u, 7u, 128u}) {
            for (bool odd : {false, true}) {
                Blit blit;
                blit.SetAmp(a);
                blit.SetNLimit(n);
                blit.SetW(kW);
                DSFClassic<> ref;
                ref.SetW0(kW);
                ref.SetWSpace(odd ? 2 * kW : kW);
                ref.SetN(n);
                ref.SetAmpFactor(a);
                for (int i = 0; i < 128; ++i) {
                    float const got = odd ? blit.OddImpluse() : blit.Impluse();
                    float const expected = ref.Tick().real() * ref.NormalizeGain();
                    Check(std::abs(got - expected) < 1e-5f, "BLIT decay", got, expected);
                }
            }
            BlitPWM pwm;
            pwm.SetW(kW);
            pwm.SetNLimit(n);
            pwm.SetPWM(0.25f);
            pwm.SetAmp(a);
            pwm.PrepareImpulse();
            double fundamental = 0;
            double second = 0;
            double peak = 0;
            for (int i = 1; i <= 128; ++i) {
                double const sample = pwm.Impluse();
                fundamental += sample * std::sin(i * std::numbers::pi / 64);
                second += sample * std::sin(i * std::numbers::pi / 32);
                peak = std::max(peak, std::abs(sample));
            }
            double const ratio = n == 1 ? 0 : std::sqrt(2.) * std::clamp(a, 0.f, 1.f);
            Check(std::abs(second / fundamental - ratio) < 1e-5, "PWM decay", second / fundamental, ratio);
            Check(peak <= 1.00001, "PWM peak", peak, 1);
        }
    }
}

void CheckFiniteSpectra() {
    using namespace qwqdsp_oscillator;
    constexpr float kPi = std::numbers::pi_v<float>;
    DSFDampedCos<> cosine;
    DSFDampedSin<> sine;
    DSFOnePoleAllpass<> first;
    DSFTwoPole<> pair;
    DSFTwoPoleAllpass<> second;
    double worst = 0;
    for (float gain : {-1.f, 0.f, .7f, .99999994f, 1.f, 2.f}) {
        double const r = std::clamp(gain, 0.f, 1.f);
        for (float angle : {0.f, .001f, .7f, kPi / 2, kPi}) {
            double const theta = std::min<double>(angle, std::numbers::pi);
            double const d1 = -2 * r * std::cos(theta);
            double const d2 = r * r;
            pair.SetPoleAngle(angle);
            second.SetPoleAngle(angle);
            cosine.SetPoleAngle(angle);
            sine.SetPoleAngle(angle);
            cosine.SetAmpFactor(gain);
            sine.SetAmpFactor(gain);
            first.SetAmpFactor(gain);
            pair.SetAmpFactor(gain);
            second.SetAmpFactor(gain);
            for (unsigned requested : {1u, 2u, 3u, 32u, 512u}) {
                for (float w : {0.f, 1e-7f, .001f, kPi / 1024, kPi / 8}) {
                    auto configure = [&](auto& osc) {
                        osc.Reset();
                        osc.SetW0(kPi / 4);
                        osc.SetN(requested);
                        osc.SetWSpace(w);
                    };
                    configure(cosine);
                    configure(sine);
                    configure(first);
                    configure(pair);
                    configure(second);
                    unsigned const count = w == kPi / 8 ? std::min(requested, 7u) : requested;
                    for (unsigned i = 1; i <= 32; ++i) {
                        // Generate coefficients independently by filtering a unit impulse.
                        double h1 = 0, h2 = 0, ap1 = 0, ap2 = 0, one = 0, weight = 1;
                        std::complex<double> cos_sum{}, sin_sum{}, f{}, p{}, s{};
                        double const spacing = std::floor(w / (2 * kPi) * 4294967296.0)
                            * (2 * std::numbers::pi / 4294967296.0);
                        for (unsigned k = 0; k < count; ++k) {
                            double const h = (k == 0) - d1 * h1 - d2 * h2;
                            double const ap = (k == 0 ? d2 : k == 1 ? d1 : k == 2 ? 1. : 0.)
                                - d1 * ap1 - d2 * ap2;
                            one = (k == 0 ? -r : k == 1 ? 1. : 0.) + r * one;
                            auto const tone = std::polar(1., i * (std::numbers::pi / 4 + k * spacing));
                            cos_sum += tone * (weight * std::cos(theta * k));
                            sin_sum += tone * (weight * std::sin(theta * k));
                            weight *= r;
                            f += tone * one;
                            p += tone * h;
                            s += tone * ap;
                            h2 = h1;
                            h1 = h;
                            ap2 = ap1;
                            ap1 = ap;
                        }
                        auto compare = [&](std::complex<double> actual, std::complex<double> expected) {
                            double const error = std::abs(actual - expected) / std::max(1., std::abs(expected));
                            worst = std::isfinite(error) ? std::max(worst, error) : INFINITY;
                        };
                        compare(cosine.Tick(), cos_sum);
                        compare(sine.Tick(), sin_sum);
                        compare(first.Tick(), f);
                        compare(pair.Tick(), p);
                        compare(second.Tick(), s);
                    }
                }
            }
        }
    }
    Check(worst < 2e-5, "finite DSF spectra", worst, 2e-5);
}
} // namespace

int main() {
    CheckBlitDecay();
    CheckBlitIntegration();
    CheckFiniteSpectra();
    CheckPeak(qwqdsp_oscillator::DSFClassic<>{}, "Classic peak");
    CheckPeak(qwqdsp_oscillator::DSFDampedCos<>{}, "DampedCos peak");
    CheckPeak(qwqdsp_oscillator::DSFDampedSin<>{}, "DampedSin peak");
    CheckPeak(qwqdsp_oscillator::DSFOnePoleAllpass<>{}, "OnePoleAllpass peak");
    CheckPeak(qwqdsp_oscillator::DSFTwoPole<>{}, "TwoPole peak");
    CheckPeak(qwqdsp_oscillator::DSFTwoPoleAllpass<>{}, "TwoPoleAllpass peak");

    constexpr double kPi = std::numbers::pi_v<float>;
    constexpr double w = 3.0 * std::numbers::pi_v<float> * 2.0f / 1024.0f;
    constexpr size_t kN = 20;
    constexpr double kA = 0.99;

    {
        qwqdsp_oscillator::DSFClassic<> dsf;
        dsf.SetAmpFactor(static_cast<float>(kA));
        dsf.SetN(kN);
        dsf.SetW0(0.0f);
        dsf.SetWSpace(static_cast<float>(w));
        Compare("cos a=+0.99", dsf, {{kA, 0.0}, 0.0, w, kN, false});
    }
    {
        // a 取负 = 180° 相移
        qwqdsp_oscillator::DSFDampedCos<> dsf;
        dsf.SetAmpFactor(static_cast<float>(kA));
        dsf.SetPoleAngle(static_cast<float>(kPi));
        dsf.SetN(kN);
        dsf.SetW0(0.0f);
        dsf.SetWSpace(static_cast<float>(w));
        Compare("cos a=-0.99", dsf, {{-kA, 0.0}, 0.0, w, kN, false});
    }
    {
        // 奇次谐波：w0 = w，谐波间隔 2w
        qwqdsp_oscillator::DSFClassic<> dsf;
        dsf.SetAmpFactor(static_cast<float>(kA));
        dsf.SetN(kN);
        dsf.SetW0(static_cast<float>(w));
        dsf.SetWSpace(static_cast<float>(w * 2.0));
        Compare("cos odd", dsf, {{kA, 0.0}, w, w * 2.0, kN, false});
    }
    {
        // PWM：a 为复数，取实部
        qwqdsp_oscillator::DSFDampedCos<> dsf;
        dsf.SetAmpFactor(static_cast<float>(kA));
        dsf.SetPoleAngle(static_cast<float>(kPi / 4.0));
        dsf.SetN(kN);
        dsf.SetW0(0.0f);
        dsf.SetWSpace(static_cast<float>(w));
        Compare("pwm cos", dsf, {std::polar(kA, kPi / 4.0), 0.0, w, kN, false});
    }
    {
        // PWM：a 为复数，取虚部
        qwqdsp_oscillator::DSFDampedSin<> dsf;
        dsf.SetAmpFactor(static_cast<float>(kA));
        dsf.SetPoleAngle(static_cast<float>(kPi / 4.0));
        dsf.SetN(kN);
        dsf.SetW0(0.0f);
        dsf.SetWSpace(static_cast<float>(w));
        Compare("pwm sin", dsf, {std::polar(kA, kPi / 4.0), 0.0, w, kN, true});
    }

    {
        qwqdsp_oscillator::DSFClassic<> osc;
        osc.SetW0(3.0f);
        osc.SetN(512);
        osc.SetWSpace(1.0f);
        osc.SetAmpFactor(1.0f);
        Check(osc.NormalizeGain() == 1, "classic carrier", osc.NormalizeGain(), 1);
        osc.SetWSpace(0);
        osc.SetW0(0);
        osc.Reset();
        auto const peak = osc.Tick();
        Check(peak.real() == 512, "classic zero spacing", peak.real(), 512);
        Check(osc.NormalizeGain() == 1.0f / 512, "classic gain", osc.NormalizeGain(), 1.0 / 512);
        osc.SetWSpace(std::numbers::pi_v<float> / 4);
        for (float a : {-1.0f, 0.5f, 0.9995f, 1.0f, 2.0f}) {
            osc.Reset();
            osc.SetAmpFactor(a);
            for (int i = 1; i <= 16; ++i) {
                std::complex<double> sum{};
                double amp = 1;
                for (int j = 0; j < 5; ++j) {
                    sum += std::polar(amp, i * j * std::numbers::pi / 4);
                    amp *= std::clamp(a, 0.0f, 1.0f);
                }
                double const error = std::abs(std::complex<double>(osc.Tick()) - sum);
                Check(error < 1e-5, "classic sum", error, 1e-5);
            }
        }
    }
    if (g_failures != 0) {
        std::cout << std::format("{} failure(s)\n", g_failures);
        return 1;
    }
    std::cout << "PASS\n";
    return 0;
}
