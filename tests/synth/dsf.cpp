// DSF（离散求和公式）振荡器的闭式解必须等于逐项求和的参考。
//
// 参考式：输出第 k 个样点时相位为 (k+1)·w0 与 (k+1)·w，
//   DSFCorrect           : sum_m a^m cos(u + m v)
//   DSFCorrectComplex<false>: Re[ sum_m a^m cos(u + m v) ]
//   DSFCorrectComplex<true> : Im[ sum_m a^m sin(u + m v) ]
// 其中 a 可以为复数（PWM 时等于 |a|∠φ）。
// @ref https://ccrma.stanford.edu/~stilti/papers/blit.pdf
#include "qwqdsp/oscillator/dsf_correct.hpp"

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
        s = osc.Tick();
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
} // namespace

int main() {
    constexpr double kPi = std::numbers::pi_v<float>;
    constexpr double w = 3.0 * std::numbers::pi_v<float> * 2.0f / 1024.0f;
    constexpr size_t kN = 20;
    constexpr double kA = 0.99;

    {
        qwqdsp_oscillator::DSFCorrect<> dsf;
        dsf.SetAmpFactor(static_cast<float>(kA));
        dsf.SetN(kN);
        dsf.SetW0(0.0f);
        dsf.SetWSpace(static_cast<float>(w));
        Compare("cos a=+0.99", dsf, {{kA, 0.0}, 0.0, w, kN, false});
    }
    {
        // a 取负 = 180° 相移
        qwqdsp_oscillator::DSFCorrect<> dsf;
        dsf.SetAmpFactor(static_cast<float>(-kA));
        dsf.SetN(kN);
        dsf.SetW0(0.0f);
        dsf.SetWSpace(static_cast<float>(w));
        Compare("cos a=-0.99", dsf, {{-kA, 0.0}, 0.0, w, kN, false});
    }
    {
        // 奇次谐波：w0 = w，谐波间隔 2w
        qwqdsp_oscillator::DSFCorrect<> dsf;
        dsf.SetAmpFactor(static_cast<float>(kA));
        dsf.SetN(kN);
        dsf.SetW0(static_cast<float>(w));
        dsf.SetWSpace(static_cast<float>(w * 2.0));
        Compare("cos odd", dsf, {{kA, 0.0}, w, w * 2.0, kN, false});
    }
    {
        // PWM：a 为复数，取实部
        qwqdsp_oscillator::DSFCorrectComplex<false> dsf;
        dsf.SetAmpFactor(static_cast<float>(kA), static_cast<float>(kPi / 4.0));
        dsf.SetN(kN);
        dsf.SetW0(0.0f);
        dsf.SetWSpace(static_cast<float>(w));
        Compare("pwm cos", dsf, {std::polar(kA, kPi / 4.0), 0.0, w, kN, false});
    }
    {
        // PWM：a 为复数，取虚部
        qwqdsp_oscillator::DSFCorrectComplex<true> dsf;
        dsf.SetAmpFactor(static_cast<float>(kA), static_cast<float>(kPi / 4.0));
        dsf.SetN(kN);
        dsf.SetW0(0.0f);
        dsf.SetWSpace(static_cast<float>(w));
        Compare("pwm sin", dsf, {std::polar(kA, kPi / 4.0), 0.0, w, kN, true});
    }

    if (g_failures != 0) {
        std::cout << std::format("{} failure(s)\n", g_failures);
        return 1;
    }
    std::cout << "PASS\n";
    return 0;
}
