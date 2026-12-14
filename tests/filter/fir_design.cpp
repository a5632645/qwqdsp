// 窗函数法带阻 FIR 的频响检查：通带接近 0 dB，阻带衰减足够。
#include "qwqdsp/filter/window_fir.hpp"
#include "qwqdsp/spectral/real_fft_adv.hpp"
#include "qwqdsp/window/hamming.hpp"
#include "qwqdsp/window/helper.hpp"

#include <algorithm>
#include <cstddef>
#include <format>
#include <iostream>
#include <numbers>
#include <string_view>

namespace {
int g_failures = 0;

void Check(bool ok, std::string_view what, double got, double limit) {
    if (!ok) {
        ++g_failures;
        std::cout << std::format("  FAIL {}: got {:.3e}, limit {:.3e}\n", what, got, limit);
    }
}
} // namespace

int main() {
    float test[65];
    qwqdsp_filter::WindowFIR::Bandstop(test, std::numbers::pi_v<float> / 4, std::numbers::pi_v<float> / 2);
    qwqdsp_window::Hamming::ApplyWindow(test, false);

    float pading[1024];
    std::complex<float> spectral[513];
    qwqdsp_window::Helper::ZeroPad(pading, test);
    qwqdsp_spectral::RealFftAdv fft;
    fft.Init(1024);
    fft.FFT(pading, spectral);

    float gains[513];
    for (size_t i = 0; i < 513; ++i) {
        gains[i] = std::abs(spectral[i]);
    }

    // 65 抽头 Hamming 的过渡带占掉带沿，判定区各避开 1/8 带宽。
    constexpr size_t kPassLowEnd = 0;
    constexpr size_t kPassLowEdge = 128 / 2;
    constexpr size_t kStopLowerEdge = 128 + 128 / 4;
    constexpr size_t kStopUpperEdge = 256 - 128 / 4;
    constexpr size_t kPassHighEdge = 256 + 128 / 2;

    double max_pass_dev = 0.0;
    for (size_t i = kPassLowEnd; i <= kPassLowEdge; ++i) {
        max_pass_dev = std::max(max_pass_dev, std::abs(static_cast<double>(gains[i]) - 1.0));
    }
    for (size_t i = kPassHighEdge; i < 513; ++i) {
        max_pass_dev = std::max(max_pass_dev, std::abs(static_cast<double>(gains[i]) - 1.0));
    }

    double max_stop = 0.0;
    for (size_t i = kStopLowerEdge; i <= kStopUpperEdge; ++i) {
        max_stop = std::max(max_stop, static_cast<double>(gains[i]));
    }

    Check(max_pass_dev < 5e-3, "通带增益偏离 1", max_pass_dev, 5e-3);
    Check(max_stop < 1e-2, "阻带残留幅度", max_stop, 1e-2);

    if (g_failures != 0) {
        std::cout << std::format("{} failure(s)\n", g_failures);
        return 1;
    }
    std::cout << "PASS\n";
    return 0;
}
