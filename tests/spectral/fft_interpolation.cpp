// 频域补零插值：单周期正弦从 512 点插值到 1024 点，必须逐点等于解析正弦。
#include "qwqdsp/spectral/real_fft_adv.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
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
    constexpr size_t kShort = 512;
    constexpr size_t kLong = 1024;
    constexpr float kTwoPi = std::numbers::pi_v<float> * 2;

    float sin_short[kShort];
    for (size_t i = 0; i < kShort; ++i) {
        sin_short[i] = std::sin(kTwoPi * i / 512.0f);
    }

    std::complex<float> spectral[qwqdsp_spectral::RealFftAdv::NumBins(kLong)]{};
    float pad_sin[kLong];
    qwqdsp_spectral::RealFftAdv fft;
    fft.Init(kShort);
    fft.FFT(sin_short, {spectral, fft.NumBins()});
    for (size_t i = 0; i < fft.NumBins(); ++i) {
        spectral[i] *= (1024.0f / 512.0f);
    }
    fft.Init(kLong);
    fft.IFFT(pad_sin, spectral);

    float max_err = 0.0f;
    for (size_t i = 0; i < kLong; ++i) {
        float const expect = std::sin(kTwoPi * static_cast<float>(i) / 1024.0f);
        max_err = std::max(max_err, std::abs(pad_sin[i] - expect));
    }
    Check(max_err < 1e-4f, "补零插值结果与解析正弦一致", max_err, 1e-4);

    if (g_failures != 0) {
        std::cout << std::format("{} failure(s)\n", g_failures);
        return 1;
    }
    std::cout << "PASS\n";
    return 0;
}
