// 由随机相位构造的全通 FIR 近似：零填充后测量连续频响的纹波。
//
// 0.1 dB 的设计上限只落在 1024 点设计网格上；零填充会把格点之间的纹波也采样出来，
// 加窗再放宽一些。这里用 4 dB 作回归边界：结构（相位累加、时移、加窗）一旦改错，
// 纹波会远超这个量级。
// @ref https://apulsoft.ch/blog/allpass-fir-approximation/
#include <qwqdsp/convert.hpp>
#include <qwqdsp/spectral/real_fft_adv.hpp>
#include <qwqdsp/window/hann.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <iostream>
#include <random>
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
    qwqdsp_spectral::RealFftAdv fft;
    fft.Init(1024);

    constexpr int bins = qwqdsp_spectral::RealFftAdv::NumBins(1024);

    float ir[1024];
    float gains[bins];
    float phases[bins];

    float ripple_db = 0.1f;
    float max_phase_change = std::acos(2 * std::pow(10.0f, -ripple_db / 20.0f) - 1.0f);

    float bin_phase = 0.0f;
    std::uniform_real_distribution<float> dist{-max_phase_change, max_phase_change};
    std::default_random_engine rng{12345}; // 固定种子，保证可重复
    for (int i = 0; i < bins; ++i) {
        gains[i] = 1.0f;
        phases[i] = bin_phase;
        bin_phase += dist(rng);
    }

    fft.IFFTGainPhase(ir, gains, phases);
    fft.TimeDomainShift(ir);
    qwqdsp_window::Hann::ApplyWindow(ir, false);

    fft.Init(2048);
    float pad[2048]{};
    std::copy_n(ir, 1024, pad);

    constexpr int pad_bins = qwqdsp_spectral::RealFftAdv::NumBins(2048);
    float pad_g[pad_bins];
    fft.FFTGainPhase(pad, pad_g);

    double max_db = 0.0;
    for (int i = 0; i < pad_bins; ++i) {
        pad_g[i] = qwqdsp::convert::Gain2Db<-100.0f>(pad_g[i]);
        max_db = std::max(max_db, std::abs(static_cast<double>(pad_g[i])));
    }
    Check(max_db < 4.0, "加窗后的幅度纹波 (dB)", max_db, 4.0);

    if (g_failures != 0) {
        std::cout << std::format("{} failure(s)\n", g_failures);
        return 1;
    }
    std::cout << "PASS\n";
    return 0;
}
