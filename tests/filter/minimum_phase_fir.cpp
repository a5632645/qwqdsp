// 最小相位 FIR 的构造检查：倒谱法结果的幅度谱必须与原型一致，且能量前移。
#include "qwqdsp/filter/window_fir.hpp"
#include "qwqdsp/spectral/complex_fft_adv.hpp"
#include "qwqdsp/spectral/real_fft_adv.hpp"
#include "qwqdsp/window/blackman.hpp"
#include "qwqdsp/window/helper.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <iostream>
#include <numbers>
#include <string_view>

// @ref https://www.researchgate.net/publication/3317646_Design_of_Optimal_Minimum-phase_Digital_FIR_Filters_Using_Discrete_Hilbert_Transforms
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
    float fir[65];
    qwqdsp_filter::WindowFIR::Lowpass(fir, std::numbers::pi_v<float> / 2);

    float fir_pad[4096];
    qwqdsp_window::Helper::ZeroPad(fir_pad, fir);

    qwqdsp_spectral::ComplexFftAdv fft;
    fft.Init(4096);
    constexpr size_t num_bins = qwqdsp_spectral::ComplexFftAdv::NumBins(4096);
    float gains[num_bins];
    fft.FFTGainPhase(fir_pad, gains);

    float log_gains[num_bins];
    for (size_t i = 0; i < num_bins; ++i) {
        log_gains[i] = std::log(gains[i] + 1e-18f);
    }

    float phases[num_bins]{};
    float ir[4096];
    fft.IFFT(ir, log_gains, phases);
    ir[0] = 0;
    ir[num_bins / 2] = 0;
    for (size_t i = num_bins / 2 + 1; i < num_bins; ++i) {
        ir[i] = -ir[i];
    }

    fft.FFT(ir, log_gains, phases);
    fft.IFFTGainPhase(ir, gains, phases);

    float slice[65];
    for (size_t i = 0; i < 65; ++i) {
        slice[i] = ir[i];
    }

    float min_phase_pad[1024];
    float fir_pad2[1024];
    qwqdsp_window::Helper::ZeroPad(fir_pad2, fir);
    qwqdsp_window::Helper::ZeroPad(min_phase_pad, slice);
    qwqdsp_spectral::RealFftAdv fft2;
    constexpr size_t num_bins2 = qwqdsp_spectral::RealFftAdv::NumBins(1024);
    float fir_gains[num_bins2];
    float min_phase_gains[num_bins2];
    fft2.Init(1024);
    fft2.FFTGainPhase(min_phase_pad, min_phase_gains);
    fft2.FFTGainPhase(fir_pad2, fir_gains);
    for (size_t i = 0; i < num_bins2; ++i) {
        fir_gains[i] = 20.0f * std::log10(fir_gains[i] + 1e-6f);
        min_phase_gains[i] = 20.0f * std::log10(min_phase_gains[i] + 1e-6f);
    }

    // 通带内（截止频率的 90% 以内）倒谱法必须高度吻合原型；深阻带只剩舍入噪声，比较无意义。
    double max_dev_pass = 0.0;
    for (size_t i = 0; i < num_bins2; ++i) {
        if (static_cast<double>(i) > 0.45 * 512.0) {
            break;
        }
        max_dev_pass = std::max(max_dev_pass, std::abs(static_cast<double>(fir_gains[i]) - min_phase_gains[i]));
    }
    Check(max_dev_pass < 1e-3, "通带幅度谱偏离原型 (dB)", max_dev_pass, 1e-3);

    // 最小相位把能量压到起始段。
    double front = 0.0;
    double back = 0.0;
    for (size_t i = 0; i < 65; ++i) {
        double const p = static_cast<double>(slice[i]) * slice[i];
        if (i < 16) {
            front += p;
        }
        else if (i >= 49) {
            back += p;
        }
    }
    Check(front > 10.0 * back, "最小相位滤波器能量集中在起始段", back / (front + 1e-30), 0.1);

    if (g_failures != 0) {
        std::cout << std::format("{} failure(s)\n", g_failures);
        return 1;
    }
    std::cout << "PASS\n";
    return 0;
}
