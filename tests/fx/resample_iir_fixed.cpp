// Fixed-ratio Holters-Parker IIR resampler tests: impulse response against the
// continuous prototype, streaming/process equivalence, and 44.1 kHz <-> 48 kHz
// tone/alias checks.
#include <qwqdsp/multirate/resample_iir_fixed.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <format>
#include <iostream>
#include <numbers>
#include <span>
#include <string_view>
#include <tuple>
#include <vector>

namespace {
using namespace qwqdsp_multirate;
using namespace qwqdsp_multirate::resample_iir_fixed_coeff;

int g_failures = 0;

void Check(bool ok, std::string_view what, double got, double limit) {
    if (!ok) {
        ++g_failures;
        std::cout << std::format("FAIL {}: got {:.4e}, limit {:.4e}\n", what, got, limit);
    }
    else {
        std::cout << std::format("ok   {}: {:.4e}\n", what, got);
    }
}

template <class TCoeff>
std::complex<double> PrototypeResponse(double freq_hz, double input_rate) {
    constexpr std::size_t kP = std::tuple_size_v<decltype(TCoeff::kPoleSteps)>;
    double const omega = 2.0 * std::numbers::pi * freq_hz / input_rate;
    std::complex<double> const s{0.0, omega};
    std::complex<double> sum{};
    for (std::size_t m = 0; m < kP; ++m) {
        std::complex<double> const p = std::log(TCoeff::kPoleSteps[m]);
        std::complex<double> const c = TCoeff::kPhaseCoeffs[m];  // phase 0 = residue (doubled if complex)
        if (std::abs(p.imag()) < 1e-9) {
            sum += c / (s - p);
        }
        else {
            std::complex<double> const res = 0.5 * c;
            sum += res / (s - p) + std::conj(res) / (s - std::conj(p));
        }
    }
    return sum;
}

template <class TCoeff>
void CheckPrototypeMask(std::string_view name, double input_rate, double pass_hz,
                        double stop_check_hz, double ripple_limit_db, double stop_limit_db) {
    double const dc = std::abs(PrototypeResponse<TCoeff>(0.0, input_rate));
    Check(std::abs(dc - 1.0) < 1e-6, std::format("{} prototype DC", name), std::abs(dc - 1.0), 1e-6);

    // Strictly proper check: a direct term would survive at very high frequency.
    double const high_freq = std::abs(PrototypeResponse<TCoeff>(1.0e9, input_rate));
    Check(high_freq < 1e-7, std::format("{} no direct term", name), high_freq, 1e-7);

    double pass_min = 1e9;
    double pass_max = 0.0;
    for (int i = 0; i <= 256; ++i) {
        double const f = pass_hz * static_cast<double>(i) / 256.0;
        double const mag = std::abs(PrototypeResponse<TCoeff>(f, input_rate));
        pass_min = std::min(pass_min, mag);
        pass_max = std::max(pass_max, mag);
    }
    double const ripple_db = 20.0 * std::log10(pass_max / pass_min);
    Check(ripple_db < ripple_limit_db, std::format("{} prototype passband ripple dB", name),
          ripple_db, ripple_limit_db);

    double stop_max_db = -1000.0;
    for (int i = 0; i <= 512; ++i) {
        double const f = stop_check_hz + (40000.0 - stop_check_hz) * static_cast<double>(i) / 512.0;
        double const mag = std::abs(PrototypeResponse<TCoeff>(f, input_rate));
        stop_max_db = std::max(stop_max_db, 20.0 * std::log10(std::max(mag, 1e-30)));
    }
    Check(stop_max_db < stop_limit_db, std::format("{} prototype stopband dB", name),
          stop_max_db, stop_limit_db);
}

template <class TCoeff>
void CheckImpulse(std::string_view name) {
    using Resampler = ResampleIIRFixed<double, TCoeff>;
    constexpr std::size_t kL = TCoeff::kL;
    constexpr std::size_t kM = TCoeff::kM;
    constexpr std::size_t kInputs = 48;

    std::vector<double> x(kInputs, 0.0);
    x[0] = 1.0;

    Resampler resampler;
    resampler.Reset();
    std::vector<double> process = resampler.Process(x);

    resampler.Reset();
    std::vector<double> streamed;
    std::array<double, Resampler::kMaxOutputsPerTick> block{};
    for (double const v : x) {
        std::size_t const n = resampler.Tick(v, block);
        streamed.insert(streamed.end(), block.begin(), block.begin() + static_cast<std::ptrdiff_t>(n));
    }

    std::size_t const expected_len = (kInputs * kL + kM - 1) / kM;
    Check(process.size() == expected_len, std::format("{} output count", name), static_cast<double>(process.size()),
          static_cast<double>(expected_len));
    Check(streamed.size() == process.size(), std::format("{} Tick count", name),
          static_cast<double>(streamed.size()), static_cast<double>(process.size()));

    constexpr std::size_t kP = std::tuple_size_v<decltype(TCoeff::kPoleSteps)>;
    std::array<std::complex<double>, kP> poles{};
    std::array<std::complex<double>, kP> residues{};
    for (std::size_t m = 0; m < kP; ++m) {
        poles[m] = std::log(TCoeff::kPoleSteps[m]);
        residues[m] = TCoeff::kPhaseCoeffs[m];
    }

    double max_err = 0.0;
    for (std::size_t n = 0; n < process.size(); ++n) {
        double const t = static_cast<double>(n * kM) / static_cast<double>(kL);
        std::complex<double> ref{};
        for (std::size_t m = 0; m < kP; ++m) {
            ref += residues[m] * std::exp(poles[m] * t);
        }
        double const expected = ref.real();
        max_err = std::max(max_err, std::abs(expected - process[n]));
    }
    Check(max_err < 1e-6, std::format("{} impulse vs continuous prototype", name), max_err, 1e-6);
}

std::complex<double> Project(std::span<const float> x, double freq, double fs) {
    std::complex<double> acc{};
    for (std::size_t i = 0; i < x.size(); ++i) {
        double const phase = -2.0 * std::numbers::pi * freq * static_cast<double>(i) / fs;
        acc += static_cast<double>(x[i]) * std::complex<double>{std::cos(phase), std::sin(phase)};
    }
    return acc / (0.5 * static_cast<double>(x.size()));
}

void CheckTone44100To48000() {
    constexpr double kFsIn = 44100.0;
    constexpr double kFsOut = 48000.0;
    constexpr std::size_t kInputs = 4410;   // 0.1 s
    constexpr std::size_t kDiscard = 480;   // 0.01 s
    constexpr std::size_t kAnalyze = 2400;  // 0.05 s, 20 Hz grid

    auto run_tone = [&](double f0, double spur_hz, double gain_limit, double spur_limit, std::string_view tag) {
        std::vector<float> x(kInputs);
        for (std::size_t i = 0; i < kInputs; ++i) {
            double const t = static_cast<double>(i) / kFsIn;
            x[i] = static_cast<float>(std::sin(2.0 * std::numbers::pi * f0 * t));
        }
        ResampleIIRFixed<float, Elliptic44100To48000> resampler;
        resampler.Reset();
        std::vector<float> y = resampler.Process(x);
        Check(y.size() == 4800, std::format("{} output count", tag), static_cast<double>(y.size()), 4800.0);

        std::span analyze{y.data() + kDiscard, kAnalyze};
        double const sig = std::abs(Project(analyze, f0, kFsOut));
        double const spur = std::abs(Project(analyze, spur_hz, kFsOut));
        double const spur_db = 20.0 * std::log10(std::max(spur, 1e-12) / sig);
        Check(std::abs(sig - 1.0) < gain_limit, std::format("{} tone gain", tag), sig, 1.0);
        Check(spur_db < spur_limit, std::format("{} spur dB", tag), spur_db, spur_limit);
    };

    // 1 kHz image at 44.1 - 1 = 43.1 kHz folds to 48 - 43.1 = 4.9 kHz.
    run_tone(1000.0, 4900.0, 1e-3, -100.0, "44.1k->48k 1k");
    // 18 kHz image at 44.1 - 18 = 26.1 kHz folds to 48 - 26.1 = 21.9 kHz.
    run_tone(18000.0, 21900.0, 2e-3, -90.0, "44.1k->48k 18k");
}

void CheckTone48000To44100() {
    constexpr double kFsIn = 48000.0;
    constexpr double kFsOut = 44100.0;
    constexpr std::size_t kInputs = 4800;   // 0.1 s
    constexpr std::size_t kDiscard = 1000;
    constexpr std::size_t kAnalyze = 2205;  // 0.05 s, 20 Hz grid

    auto run_tone = [&](double f0, double spur_hz, double gain_limit, double spur_limit, std::string_view tag) {
        std::vector<float> x(kInputs);
        for (std::size_t i = 0; i < kInputs; ++i) {
            double const t = static_cast<double>(i) / kFsIn;
            x[i] = static_cast<float>(std::sin(2.0 * std::numbers::pi * f0 * t));
        }
        ResampleIIRFixed<float, Elliptic48000To44100> resampler;
        resampler.Reset();
        std::vector<float> y = resampler.Process(x);
        Check(y.size() == 4410, std::format("{} output count", tag), static_cast<double>(y.size()), 4410.0);

        std::span analyze{y.data() + kDiscard, kAnalyze};
        double const sig = std::abs(Project(analyze, f0, kFsOut));
        double const spur = std::abs(Project(analyze, spur_hz, kFsOut));
        double const reference = gain_limit > 0.0 ? std::max(sig, 1e-12) : 1.0;
        double const spur_db = 20.0 * std::log10(std::max(spur, 1e-12) / reference);
        if (gain_limit > 0.0) {
            Check(std::abs(sig - 1.0) < gain_limit, std::format("{} tone gain", tag), sig, 1.0);
        }
        Check(spur_db < spur_limit, std::format("{} spur dB", tag), spur_db, spur_limit);
    };

    // 1 kHz image at 48 - 1 = 47 kHz folds to 47 - 44.1 = 2.9 kHz.
    run_tone(1000.0, 2900.0, 1e-3, -100.0, "48k->44.1k 1k");
    // 18 kHz image at 48 - 18 = 30 kHz folds to 44.1 - 30 = 14.1 kHz.
    run_tone(18000.0, 14100.0, 2e-3, -90.0, "48k->44.1k 18k");
    // 23 kHz input is in the transition/stopband and folds to 44.1 - 23 = 21.1 kHz;
    // only check that the spur is suppressed (signal is near output Nyquist).
    run_tone(23000.0, 21100.0, 0.0, -80.0, "48k->44.1k 23k alias");
}
} // namespace

int main() {
    static_assert(std::tuple_size_v<decltype(Elliptic44100To48000Fast::kPoleSteps)> == 7);
    static_assert(std::tuple_size_v<decltype(Elliptic44100To48000Medium::kPoleSteps)> == 9);
    static_assert(std::tuple_size_v<decltype(Elliptic44100To48000High::kPoleSteps)> == 11);
    static_assert(std::tuple_size_v<decltype(Elliptic44100To48000Best::kPoleSteps)> == 13);
    static_assert(!Elliptic44100To48000Fast::kUseDoubleKernel);
    static_assert(Elliptic44100To48000Best::kUseDoubleKernel);

    CheckPrototypeMask<Elliptic44100To48000Fast>("44.1k Fast", 44100.0, 18500.0, 22500.0, 0.06, -118.0);
    CheckPrototypeMask<Elliptic48000To44100Fast>("48k Fast", 48000.0, 18500.0, 22500.0, 0.06, -118.0);
    CheckPrototypeMask<Elliptic44100To48000Medium>("44.1k Medium", 44100.0, 20500.0, 22000.0, 0.05, -115.0);
    CheckPrototypeMask<Elliptic48000To44100Medium>("48k Medium", 48000.0, 20500.0, 22000.0, 0.05, -115.0);
    CheckPrototypeMask<Elliptic44100To48000High>("44.1k High", 44100.0, 20500.0, 22100.0, 0.01, -140.0);
    CheckPrototypeMask<Elliptic48000To44100High>("48k High", 48000.0, 20500.0, 22100.0, 0.01, -140.0);
    CheckPrototypeMask<Elliptic44100To48000Best>("44.1k Best", 44100.0, 20500.0, 22100.0, 0.01, -160.0);
    CheckPrototypeMask<Elliptic48000To44100Best>("48k Best", 48000.0, 20500.0, 22100.0, 0.01, -160.0);
    CheckImpulse<Elliptic44100To48000Fast>("44.1k->48k Fast");
    CheckImpulse<Elliptic48000To44100Fast>("48k->44.1k Fast");
    CheckImpulse<Elliptic44100To48000High>("44.1k->48k High");
    CheckImpulse<Elliptic48000To44100High>("48k->44.1k High");
    CheckImpulse<Elliptic44100To48000Best>("44.1k->48k Best");
    CheckImpulse<Elliptic48000To44100Best>("48k->44.1k Best");
    CheckTone44100To48000();
    CheckTone48000To44100();

    if (g_failures != 0) {
        std::cout << std::format("{} check(s) failed\n", g_failures);
        return 1;
    }
    std::cout << "all checks passed\n";
    return 0;
}
