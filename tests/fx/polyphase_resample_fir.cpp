// Polyphase FIR rational resampler tests: exact match against a naive
// upsample-filter-downsample reference for small ratios, plus 44.1 kHz <-> 48 kHz
// preset mask/tone checks.
#include <qwqdsp/multirate/polyphase_resample_fir.hpp>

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
#include <vector>

namespace {
using namespace qwqdsp_multirate;
using namespace qwqdsp_multirate::polyphase_resample_fir_coeff;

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

struct SmallPrototype {
    static constexpr std::array<double, 12> kCoeffs{
        0.013, -0.047, 0.091, -0.128, 0.149, 0.171,
        0.171, 0.149, -0.128, 0.091, -0.047, 0.013,
    };
};

struct SmallUp32 : SmallPrototype {
    static constexpr std::size_t kL = 3;
    static constexpr std::size_t kM = 2;
};

struct SmallDown23 : SmallPrototype {
    static constexpr std::size_t kL = 2;
    static constexpr std::size_t kM = 3;
};

template <class T>
std::vector<T> NaiveReference(std::span<const T> x, std::span<const T> h,
                              std::size_t L, std::size_t M) {
    std::size_t const up_len = x.size() * L;
    std::size_t const out_len = (up_len + M - 1) / M;
    std::vector<T> up(up_len, T{});
    for (std::size_t i = 0; i < x.size(); ++i) {
        up[i * L] = x[i];
    }
    std::vector<T> out(out_len, T{});
    for (std::size_t n = 0; n < out_len; ++n) {
        std::size_t const m = n * M;
        T sum{};
        for (std::size_t k = 0; k < h.size() && k <= m; ++k) {
            if ((m - k) % L == 0) {
                std::size_t const idx = (m - k) / L;
                if (idx < x.size()) {
                    sum += h[k] * static_cast<T>(L) * x[idx];
                }
            }
        }
        out[n] = sum;
    }
    return out;
}

template <class TCoeff>
void CheckNaiveMatch(std::string_view name) {
    using Resampler = PolyphaseResamplerFir<double, TCoeff>;
    constexpr std::size_t kInputs = 40;
    constexpr std::size_t kL = TCoeff::kL;
    constexpr std::size_t kM = TCoeff::kM;

    std::vector<double> x(kInputs);
    for (std::size_t i = 0; i < kInputs; ++i) {
        x[i] = std::sin(0.17 * static_cast<double>(i)) + 0.3 * std::cos(0.41 * static_cast<double>(i));
    }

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
    Check(streamed.size() == process.size(), std::format("{} Tick count", name), static_cast<double>(streamed.size()),
          static_cast<double>(process.size()));

    std::span h{TCoeff::kCoeffs};
    std::vector<double> naive = NaiveReference<double>(x, h, kL, kM);
    double max_err = 0.0;
    for (std::size_t i = 0; i < naive.size() && i < process.size(); ++i) {
        max_err = std::max(max_err, std::abs(naive[i] - process[i]));
    }
    Check(max_err < 1e-12, std::format("{} naive match", name), max_err, 1e-12);
}

template <class TCoeff>
std::complex<double> PrototypeResponse(double cycles_per_sample) {
    std::complex<double> step = std::polar(1.0, -2.0 * std::numbers::pi * cycles_per_sample);
    std::complex<double> z{1.0, 0.0};
    std::complex<double> sum{};
    for (double const c : TCoeff::kCoeffs) {
        sum += c * z;
        z *= step;
    }
    return sum;
}

template <class TCoeff>
void CheckPrototypeMask(std::string_view name, double pass_hz, double stop_hz,
                        double ripple_limit_db, double stop_limit_db) {
    double const fs_proto = 160.0 * 44100.0;
    double const fp = pass_hz / fs_proto;
    double const fst = stop_hz / fs_proto;

    auto const dc = std::abs(PrototypeResponse<TCoeff>(0.0));
    Check(std::abs(dc - 1.0) < 1e-5, std::format("{} DC gain", name), std::abs(dc - 1.0), 1e-5);

    double pass_min = 1e9;
    double pass_max = 0.0;
    for (int i = 0; i <= 128; ++i) {
        double const f = fp * static_cast<double>(i) / 128.0;
        double const mag = std::abs(PrototypeResponse<TCoeff>(f));
        pass_min = std::min(pass_min, mag);
        pass_max = std::max(pass_max, mag);
    }
    double const ripple_db = 20.0 * std::log10(pass_max / pass_min);
    Check(ripple_db < ripple_limit_db, std::format("{} passband ripple dB", name), ripple_db,
          ripple_limit_db);

    double stop_max = 0.0;
    constexpr int kStopPoints = 1024;
    for (int i = 0; i <= kStopPoints; ++i) {
        double const f = fst + (0.5 - fst) * static_cast<double>(i) / kStopPoints;
        stop_max = std::max(stop_max, std::abs(PrototypeResponse<TCoeff>(f)));
    }
    double const stop_db = -20.0 * std::log10(std::max(stop_max, 1e-30));
    Check(stop_db > stop_limit_db, std::format("{} stopband dB", name), stop_db, stop_limit_db);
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
    constexpr double kF0 = 1000.0;
    constexpr double kImageHz = kFsOut - (kFsIn - kF0);  // 4.9 kHz image landing in output band
    constexpr std::size_t kInputs = 4410;                // 0.1 s at 44.1 kHz
    constexpr std::size_t kDiscard = 480;                // 0.01 s
    constexpr std::size_t kAnalyze = 2400;               // 0.05 s, 20 Hz grid

    std::vector<float> x(kInputs);
    for (std::size_t i = 0; i < kInputs; ++i) {
        double const t = static_cast<double>(i) / kFsIn;
        x[i] = static_cast<float>(std::sin(2.0 * std::numbers::pi * kF0 * t));
    }

    PolyphaseResamplerFir<float, Remez44100To48000> resampler;
    resampler.Reset();
    std::vector<float> y = resampler.Process(x);
    Check(y.size() == 4800, "44.1k->48k output count", static_cast<double>(y.size()), 4800.0);

    std::span analyze{y.data() + kDiscard, kAnalyze};
    double const sig = std::abs(Project(analyze, kF0, kFsOut));
    double const image = std::abs(Project(analyze, kImageHz, kFsOut));
    double const image_db = 20.0 * std::log10(std::max(image, 1e-12) / sig);
    Check(std::abs(sig - 1.0) < 1e-3, "44.1k->48k tone gain", sig, 1.0);
    Check(image_db < -80.0, "44.1k->48k image rejection dB", image_db, -80.0);
}

void CheckTone48000To44100() {
    constexpr double kFsIn = 48000.0;
    constexpr double kFsOut = 44100.0;
    constexpr double kF0 = 1000.0;
    constexpr double kImageHz = (kFsIn - kF0) - kFsOut;  // 2.9 kHz image landing in output band
    constexpr std::size_t kInputs = 4800;                // 0.1 s at 48 kHz
    constexpr std::size_t kDiscard = 1000;
    constexpr std::size_t kAnalyze = 2205;               // 0.05 s, 20 Hz grid

    std::vector<float> x(kInputs);
    for (std::size_t i = 0; i < kInputs; ++i) {
        double const t = static_cast<double>(i) / kFsIn;
        x[i] = static_cast<float>(std::sin(2.0 * std::numbers::pi * kF0 * t));
    }

    PolyphaseResamplerFir<float, Remez48000To44100> resampler;
    resampler.Reset();
    std::vector<float> y = resampler.Process(x);
    Check(y.size() == 4410, "48k->44.1k output count", static_cast<double>(y.size()), 4410.0);

    std::span analyze{y.data() + kDiscard, kAnalyze};
    double const sig = std::abs(Project(analyze, kF0, kFsOut));
    double const image = std::abs(Project(analyze, kImageHz, kFsOut));
    double const image_db = 20.0 * std::log10(std::max(image, 1e-12) / sig);
    Check(std::abs(sig - 1.0) < 1e-3, "48k->44.1k tone gain", sig, 1.0);
    Check(image_db < -80.0, "48k->44.1k image rejection dB", image_db, -80.0);
}

void CheckRoundTrip() {
    constexpr double kFsIn = 44100.0;
    constexpr double kFsMid = 48000.0;
    constexpr double kF0 = 1000.0;
    constexpr std::size_t kInputs = 4410;
    constexpr std::size_t kDiscard = 1000;
    constexpr std::size_t kAnalyze = 2205;

    std::vector<float> x(kInputs);
    for (std::size_t i = 0; i < kInputs; ++i) {
        double const t = static_cast<double>(i) / kFsIn;
        x[i] = static_cast<float>(std::sin(2.0 * std::numbers::pi * kF0 * t));
    }

    PolyphaseResamplerFir<float, Remez44100To48000> up;
    PolyphaseResamplerFir<float, Remez48000To44100> down;
    up.Reset();
    down.Reset();
    std::vector<float> mid = up.Process(x);
    std::vector<float> y = down.Process(mid);
    Check(y.size() == kInputs, "round-trip output count", static_cast<double>(y.size()),
          static_cast<double>(kInputs));

    std::span analyze{y.data() + kDiscard, kAnalyze};
    double const sig = std::abs(Project(analyze, kF0, kFsIn));
    Check(std::abs(sig - 1.0) < 1e-3, "round-trip tone gain", sig, 1.0);
}
} // namespace

int main() {
    static_assert(Kaiser44100To48000Fast::kL == 160 && Kaiser44100To48000Fast::kM == 147);
    static_assert(Kaiser48000To44100Best::kL == 147 && Kaiser48000To44100Best::kM == 160);
    static_assert(!Kaiser44100To48000Fast::kUseDoubleKernel);
    static_assert(Kaiser44100To48000Best::kUseDoubleKernel);

    CheckNaiveMatch<SmallUp32>("3/2");
    CheckNaiveMatch<SmallDown23>("2/3");
    CheckPrototypeMask<Kaiser44100To48000Fast>("Fast", 16000.0, 22500.0, 0.001, 125.0);
    CheckPrototypeMask<Kaiser44100To48000Medium>("Medium", 18000.0, 24000.0, 0.001, 120.0);
    CheckPrototypeMask<Kaiser44100To48000High>("High", 19500.0, 24000.0, 0.001, 140.0);
    CheckPrototypeMask<Kaiser44100To48000Best>("Best", 19500.0, 24000.0, 0.001, 158.0);
    CheckTone44100To48000();
    CheckTone48000To44100();
    CheckRoundTrip();

    if (g_failures != 0) {
        std::cout << std::format("{} check(s) failed\n", g_failures);
        return 1;
    }
    std::cout << "all checks passed\n";
    return 0;
}
