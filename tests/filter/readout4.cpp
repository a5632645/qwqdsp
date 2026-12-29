#include <qwqdsp/filter/readout4.hpp>
#include <qwqdsp/filter/linkwitz_riley.hpp>
#include <algorithm>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <type_traits>
#include <vector>

namespace {
using namespace qwqdsp_filter;
using Matrix = Readout4<>;
using Svf = Readout4<Readout4Mode::Svf>;
using Bands = Matrix::Bands;
using Complex = std::complex<double>;

void Check(bool ok, char const* what) {
    if (!ok) {
        std::fprintf(stderr, "Failed %s\n", what);
        std::exit(1);
    }
}

struct Error {
    double diff_{};
    double energy_{};
    void Add(double a, double b) {
        Check(std::isfinite(a) && std::isfinite(b), "nonfinite sample");
        diff_ += (a - b) * (a - b);
        energy_ += b * b;
    }
    double Relative() const {
        return std::sqrt(diff_ / std::max(1.e-300, energy_));
    }
};

struct Control {
    Bands env_{};
    Bands Tick(Bands x) {
        for (int j = 0; j < 3; ++j) {
            float a = std::abs(x[j]);
            env_[j] += (a > env_[j] ? .01f : .0004f) * (a - env_[j]);
            x[j] = std::clamp(.2f / (.05f + env_[j]), .25f, 4.f);
        }
        return x;
    }
};

Complex Reference(Bands cuts, Bands gain, double frequency) {
    auto [lo, hi, fs] = cuts;
    auto warp = [fs](double f) { return std::tan(std::numbers::pi * f / fs); };
    double r = warp(lo) / warp(hi);
    Complex s(0, warp(frequency) / warp(lo));
    auto factor = [](Complex x) { return 1. + std::numbers::sqrt2 * x + x * x; };
    double a = std::sqrt(double(gain[0]));
    double e = r * r * std::sqrt(double(gain[2]));
    double c = 2 * std::sqrt(a * e) + std::sqrt((1 + r*r*r*r) * gain[1] + 2 * a * e);
    double b = std::sqrt(2 * a * c);
    double d = std::sqrt(2 * e * c);
    Complex n = a + s * (b + s * (c + s * (d + s * e)));
    Complex y = n / (factor(s) * factor(r * s));
    return y * y;
}

template<class Filter>
void Static(Bands cuts, double& mag, double& phase) {
    auto [lo, hi, fs] = cuts;
    Filter action;
    action.SetCutoff(lo, hi, fs);
    static constexpr Bands kGains[]{{1, 1, 1}, {4, .25f, 4}, {.25f, 4, .25f}, {4, .5f, 1.5f}};
    auto count = std::size_t(12 * fs / std::min(lo, fs / 2 - hi)) + 128;
    std::vector<float> ir(count);
    for (auto gain : kGains) {
        action.Reset();
        auto mix = action.Prepare(gain);
        for (std::size_t n = 0; n < count; ++n) ir[n] = action.Apply(n == 0 ? 1.f : 0.f, mix);
        for (float f : {0.f, lo / 2, lo, (lo + hi) / 2, hi, (hi + fs / 2) / 2, fs / 2}) {
            Complex step = std::polar(1., -2 * std::numbers::pi * f / fs);
            Complex response{};
            for (auto it = ir.rbegin(); it != ir.rend(); ++it) response = response * step + double(*it);
            Complex ratio = response / Reference(cuts, gain, f);
            Check(std::isfinite(std::abs(ratio)), "impulse response");
            mag = std::max(mag, std::abs(20 * std::log10(std::abs(ratio))));
            phase = std::max(phase, std::abs(std::arg(ratio)) * 180 / std::numbers::pi);
        }
    }
}

template<class Filter, class Other>
void Test(Bands cuts) {
    auto [lo, hi, fs] = cuts;
    double mag = 0;
    double phase = 0;
    Static<Filter>(cuts, mag, phase);
    std::mt19937 rng(127);
    std::uniform_real_distribution<float> noise(-1, 1);
    Filter single;
    single.SetCutoff(lo, hi, fs);
    auto history = single;
    auto linked = single;
    auto batch = single;
    auto analysis = single;
    Other basis;
    basis.SetCutoff(lo, hi, fs);
    Other other{};
    other.SetCutoff(lo, hi, fs);
    LinkwitzRiley4ThreeWay split{};
    split.SetCutoff(lo, hi, fs);
    Other full_other{};
    Filter full;
    full_other.SetCutoff(lo, hi, fs);
    full.SetCutoff(lo, hi, fs);
    auto streamed = full;
    Control a;
    Control b;
    Control c;
    Error versus_other;
    Error versus_split;
    Error versus_full;
    Error versus_single;
    Error versus_stream;
    std::array<float, 1025> data{};
    std::array<float, 1025> expected;
    std::array<Bands, 1025> gains;
    for (int round = 0; round < 5; ++round) {
        for (int n : {0, 1, 2, 3, 4, 7, 17, 63, 64, 65, 127, 128, 129, 255, 512, 1025}) {
            for (int i = 0; i < n; ++i) {
                float x = noise(rng);
                Bands g{1, 1, 1};
                if (i % 5 && round != 1) {
                    for (auto& t : g) t = std::pow(10.f, 1.5f * noise(rng));
                } else if (i % 2) g.fill(.7f);
                gains[i] = g;
                data[i] = x;
                float y = single.Tick(x, g);
                expected[i] = y;
                if (i % 5 == 0 || round == 1) Check(y == x * g[0], "equal gains");
                Check(linked.Apply(-x, single.Prepare(g)) == -y, "linked channel");
                float alternate = history.Tick(x, i % 7 ? Bands{1, 1, 1} : g);
                if (i % 7 == 0) Check(y == alternate, "gain history");
                versus_other.Add(y, other.Tick(x, g));
                auto frame = analysis.Analyze(x);
                auto reference_frame = basis.Analyze(x);
                for (int j = 0; j < 4; ++j) {
                    Check(std::abs(frame.low[j] - reference_frame.low[j]) < 1e-8, "low basis");
                    Check(std::abs(frame.high[j] - reference_frame.high[j]) < 1e-8, "high basis");
                }
                Check(std::abs(frame.top - reference_frame.top) < 1e-8, "top basis");
                auto bands = analysis.Detect(frame);
                auto reference = split.Tick(x, LinkwitzRiley4ThreeWay::Mode::Symmetric);
                for (int j = 0; j < 3; ++j) versus_split.Add(bands[j], reference[j]);
            }
            auto copy = data;
            batch.ApplyBatch(std::span(data).first(n), std::span(gains).first(n));
            for (int i = 0; i < n; ++i) {
                versus_single.Add(data[i], expected[i]);
                if (i % 5 == 0 || round == 1) Check(data[i] == expected[i], "block equal gains");
                data[i] = full.TickControlled(copy[i], a);
                versus_full.Add(data[i], full_other.TickControlled(copy[i], b));
            }
            streamed.ProcessBlock(std::span(copy).first(n), c);
            for (int i = 0; i < n; ++i) versus_stream.Add(copy[i], data[i]);
        }
    }
    single.Reset();
    full.Reset();
    for (int i = 0; i < 128; ++i) {
        Check(single.Tick(0, {.1f, 1, 10}) == 0, "action reset");
        Check(full.TickControlled(0, a) == 0, "full reset");
    }
    std::printf("%s,%.1f,%.1f,%.0f,%.5g,%.5g,%.5g,%.5g,%.5g,%.5g,%.5g\n",
                std::is_same_v<Filter, Matrix> ? "matrix" : "svf", lo, hi, fs,
                mag, phase, versus_other.Relative(), versus_split.Relative(), versus_full.Relative(),
                versus_single.Relative(), versus_stream.Relative());
    Check(mag < 2e-5 && phase < 2e-4, "analytic response");
    Check(versus_other.Relative() < 1e-4 && versus_split.Relative() < 1e-4 &&
          versus_full.Relative() < 1e-4, "cross-implementation agreement");
    Check(versus_single.Relative() < 1e-7 && versus_stream.Relative() < 1e-7, "block boundaries");
}

} // namespace

int main() {
    std::puts("mode,low,high,fs,max_db,max_deg,action_rel,detector_rel,full_rel,batch_rel,stream_rel");
    static constexpr Bands kCuts[]{{88.3f, 2500, 48000}, {250, 2500, 48000}, {500, 2000, 48000},
                                   {1000, 1100, 48000}, {1000, 1000, 48000}, {20, 21000, 44100},
                                   {900, 910, 96000}, {20, 100, 192000}, {20, 20, 192000},
                                   {23950, 23980, 48000}, {20, 23980, 48000}};
    for (auto cuts : kCuts) {
        Test<Matrix, Svf>(cuts);
        Test<Svf, Matrix>(cuts);
    }
}
