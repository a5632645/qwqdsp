#include "single_sine.hpp"
#include <chrono>
#include <cstdio>
#include <type_traits>
#include <vector>

namespace {
using namespace single_sine;

constexpr int kSamples = 1 << 17;
constexpr double kInitialPhase = 0.731;

struct Vicanek {
    qwqdsp_oscillator::VicSineOscT<true, 256> osc_;

    void Reset(double phase) { osc_.Reset(float(phase)); }
    void SetFreq(float frequency) { osc_.SetFreq(frequency, float(kSampleRate)); }
    float Tick() { return osc_.Tick(); }
};

template<class Osc, int kBlock>
void Render(const float* frequencies, float* output) {
    Osc osc;
    osc.Reset(kInitialPhase);
    if constexpr (std::is_same_v<Osc, BatchPolynomial>) {
        osc.Render(frequencies, output, kSamples);
    } else {
        for (int i = 0; i < kSamples; i += kBlock) {
            osc.SetFreq(frequencies[i]);
            if constexpr (std::is_same_v<Osc, ParallelResonator>) {
                osc.Render(output + i, kBlock);
            } else {
                for (int j = i; j < i + kBlock; ++j)
                    output[j] = osc.Tick();
            }
        }
    }
}

template<int kBlock>
void Compare(const char* mode) {
    std::vector<float> frequencies(kSamples), output(kSamples);
    std::vector<double> reference(kSamples);
    double phase = kInitialPhase;
    for (int i = 0; i < kSamples; ++i) {
        frequencies[i] = kBlock == kSamples ? 440.f :
            float(10000 + 9900 * std::sin(kTau * i / 480));
        phase = std::remainder(phase + frequencies[i - i % kBlock] * (kTau / kSampleRate), kTau);
        reference[i] = std::sin(phase);
    }

    std::printf("\n%-23s %12s %14s\n", mode, "ns/sample", "max abs error");
    auto measure = [&]<class Osc>(const char* name) {
        using Clock = std::chrono::steady_clock;
        std::array<double, 7> times{};
        double peak = 0;
        for (double& time : times) {
            auto start = Clock::now();
            Render<Osc, kBlock>(frequencies.data(), output.data());
            time = std::chrono::duration<double, std::nano>(Clock::now() - start).count() / kSamples;
            for (int i = 0; i < kSamples; ++i) {
                double error = std::abs(output[i] - reference[i]);
                if (!std::isfinite(error)) error = INFINITY;
                peak = std::max(peak, error);
            }
        }
        std::sort(times.begin(), times.end());
        std::printf("%-23s %12.3f %14.4g\n", name, times[times.size() / 2], peak);
    };

    measure.template operator()<Vicanek>("Vicanek flip + Newton");
    measure.template operator()<MergedShears>("Merged shears");
    measure.template operator()<Rotation<false>>("Rotation");
    measure.template operator()<Rotation<true>>("Fast rotation");
    measure.template operator()<Resonator>("Resonator");
    measure.template operator()<Table>("TableSineV3");
    measure.template operator()<Polynomial>("Minimax 9");
    measure.template operator()<Quadratic<8>>("Quadratic 256");
    measure.template operator()<Quadratic<9>>("Quadratic 512");
    measure.template operator()<Quadratic<10>>("Quadratic 1024");
    if constexpr (kBlock == 1)
        measure.template operator()<BatchPolynomial>("Batch minimax 9");
    else
        measure.template operator()<ParallelResonator>("Parallel resonator");
}
}

int main() {
    Compare<kSamples>("440 Hz");
    Compare<64>("FM / 64 samples");
    Compare<1>("FM / sample");
}
