#include <qwqdsp/fx/delay_line.hpp>
#include <cstdio>

using namespace qwqdsp_fx;
using Causal = DelayLine<DelayLineInterp::MinimumPhaseSinc>;

int main() {
    Causal line;
    line.InitSamples(512, 4.0f);
    for (int i = 0; i < 2048; ++i)
        line.Push(1.0f);
    for (float speed : {0.0f, 1.0f, -1.5f, 2.0f, 4.0f}) {
        for (int p = 0; p < 128; ++p) {
            float const delay = p / 128.0f;
            if (line.GetAfterPush(delay, speed) != 1.0f ||
                line.GetBeforePush(delay + 1, -speed) != 1.0f)
                return 1;
        }
        line.Reset();
        double moment{};
        double gain{};
        for (int i = 0; i < 260; ++i) {
            line.Push(i == 0 ? 1.0f : 0.0f);
            float const y = line.GetAfterPush(0, speed);
            if (speed == 1 && y != line.GetBeforePush(1))
                return 2;
            moment += i * y;
            gain += y;
        }
        std::printf("speed %.2f DC delay %.5f samples\n", speed, moment / gain);
        double const expected_delay = 3.18955 * std::max(1.0f, std::abs(speed));
        if (!(std::abs(gain - 1) < 1e-5 && std::abs(moment / gain - expected_delay) < 0.005))
            return 3;
        for (int i = 0; i < 1024; ++i)
            line.Push(1.0f);
    }

    DelayLine<DelayLineInterp::Sinc> sinc;
    sinc.Init(1024);
    for (int n = 0; n < 1024; ++n)
        sinc.Push(static_cast<float>(std::cos(0.8 * std::numbers::pi * (n - 1000))));
    for (int i = 0; i <= 512; ++i) {
        float const phase = i / 512.0f;
        double const expected = std::cos(0.8 * std::numbers::pi * phase);
        if (!(std::abs(sinc.GetBeforePush(24.0f - phase) - expected) < 0.003))
            return 5;
    }
    for (double frequency : {0.05, 0.32}) {
        for (int n = 0; n < 2048; ++n) {
            float const x = static_cast<float>(std::sin(2 * std::numbers::pi * frequency * n));
            line.Push(x);
            sinc.Push(x);
        }
        double peak{};
        double reference{};
        for (int n = 0; n < 256; ++n) {
            float const delay = 420.25f - n - 4.0f * std::sin(0.05f * n);
            float const speed = 2.0f + 4.0f * (std::sin(0.05f * n) - std::sin(0.05f * (n - 1)));
            float const x = static_cast<float>(std::sin(2 * std::numbers::pi * frequency * (2048 + n)));
            line.Push(x);
            sinc.Push(x);
            peak = std::max(peak, std::abs(static_cast<double>(line.GetAfterPush(delay, speed))));
            reference = std::max(reference, std::abs(static_cast<double>(sinc.GetAfterPush(delay))));
        }
        std::printf("%.2f cycles/sample peak: causal %.9g, sinc %.9g\n", frequency, peak, reference);
        if (!(reference > 0.95 && (frequency < 0.1 ? peak > 0.99 : peak < 0.0001)))
            return 4;
    }
}
