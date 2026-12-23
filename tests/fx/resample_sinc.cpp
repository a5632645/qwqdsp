#include <qwqdsp/multirate/resample.hpp>
#include <cstdio>

int main() {
    qwqdsp_multirate::Resample resampler;
    resampler.Init(100, 127, 128);
    std::vector<float> const dc(480, 0.75f);
    if (!resampler.Process({}).empty() || resampler.Process(dc) != dc)
        return 1;

    for (double ratio : {44100.0 / 48000, 2.0, 1.0 / 6, 1.0}) {
        resampler.SetRatio(ratio);
        auto const output = resampler.Process(dc);
        if (output.size() != std::ceil(dc.size() * ratio))
            return 2;
        for (float value : output) {
            if (!(std::abs(value - 0.75f) < 1e-6f))
                return 3;
        }
    }

    std::vector<float> input(4800);
    qwqdsp_multirate::Resample legacy;
    legacy.Init(48000, 8000, 100, 127, 128);
    resampler.SetRatio(1.0 / 6);
    for (int frequency : {3200, 4100}) {
        for (size_t i = 0; i < input.size(); ++i)
            input[i] = static_cast<float>(std::sin(2 * std::numbers::pi * frequency * i / 48000));
        auto const output = resampler.Process(input);
        if (output.size() != 800 || output != legacy.Process(input))
            return 4;
        double peak_error = 0.0;
        for (size_t i = 64; i < output.size() - 64; ++i) {
            double const expected = frequency < 4000 ? input[6 * i] : 0.0;
            peak_error = std::max(peak_error, std::abs(output[i] - expected));
        }
        std::printf("%d Hz peak error: %.9g\n", frequency, peak_error);
        if (!(peak_error < 1e-4))
            return 5;
    }

    resampler.SetRatio(44100.0 / 48000);
    auto const output = resampler.Process(input);
    if (output.size() != 4410)
        return 6;
    for (size_t i = 64; i < output.size() - 64; ++i) {
        double const expected = std::sin(2 * std::numbers::pi * 4100 * i / 44100);
        if (!(std::abs(output[i] - expected) < 1e-4))
            return 7;
    }

    for (float atten : {60.0f, 100.0f}) {
        resampler.Init(atten, 63, 128);
        double const beta = qwqdsp_window::Kaiser::Beta(atten);
        double const cutoff = 1.0 - std::hypot(1.0, beta / std::numbers::pi) / 31.0;
        for (double ratio : {1.5, 0.75, 1.0 / 6}) {
            resampler.SetRatio(ratio);
            double const scale = std::min(1.0, ratio);
            for (double frequency : {cutoff, 1.0}) {
                for (size_t i = 0; i < input.size(); ++i)
                    input[i] = static_cast<float>(std::cos(std::numbers::pi * frequency * scale * (i - 2400.0)));
                auto const response = resampler.Process(input);
                double const gain = response[static_cast<size_t>(2400 * ratio)];
                double const expected = frequency == cutoff ? 0.5 : 0.0;
                std::printf("%.0f dB ratio %.4f frequency %.5f gain %.9g\n", atten, ratio, frequency, gain);
                double const tolerance = frequency == cutoff ? 5e-4 : 2.5 * std::pow(10.0, -atten / 20.0);
                if (!(std::abs(gain - expected) < tolerance))
                    return 8;
            }
        }
    }
    resampler.Init(100, 3, 8);
    if (resampler.Process(dc) != dc)
        return 9;
}
