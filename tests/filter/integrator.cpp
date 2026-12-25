#include "qwqdsp/misc/integrator.hpp"
#include <algorithm>
#include <complex>
#include <iostream>
#include <numbers>

template <class T>
bool Check(int rate) {
    qwqdsp_misc::TwoPoleIntegrator<T> filter;
    filter.SetSampleRate(T(rate));
    double const low = 40.0 / rate;
    double peak = 0;
    for (int i = 0; i <= 120000; ++i) {
        double const w = std::numbers::pi * (low + (1 - low) * i / 120000);
        double const error = 20 * std::log10(w / filter.InverseGain(T(w)));
        if (!(std::abs(error) < 0.079))
            return false;
        peak = std::max(peak, std::abs(error));
    }
    std::cout << "Peak error (dB): " << peak << '\n';

    // Independently measure the impulse response at the ripple extrema.
    for (double f : {0., low, .01817731, .54572003, .83945624, .95958903, 1.}) {
        filter.Reset();
        double const w = std::numbers::pi * f;
        std::complex<double> sum{};
        for (int i = 0; i < rate; ++i)
            sum += double(filter.Tick(T(i == 0))) * std::polar(1., -w * i);
        if (!(std::abs(std::abs(sum) * filter.InverseGain(T(w)) - 1) < 5e-4))
            return false;
    }
    filter.Reset();
    return filter.Tick(0) == 0;
}

int main() {
    for (int rate : {8000, 44100, 48000, 96000, 192000, 384000, 768000}) {
        if (!Check<float>(rate) || !Check<double>(rate))
            return 1;
    }
    return 0;
}
