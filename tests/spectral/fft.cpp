#include <qwqdsp/spectral/complex_fft.hpp>
#include <qwqdsp/spectral/real_fft.hpp>

#include <cmath>
#include <complex>
#include <cstddef>
#include <iostream>
#include <numbers>
#include <vector>

namespace {

using Complex = std::complex<double>;

Complex DftBin(const std::vector<float>& real, const std::vector<float>& imag, std::size_t bin) {
    Complex sum{};
    for (std::size_t i = 0; i < real.size(); ++i) {
        const double phase = -2.0 * std::numbers::pi * bin * i / real.size();
        sum += Complex{real[i], imag[i]} * std::polar(1.0, phase);
    }
    return sum;
}

bool Near(Complex actual, Complex expected) {
    return std::abs(actual - expected) <= 3e-5 * (1.0 + std::abs(expected));
}

bool CheckReal(qwqdsp_spectral::RealFFT& fft, const std::vector<float>& signal) {
    const auto size = signal.size();
    fft.Init(size);
    if (fft.FFTSize() != size || fft.NumBins() != size / 2 + 1) {
        return false;
    }
    const std::vector<float> zero(size);
    std::vector<float> storage(2 * fft.NumBins() + 1);
    // Offset the caller's buffer so it does not require PFFFT alignment.
    auto* spectrum = storage.data() + 1;
    fft.FFT(signal.data(), spectrum);
    for (std::size_t bin = 0; bin < fft.NumBins(); ++bin) {
        if (!Near({spectrum[2 * bin], spectrum[2 * bin + 1]}, DftBin(signal, zero, bin))) {
            return false;
        }
    }
    if (spectrum[1] != 0.0f || spectrum[2 * fft.NumBins() - 1] != 0.0f) {
        return false;
    }
    fft.IFFT(spectrum, spectrum);
    for (std::size_t i = 0; i < size; ++i) {
        if (!Near(spectrum[i], signal[i])) {
            return false;
        }
    }
    return true;
}

bool CheckComplex(qwqdsp_spectral::ComplexFFT& fft, const std::vector<float>& signal,
                  const std::vector<float>& quadrature) {
    const auto size = signal.size();
    fft.Init(size);
    if (fft.FFTSize() != size || fft.NumBins() != size) {
        return false;
    }
    auto real = signal;
    auto imag = quadrature;
    fft.FFT(real.data(), imag.data(), real.data(), imag.data());
    for (std::size_t bin = 0; bin < size; ++bin) {
        if (!Near({real[bin], imag[bin]}, DftBin(signal, quadrature, bin))) {
            return false;
        }
    }
    fft.IFFT(real.data(), imag.data(), real.data(), imag.data());
    for (std::size_t i = 0; i < size; ++i) {
        if (!Near({real[i], imag[i]}, {signal[i], quadrature[i]})) {
            return false;
        }
    }
    return true;
}

} // namespace

int main() {
    qwqdsp_spectral::RealFFT real_fft;
    qwqdsp_spectral::ComplexFFT complex_fft;
    for (const std::size_t size : {2, 4, 8, 16, 32, 64, 256}) {
        std::vector<float> real(size);
        std::vector<float> imag(size);
        for (std::size_t i = 0; i < size; ++i) {
            real[i] = std::sin(0.41 * i) + 0.3f + (i % 2 == 0 ? 0.2f : -0.2f);
            imag[i] = std::cos(0.28 * i) - 0.1f;
        }
        if (!CheckReal(real_fft, real) || !CheckComplex(complex_fft, real, imag)) {
            std::cerr << "FFT verification failed at length " << size << '\n';
            return 1;
        }
    }
}
