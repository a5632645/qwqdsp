#pragma once
#include "pffft_plan.hpp"

namespace qwqdsp_spectral {

class PffftComplexFFT {
public:
    void Init(std::size_t fft_size) {
        plan_.Init(fft_size, PFFFT_COMPLEX);
    }

    void FFT(const float* in_real, const float* in_imag, float* out_real, float* out_imag) noexcept {
        const auto size = plan_.FFTSize();
        auto* buffer = plan_.Buffer();
        for (std::size_t i = 0; i < size; ++i) {
            buffer[2 * i] = in_real[i];
            buffer[2 * i + 1] = in_imag[i];
        }
        std::fill(buffer + 2 * size, buffer + plan_.BufferSize(), 0.0f);
        plan_.Transform(PFFFT_FORWARD);

        for (std::size_t bin = 0; bin < size; ++bin) {
            const auto packed = 2 * bin * plan_.BinStride();
            out_real[bin] = buffer[packed];
            out_imag[bin] = buffer[packed + 1];
        }
    }

    void IFFT(const float* in_real, const float* in_imag, float* out_real, float* out_imag) noexcept {
        const auto size = plan_.FFTSize();
        auto* buffer = plan_.Buffer();
        if (plan_.BinStride() != 1) {
            std::fill_n(buffer, plan_.BufferSize(), 0.0f);
        }
        for (std::size_t bin = 0; bin < size; ++bin) {
            const auto packed = 2 * bin * plan_.BinStride();
            buffer[packed] = in_real[bin];
            buffer[packed + 1] = in_imag[bin];
        }
        plan_.Transform(PFFFT_BACKWARD);

        const float gain = 1.0f / static_cast<float>(size);
        for (std::size_t i = 0; i < size; ++i) {
            out_real[i] = buffer[2 * i] * gain;
            out_imag[i] = buffer[2 * i + 1] * gain;
        }
    }

private:
    detail::PffftPlan plan_;
};

} // namespace qwqdsp_spectral
