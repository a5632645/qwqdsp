#pragma once
#include "pffft_plan.hpp"

namespace qwqdsp_spectral {

class PffftRealFFT {
public:
    void Init(std::size_t fft_size) {
        plan_.Init(fft_size, PFFFT_REAL);
    }

    void FFT(const float* input, float* output) noexcept {
        const auto size = GetFFTSize();
        auto* buffer = plan_.Buffer();
        std::copy_n(input, size, buffer);
        std::fill(buffer + size, buffer + plan_.BufferSize(), 0.0f);
        plan_.Transform(PFFFT_FORWARD);

        output[0] = buffer[0];
        output[1] = 0.0f;
        if (size == 1) {
            return;
        }
        output[size] = buffer[1];
        output[size + 1] = 0.0f;
        for (std::size_t bin = 1; bin < size / 2; ++bin) {
            const auto packed = 2 * bin * plan_.BinStride();
            output[2 * bin] = buffer[packed];
            output[2 * bin + 1] = buffer[packed + 1];
        }
    }

    void IFFT(const float* input, float* output) noexcept {
        const auto size = GetFFTSize();
        auto* buffer = plan_.Buffer();
        if (plan_.BinStride() != 1) {
            std::fill_n(buffer, plan_.BufferSize(), 0.0f);
        }

        // PFFFT packs Nyquist into the imaginary slot of DC.
        buffer[0] = input[0];
        buffer[1] = size > 1 ? input[size] : 0.0f;
        for (std::size_t bin = 1; bin < size / 2; ++bin) {
            const auto packed = 2 * bin * plan_.BinStride();
            buffer[packed] = input[2 * bin];
            buffer[packed + 1] = input[2 * bin + 1];
        }
        plan_.Transform(PFFFT_BACKWARD);

        const float gain = 1.0f / static_cast<float>(size);
        for (std::size_t i = 0; i < size; ++i) {
            output[i] = buffer[i] * gain;
        }
    }

    std::size_t GetFFTSize() const noexcept { return plan_.FFTSize(); }

private:
    detail::PffftPlan plan_;
};

} // namespace qwqdsp_spectral
