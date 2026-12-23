#pragma once

#if defined(QWQDSP_HAVE_IPP)
#include "backend/ipp_dct.hpp"
#elif defined(QWQDSP_HAVE_ACCELERATE)
#include "backend/accelerate_dct.hpp"
#else
#include "backend/fft_dct.hpp"
#endif

#include <bit>
#include <cassert>
#include <cstddef>
#include <span>

namespace qwqdsp_spectral {

/**
 * @brief Unnormalized DCT-II / III / IV, selects IPP > Accelerate > FFT backend
 *
 * For length N:
 *   Dct2: X[k] = sum_{n=0}^{N-1} x[n] cos(pi * k * (n + 1/2) / N)
 *   Dct3: X[k] = x[0]/2 + sum_{n=1}^{N-1} x[n] cos(pi * n * (k + 1/2) / N)
 *   Dct4: X[k] = sum_{n=0}^{N-1} x[n] cos(pi * (n + 1/2) * (k + 1/2) / N)
 *
 * Dct2 and Dct3 are inverse pairs up to the 2/N factor, Dct4 is self-inverse
 * up to the 2/N factor. Input and output may alias, but must have size N.
 */
class DCT {
public:
    void Init(size_t size) {
        assert(std::has_single_bit(size));
        backend_.Init(size);
        size_ = size;
    }

    size_t Size() const noexcept {
        return size_;
    }

    void Dct2(std::span<const float> input, std::span<float> output) noexcept {
        assert(input.size() == size_ && output.size() == size_);
        backend_.Dct2(input.data(), output.data());
    }

    void Dct3(std::span<const float> input, std::span<float> output) noexcept {
        assert(input.size() == size_ && output.size() == size_);
        backend_.Dct3(input.data(), output.data());
    }

    void Dct4(std::span<const float> input, std::span<float> output) noexcept {
        assert(input.size() == size_ && output.size() == size_);
        backend_.Dct4(input.data(), output.data());
    }

private:
    size_t size_{};
#if defined(QWQDSP_HAVE_IPP)
    IppDCT backend_;
#elif defined(QWQDSP_HAVE_ACCELERATE)
    AccelerateDCT backend_;
#else
    FftDCT backend_;
#endif
};

} // namespace qwqdsp_spectral
