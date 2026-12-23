#ifdef QWQDSP_HAVE_ACCELERATE
#pragma once
#include "fft_dct.hpp"
#include <Accelerate/Accelerate.h>
#include <algorithm>
#include <bit>
#include <cassert>
#include <cstddef>
#include <vector>

namespace qwqdsp_spectral {

/**
 * @brief DCT-II / III / IV implementation backed by Accelerate vDSP
 *
 * vDSP DCT setups accept lengths f * 2^n with f in {1, 3, 5, 15} and n >= 4
 * and use the same unnormalized convention as FftDCT. Smaller lengths fall
 * back to the FFT-based implementation.
 */
class AccelerateDCT {
public:
    ~AccelerateDCT() {
        Release();
    }

    void Init(size_t size) {
        Release();
        assert(size > 0);
        size_ = size;
        native_ = std::has_single_bit(size) && size >= 16;
        if (native_) {
            setup2_ = vDSP_DCT_CreateSetup(nullptr, static_cast<vDSP_Length>(size), vDSP_DCT_II);
            setup3_ = vDSP_DCT_CreateSetup(nullptr, static_cast<vDSP_Length>(size), vDSP_DCT_III);
            setup4_ = vDSP_DCT_CreateSetup(nullptr, static_cast<vDSP_Length>(size), vDSP_DCT_IV);
            assert(setup2_ != nullptr && setup3_ != nullptr && setup4_ != nullptr);
            scratch_.resize(size);
        }
        else {
            fallback_.Init(size);
        }
    }

    void Dct2(const float* input, float* output) noexcept {
        if (native_) {
            Execute(setup2_, input, output);
        }
        else {
            fallback_.Dct2(input, output);
        }
    }

    void Dct3(const float* input, float* output) noexcept {
        if (native_) {
            Execute(setup3_, input, output);
        }
        else {
            fallback_.Dct3(input, output);
        }
    }

    void Dct4(const float* input, float* output) noexcept {
        if (native_) {
            Execute(setup4_, input, output);
        }
        else {
            fallback_.Dct4(input, output);
        }
    }

private:
    void Execute(vDSP_DFT_Setup setup, const float* input, float* output) noexcept {
        if (input == output) {
            std::copy_n(input, size_, scratch_.begin());
            vDSP_DCT_Execute(setup, scratch_.data(), output);
        }
        else {
            vDSP_DCT_Execute(setup, input, output);
        }
    }

    void Release() noexcept {
        if (setup2_ != nullptr) {
            vDSP_DFT_DestroySetup(setup2_);
            setup2_ = nullptr;
        }
        if (setup3_ != nullptr) {
            vDSP_DFT_DestroySetup(setup3_);
            setup3_ = nullptr;
        }
        if (setup4_ != nullptr) {
            vDSP_DFT_DestroySetup(setup4_);
            setup4_ = nullptr;
        }
    }

    size_t size_{};
    bool native_{};
    vDSP_DFT_Setup setup2_{};
    vDSP_DFT_Setup setup3_{};
    vDSP_DFT_Setup setup4_{};
    std::vector<float> scratch_;
    FftDCT fallback_;
};

} // namespace qwqdsp_spectral
#endif
