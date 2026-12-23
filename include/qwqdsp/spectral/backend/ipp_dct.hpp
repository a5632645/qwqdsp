#ifdef QWQDSP_HAVE_IPP
#pragma once
#include "fft_dct.hpp"
#include <ipp/ipps.h>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <vector>

namespace qwqdsp_spectral {

/**
 * @brief DCT-II / III / IV implementation backed by Intel IPP
 *
 * IPP computes orthonormal DCT-II/DCT-III, so the wrapper rescales them to the
 * unnormalized convention used by FftDCT and AccelerateDCT. DCT-IV is computed
 * with the FFT-based implementation.
 */
class IppDCT {
public:
    ~IppDCT() {
        Release();
    }

    void Init(size_t size) {
        Release();
        assert(size > 0);
        size_ = size;
        int const len = static_cast<int>(size);

        int spec_size{}, spec_buf_size{}, buf_size{};
        ippsDCTFwdGetSize_32f(len, ippAlgHintFast, &spec_size, &spec_buf_size, &buf_size);
        fwd_spec_ = ippsMalloc_8u(spec_size);
        auto* fwd_spec_buf = spec_buf_size > 0 ? ippsMalloc_8u(spec_buf_size) : nullptr;
        ippsDCTFwdInit_32f(&fwd_, len, ippAlgHintFast, fwd_spec_, fwd_spec_buf);
        if (fwd_spec_buf != nullptr) {
            ippsFree(fwd_spec_buf);
        }
        fwd_buffer_ = buf_size > 0 ? ippsMalloc_8u(buf_size) : nullptr;

        int inv_spec_size{}, inv_spec_buf_size{}, inv_buf_size{};
        ippsDCTInvGetSize_32f(len, ippAlgHintFast, &inv_spec_size, &inv_spec_buf_size, &inv_buf_size);
        inv_spec_ = ippsMalloc_8u(inv_spec_size);
        auto* inv_spec_buf = inv_spec_buf_size > 0 ? ippsMalloc_8u(inv_spec_buf_size) : nullptr;
        ippsDCTInvInit_32f(&inv_, len, ippAlgHintFast, inv_spec_, inv_spec_buf);
        if (inv_spec_buf != nullptr) {
            ippsFree(inv_spec_buf);
        }
        inv_buffer_ = inv_buf_size > 0 ? ippsMalloc_8u(inv_buf_size) : nullptr;

        double const root_n = std::sqrt(static_cast<double>(size));
        fwd_scale_dc_ = static_cast<float>(root_n);
        fwd_scale_ = static_cast<float>(std::sqrt(static_cast<double>(size) * 0.5));
        inv_scale_dc_ = static_cast<float>(root_n * 0.5);
        inv_scale_ = fwd_scale_;
        scratch_.resize(size);
        dct4_.Init(size);
    }

    void Dct2(const float* input, float* output) noexcept {
        if (input == output) {
            ippsDCTFwd_32f_I(output, fwd_, fwd_buffer_);
        }
        else {
            ippsDCTFwd_32f(input, output, fwd_, fwd_buffer_);
        }
        output[0] *= fwd_scale_dc_;
        for (size_t k = 1; k < size_; ++k) {
            output[k] *= fwd_scale_;
        }
    }

    void Dct3(const float* input, float* output) noexcept {
        scratch_[0] = input[0] * inv_scale_dc_;
        for (size_t k = 1; k < size_; ++k) {
            scratch_[k] = input[k] * inv_scale_;
        }
        ippsDCTInv_32f(scratch_.data(), output, inv_, inv_buffer_);
    }

    void Dct4(const float* input, float* output) noexcept {
        dct4_.Dct4(input, output);
    }

private:
    void Release() noexcept {
        if (fwd_spec_ != nullptr) {
            ippsFree(fwd_spec_);
            fwd_spec_ = nullptr;
        }
        if (inv_spec_ != nullptr) {
            ippsFree(inv_spec_);
            inv_spec_ = nullptr;
        }
        if (fwd_buffer_ != nullptr) {
            ippsFree(fwd_buffer_);
            fwd_buffer_ = nullptr;
        }
        if (inv_buffer_ != nullptr) {
            ippsFree(inv_buffer_);
            inv_buffer_ = nullptr;
        }
        fwd_ = nullptr;
        inv_ = nullptr;
    }

    size_t size_{};
    IppsDCTFwdSpec_32f* fwd_{};
    IppsDCTInvSpec_32f* inv_{};
    Ipp8u* fwd_spec_{};
    Ipp8u* inv_spec_{};
    Ipp8u* fwd_buffer_{};
    Ipp8u* inv_buffer_{};
    float fwd_scale_dc_{};
    float fwd_scale_{};
    float inv_scale_dc_{};
    float inv_scale_{};
    std::vector<float> scratch_;
    FftDCT dct4_;
};

} // namespace qwqdsp_spectral
#endif
