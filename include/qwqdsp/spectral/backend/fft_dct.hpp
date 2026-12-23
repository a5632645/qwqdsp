#pragma once
#include "../complex_fft.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <vector>

namespace qwqdsp_spectral {

/**
 * @brief FFT-based DCT-II / III / IV implementation
 *
 * All three transforms are evaluated as a zero-padded 2N-point complex FFT with
 * O(N) pre/post twiddles:
 *   DCT-II:  X[k] = sum_n x[n] cos(pi * k * (n + 1/2) / N)
 *   DCT-III: X[k] = x[0]/2 + sum_{n>=1} x[n] cos(pi * n * (k + 1/2) / N)
 *   DCT-IV:  X[k] = sum_n x[n] cos(pi * (n + 1/2) * (k + 1/2) / N)
 * DCT-II and DCT-III are inverse pairs scaled by 2/N, DCT-IV is self-inverse
 * scaled by 2/N.
 */
class FftDCT {
public:
    void Init(size_t size) {
        assert(size > 0);
        size_ = size;
        fft_size_ = 2 * size;
        fft_.Init(fft_size_);
        re_.assign(fft_size_, 0.0f);
        im_.assign(fft_size_, 0.0f);
        out_re_.assign(fft_size_, 0.0f);
        out_im_.assign(fft_size_, 0.0f);
        cos_post_.resize(size);
        sin_post_.resize(size);
        cos_pre4_.resize(size);
        sin_pre4_.resize(size);
        constexpr double kPi = std::numbers::pi_v<double>;
        double const base = kPi / static_cast<double>(fft_size_);
        for (size_t i = 0; i < size; ++i) {
            double const theta = base * static_cast<double>(i);
            cos_post_[i] = static_cast<float>(std::cos(theta));
            sin_post_[i] = static_cast<float>(std::sin(theta));
            double const phi = theta + 0.5 * base;
            cos_pre4_[i] = static_cast<float>(std::cos(phi));
            sin_pre4_[i] = static_cast<float>(std::sin(phi));
        }
        scale_ = static_cast<float>(fft_size_);
    }

    void Dct2(const float* input, float* output) noexcept {
        std::fill(re_.begin(), re_.end(), 0.0f);
        std::fill(im_.begin(), im_.end(), 0.0f);
        std::copy_n(input, size_, re_.begin());
        fft_.IFFT(re_.data(), im_.data(), out_re_.data(), out_im_.data());
        for (size_t k = 0; k < size_; ++k) {
            output[k] = scale_ * (out_re_[k] * cos_post_[k] - out_im_[k] * sin_post_[k]);
        }
    }

    void Dct3(const float* input, float* output) noexcept {
        std::fill(re_.begin(), re_.end(), 0.0f);
        std::fill(im_.begin(), im_.end(), 0.0f);
        for (size_t n = 0; n < size_; ++n) {
            float const a = (n == 0) ? (0.5f * input[n]) : input[n];
            re_[n] = a * cos_post_[n];
            im_[n] = a * sin_post_[n];
        }
        fft_.IFFT(re_.data(), im_.data(), out_re_.data(), out_im_.data());
        for (size_t n = 0; n < size_; ++n) {
            output[n] = scale_ * out_re_[n];
        }
    }

    void Dct4(const float* input, float* output) noexcept {
        std::fill(re_.begin(), re_.end(), 0.0f);
        std::fill(im_.begin(), im_.end(), 0.0f);
        for (size_t n = 0; n < size_; ++n) {
            re_[n] = input[n] * cos_pre4_[n];
            im_[n] = input[n] * sin_pre4_[n];
        }
        fft_.IFFT(re_.data(), im_.data(), out_re_.data(), out_im_.data());
        for (size_t k = 0; k < size_; ++k) {
            output[k] = scale_ * (out_re_[k] * cos_post_[k] - out_im_[k] * sin_post_[k]);
        }
    }

private:
    size_t size_{};
    size_t fft_size_{};
    float scale_{};
    ComplexFFT fft_;
    std::vector<float> re_;
    std::vector<float> im_;
    std::vector<float> out_re_;
    std::vector<float> out_im_;
    std::vector<float> cos_post_;
    std::vector<float> sin_post_;
    std::vector<float> cos_pre4_;
    std::vector<float> sin_pre4_;
};

} // namespace qwqdsp_spectral
