#pragma once

#include <algorithm>
#include <cmath>
#include <complex>
#include <numbers>
#include <span>
#include <vector>

#include <qwqdsp/spectral/real_fft_adv.hpp>

#include "raylib.h"

#include "log_freq_value_map.hpp"

/**
 * @brief Periodic-Hann NC (negative correlation) spectrogram frame.
 *
 * Computes the periodic-Hann DFT and its derivative-window pair from one
 * rectangular FFT via three-point differences:
 *   h = (2 R(k) - R(k-zp) - R(k+zp)) / 4
 *   b = (R(k-zp) - R(k+zp)) / 4
 *   power = max(0, |h|^2 - g^2 |b|^2), g = tan(pi/N) / tan(pi a/N), a = 0.5
 *
 * @ref https://arxiv.org/html/2410.07982v3#bib.bib1
 */
template <typename Colormap>
struct NcReassignmentFrame {
    void Init(int sample_rate, int fft_size, int zero_pad, int output_height, float freq_min, float freq_max,
              float db_floor) noexcept {
        sample_rate_ = static_cast<float>(sample_rate);
        fft_size_ = fft_size;
        zero_pad_ = zero_pad;
        fft_len_ = fft_size * zero_pad;
        bin_size_ = fft_len_ / 2 + 1;
        nc_size_ = bin_size_ - 2 * zero_pad_;
        output_height_ = output_height;
        freq_min_ = freq_min;
        freq_max_ = freq_max;
        db_floor_ = db_floor;

        fft_.Init(fft_len_);

        fft_in_.resize(fft_len_, 0.0f);
        spectrum_.resize(bin_size_);
        nc_db_.resize(nc_size_);
        column_.resize(output_height_);

        float const bin_b = std::numbers::pi_v<float> / static_cast<float>(fft_size_);
        float const bin_a = 0.5f * std::numbers::pi_v<float> / static_cast<float>(fft_size_);
        difference_gain_ = std::tan(bin_b) / std::tan(bin_a);

        // NC bin k is centered at (k + zero_pad) * bin_hz.
        float const bin_hz = sample_rate_ / static_cast<float>(fft_len_);
        value_map_.Init(output_height_, nc_size_, -static_cast<float>(zero_pad_), bin_hz, freq_min_, freq_max_);
    }

    void Process(std::span<const float> raw_frame, std::span<const float> /*window*/,
                 std::span<const float> /*windowed_frame*/) noexcept {
        std::copy(raw_frame.begin(), raw_frame.end(), fft_in_.begin());
        std::fill(fft_in_.begin() + fft_size_, fft_in_.end(), 0.0f);
        fft_.FFT(fft_in_, spectrum_);

        float const norm = 2.0f / static_cast<float>(fft_size_);
        for (int k = 0; k < bin_size_; ++k) {
            spectrum_[k] *= norm;
        }

        float const gain_sq = difference_gain_ * difference_gain_;
        for (int k = 0; k < nc_size_; ++k) {
            std::complex<float> const& r_minus = spectrum_[k];
            std::complex<float> const& r_zero = spectrum_[k + zero_pad_];
            std::complex<float> const& r_plus = spectrum_[k + 2 * zero_pad_];

            std::complex<float> const h = 0.25f * (2.0f * r_zero - r_plus - r_minus);
            std::complex<float> const b = 0.25f * (r_minus - r_plus);
            float const power = std::norm(h) - gain_sq * std::norm(b);
            nc_db_[k] = power <= 0.0f ? -160.0f : 10.0f * std::log10(power);
        }

        for (int y = 0; y < output_height_; ++y) {
            float const db = value_map_.FindValueDb(nc_db_, y);
            float const clamped = std::clamp(db, db_floor_, 0.0f);
            int color_index = static_cast<int>((clamped - db_floor_) / (-db_floor_) * 255.0f);
            color_index = std::clamp(color_index, 0, 255);
            column_[y] = Colormap::kTable[color_index];
        }
    }

    std::span<const Color> GetColumn() const noexcept {
        return {column_.data(), static_cast<size_t>(output_height_)};
    }

    int ColumnHeight() const noexcept {
        return output_height_;
    }
private:
    float sample_rate_ = 1.0f;
    float freq_min_ = 0.0f;
    float freq_max_ = 0.0f;
    float db_floor_ = 0.0f;
    float difference_gain_ = 1.0f;
    int fft_size_ = 0;
    int zero_pad_ = 0;
    int fft_len_ = 0;
    int bin_size_ = 0;
    int nc_size_ = 0;
    int output_height_ = 0;

    qwqdsp_spectral::RealFftAdv fft_;
    LogFreqValueMap value_map_;
    std::vector<float> fft_in_;
    std::vector<std::complex<float>> spectrum_;
    std::vector<float> nc_db_;
    std::vector<Color> column_;
};
