#pragma once

#include <algorithm>
#include <cmath>
#include <complex>
#include <span>
#include <vector>

#include <qwqdsp/spectral/real_fft_adv.hpp>

#include "raylib.h"

#include "log_freq_value_map.hpp"

/**
 * @brief NC (Negative Correlation) 方法谱帧
 *
 * 对原始帧做矩形窗 FFT，计算相邻 bin 之间的负相关系数：
 *   nc_sum = -(Re(X[k])·Re(X[k+1]) + Im(X[k])·Im(X[k+1]))
 *
 * 每行取该行频率范围对应的 NC bin 区间内的最大 dB 值（与 Audacity findValue 一致），
 * nc_sum <= 0 的 bin 取 -160 dB。
 *
 * @ref https://arxiv.org/html/2410.07982v3#bib.bib1
 *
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
        nc_size_ = bin_size_ - zero_pad_;
        output_height_ = output_height;
        freq_min_ = freq_min;
        freq_max_ = freq_max;
        db_floor_ = db_floor;

        fft_.Init(fft_len_);

        fft_in_.resize(fft_len_, 0.0f);
        spectrum_.resize(bin_size_);
        nc_db_.resize(nc_size_);
        column_.resize(output_height_);

        // NC bin k is centered at (k + zero_pad/2) * bin_hz.
        float const bin_hz = sample_rate_ / static_cast<float>(fft_len_);
        value_map_.Init(output_height_, nc_size_, -0.5f * static_cast<float>(zero_pad_), bin_hz, freq_min_,
                        freq_max_);
    }

    void Process(std::span<const float> raw_frame, std::span<const float> /*window*/,
                 std::span<const float> /*windowed_frame*/) noexcept {
        // Rectangular-window FFT of the raw frame, zero-padded.
        std::copy(raw_frame.begin(), raw_frame.end(), fft_in_.begin());
        std::fill(fft_in_.begin() + fft_size_, fft_in_.end(), 0.0f);
        fft_.FFT(fft_in_, spectrum_);

        float const norm = 2.0f / static_cast<float>(fft_size_);
        for (int k = 0; k < bin_size_; ++k) {
            spectrum_[k] *= norm;
        }

        for (int k = 0; k < nc_size_; ++k) {
            float const nc_sum = -(spectrum_[k].real() * spectrum_[k + zero_pad_].real() +
                                   spectrum_[k].imag() * spectrum_[k + zero_pad_].imag());
            nc_db_[k] = nc_sum <= 0.0f ? -160.0f : 10.0f * std::log10(nc_sum);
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
