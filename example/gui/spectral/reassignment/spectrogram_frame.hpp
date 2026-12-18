#pragma once

#include <algorithm>
#include <cmath>
#include <span>
#include <vector>

#include <qwqdsp/spectral/real_fft_adv.hpp>

#include "raylib.h"

#include "log_freq_value_map.hpp"

/**
 * @brief 对一帧已加窗的时域数据做 FFT → 按 log 频率行取 bin 范围最大值 → magma 颜色输出
 *
 * 核心处理方法，不管理音频缓冲和环回。
 */
template <typename Colormap>
struct SpectrogramFrame {
    void Init(int sample_rate, int fft_size, int zero_pad, int height, float freq_min, float freq_max,
              float db_floor) noexcept {
        sample_rate_ = static_cast<float>(sample_rate);
        fft_size_ = fft_size;
        zero_pad_ = zero_pad;
        fft_len_ = fft_size * zero_pad;
        bin_size_ = fft_len_ / 2 + 1;
        freq_min_ = freq_min;
        freq_max_ = freq_max;
        db_floor_ = db_floor;
        height_ = height;

        fft_.Init(fft_len_);

        fft_in_.resize(fft_len_, 0.0f);
        gain_.resize(bin_size_);
        db_.resize(static_cast<size_t>(fft_len_ / 2));
        column_.resize(height_);

        float const bin_spacing = sample_rate_ / static_cast<float>(fft_len_);
        value_map_.Init(height_, fft_len_ / 2, 0.0f, bin_spacing, freq_min_, freq_max_);
    }

    void Process(std::span<const float> /*raw_frame*/, std::span<const float> /*window*/,
                 std::span<const float> windowed_frame) noexcept {
        std::copy(windowed_frame.begin(), windowed_frame.end(), fft_in_.begin());
        std::fill(fft_in_.begin() + fft_size_, fft_in_.end(), 0.0f);
        fft_.FFTGainPhase(fft_in_, gain_);

        for (int k = 0; k < static_cast<int>(db_.size()); ++k) {
            float const power = gain_[k] * gain_[k];
            db_[k] = power <= 0.0f ? -160.0f : 10.0f * std::log10(power);
        }

        for (int y = 0; y < height_; ++y) {
            float const db = value_map_.FindValueDb(db_, y);
            float const clamped = std::clamp(db, db_floor_, 0.0f);
            int color_index = static_cast<int>((clamped - db_floor_) / (-db_floor_) * 255.0f);
            color_index = std::clamp(color_index, 0, 255);
            column_[y] = Colormap::kTable[color_index];
        }
    }

    std::span<const Color> GetColumn() const noexcept {
        return {column_.data(), static_cast<size_t>(height_)};
    }

    int ColumnHeight() const noexcept {
        return height_;
    }
private:
    qwqdsp_spectral::RealFftAdv fft_;
    LogFreqValueMap value_map_;
    std::vector<float> fft_in_;
    std::vector<float> gain_;
    std::vector<float> db_;
    std::vector<Color> column_;
    float sample_rate_ = 1.0f;
    float freq_min_ = 0.0f;
    float freq_max_ = 0.0f;
    float db_floor_ = 0.0f;
    int bin_size_ = 0;
    int height_ = 0;
    int fft_size_ = 0;
    int zero_pad_ = 0;
    int fft_len_ = 0;
};
