#pragma once

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <numbers>
#include <span>
#include <vector>

#include <qwqdsp/spectral/real_fft_adv.hpp>
#include <qwqdsp/window/hann.hpp>
#include <qwqdsp/window/helper.hpp>

#include "raylib.h"

#include "log_reassign_grid.hpp"

template <typename Colormap, bool EnableFreqInterp = true>
struct NcTfReassignmentFrame {
    void Init(int sample_rate, int fft_size, int hop_size, int zero_pad, int output_height, float freq_min,
              float freq_max, float db_floor) noexcept {
        sample_rate_ = static_cast<float>(sample_rate);
        fft_size_ = fft_size;
        hop_size_ = hop_size;
        zero_pad_ = zero_pad;
        fft_len_ = fft_size * zero_pad;
        bin_size_ = fft_len_ / 2 + 1;
        sub_columns_ = (fft_size + hop_size - 1) / hop_size;
        output_height_ = output_height;
        freq_min_ = freq_min;
        freq_max_ = freq_max;

        fft_.Init(fft_len_);

        window_.resize(static_cast<size_t>(fft_size_));
        dwindow_.resize(static_cast<size_t>(fft_size_));
        twindow_.resize(static_cast<size_t>(fft_size_));
        fft_in_.resize(static_cast<size_t>(fft_len_), 0.0f);
        x_h_.resize(static_cast<size_t>(bin_size_));
        x_d_.resize(static_cast<size_t>(bin_size_));
        x_m_.resize(static_cast<size_t>(bin_size_));
        x_prev_.resize(static_cast<size_t>(bin_size_));
        if_prev_.resize(static_cast<size_t>(bin_size_), 0.0f);
        if_prev_valid_.assign(static_cast<size_t>(bin_size_), 0);
        column_.resize(static_cast<size_t>(output_height_));

        InitWindows();

        grid_.Init(sample_rate, fft_len_, sub_columns_, output_height, freq_min, freq_max, db_floor);
        grid_.SetWindow(window_, fft_, dwindow_);
    }

    void Process(std::span<const float> raw_frame, std::span<const float> /*window*/,
                 std::span<const float> /*windowed_frame*/) noexcept {
        const int n = fft_size_;

        for (int i = 0; i < n; ++i) {
            fft_in_[static_cast<size_t>(i)] = raw_frame[static_cast<size_t>(i)] * window_[static_cast<size_t>(i)];
        }
        std::fill(fft_in_.begin() + n, fft_in_.end(), 0.0f);
        fft_.FFT(fft_in_, x_h_);

        for (int i = 0; i < n; ++i) {
            fft_in_[static_cast<size_t>(i)] = raw_frame[static_cast<size_t>(i)] * dwindow_[static_cast<size_t>(i)];
        }
        std::fill(fft_in_.begin() + n, fft_in_.end(), 0.0f);
        fft_.FFT(fft_in_, x_d_);

        for (int i = 0; i < n; ++i) {
            fft_in_[static_cast<size_t>(i)] = raw_frame[static_cast<size_t>(i)] * twindow_[static_cast<size_t>(i)];
        }
        std::fill(fft_in_.begin() + n, fft_in_.end(), 0.0f);
        fft_.FFT(fft_in_, x_m_);

        // H of the frame shifted one sample earlier, for instantaneous frequency.
        fft_in_[0] = 0.0f;
        for (int i = 1; i < n; ++i) {
            fft_in_[static_cast<size_t>(i)] = raw_frame[static_cast<size_t>(i - 1)] * window_[static_cast<size_t>(i)];
        }
        std::fill(fft_in_.begin() + n, fft_in_.end(), 0.0f);
        fft_.FFT(fft_in_, x_prev_);

        constexpr float kMinMagSq = 1e-12f;
        float const rad_to_hz = sample_rate_ / (2.0f * std::numbers::pi_v<float>);
        float const samples_to_col = sample_rate_ / static_cast<float>(hop_size_);

        for (int k = 0; k < bin_size_; ++k) {
            float const h_sq = std::norm(x_h_[static_cast<size_t>(k)]);
            float const d_sq = std::norm(x_d_[static_cast<size_t>(k)]);
            float const nc_power = h_sq - d_sq;
            if (!(h_sq >= kMinMagSq && std::norm(x_prev_[k]) >= kMinMagSq)) {
                if_prev_valid_[static_cast<size_t>(k)] = 0;
                continue;
            }

            float const inst_freq = std::arg(x_h_[static_cast<size_t>(k)] *
                                             std::conj(x_prev_[static_cast<size_t>(k)])) * rad_to_hz;
            std::complex<float> const h = x_h_[static_cast<size_t>(k)];
            std::complex<float> const m = x_m_[static_cast<size_t>(k)];
            float const dt = (m.real() * h.real() + m.imag() * h.imag()) / h_sq;

            float freq_hz = inst_freq;
            if (if_prev_valid_[static_cast<size_t>(k)]) {
                float const slope_hz_per_s =
                    (inst_freq - if_prev_[static_cast<size_t>(k)]) * samples_to_col;
                freq_hz += slope_hz_per_s * dt;
            }
            if_prev_[static_cast<size_t>(k)] = inst_freq;
            if_prev_valid_[static_cast<size_t>(k)] = 1;

            if (nc_power <= 0.0f || freq_hz < freq_min_ || freq_hz > freq_max_) {
                continue;
            }

            float const col_pos = (0.5f * n + dt * sample_rate_) / hop_size_;
            grid_.AddAtColumn(freq_hz, col_pos, std::sqrt(nc_power));
        }

        grid_.Emit(Colormap::kTable, column_);
    }

    std::span<const Color> GetColumn() const noexcept {
        return {column_.data(), static_cast<size_t>(output_height_)};
    }

    int ColumnHeight() const noexcept {
        return output_height_;
    }
private:
    void InitWindows() noexcept {
        const int n = fft_size_;
        qwqdsp_window::Hann::Window(window_, true);
        float const window_gain = qwqdsp_window::Helper::NormalizeGain(window_);
        for (float& v : window_) {
            v *= window_gain;
        }

        // The closed form avoids amplifying alternating-sum roundoff near Nyquist.
        double const b = std::numbers::pi / n;
        double const scale = 0.5 * window_gain * std::tan(b) / std::tan(0.5 * b);
        for (int i = 0; i < n; ++i) {
            dwindow_[i] = static_cast<float>(scale * std::sin(2.0 * b * i));
            float const tau_seconds = (static_cast<float>(i) - 0.5f * static_cast<float>(n)) / sample_rate_;
            twindow_[static_cast<size_t>(i)] = window_[static_cast<size_t>(i)] * tau_seconds;
        }
    }

    float sample_rate_ = 1.0f;
    float freq_min_ = 0.0f;
    float freq_max_ = 0.0f;
    int fft_size_ = 0;
    int hop_size_ = 0;
    int zero_pad_ = 0;
    int fft_len_ = 0;
    int bin_size_ = 0;
    int sub_columns_ = 0;
    int output_height_ = 0;

    qwqdsp_spectral::RealFftAdv fft_;
    std::vector<float> window_;
    std::vector<float> dwindow_;
    std::vector<float> twindow_;
    std::vector<float> fft_in_;
    std::vector<std::complex<float>> x_h_;
    std::vector<std::complex<float>> x_d_;
    std::vector<std::complex<float>> x_m_;
    std::vector<std::complex<float>> x_prev_;
    std::vector<float> if_prev_;
    std::vector<uint8_t> if_prev_valid_;
    std::vector<Color> column_;
    LogReassignGrid<EnableFreqInterp> grid_;
};
