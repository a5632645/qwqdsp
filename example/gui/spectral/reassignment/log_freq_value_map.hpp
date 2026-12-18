#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>
#include <vector>

// Port of Audacity's log-frequency spectrogram row mapping and findValue
// (src/spectrogram/internal/au3/au3spectrogramclipchannelpainter.cpp):
// row boundaries are fractional bin positions on a log axis; each row takes
// the maximum dB over the integer bins its [bin0, bin1) range rounds to.
class LogFreqValueMap {
public:
    // Fractional bin position of frequency f is f / bin_unit_hz + bin_offset.
    void Init(int height, int num_bins, float bin_offset, float bin_unit_hz, float freq_min,
              float freq_max) noexcept {
        height_ = height;
        num_bins_ = num_bins;

        std::vector<float> bins_bottom_up(static_cast<size_t>(height) + 1);
        float const log_min = std::log(freq_min);
        float const log_max = std::log(freq_max);
        float const step = height > 1 ? std::exp((log_max - log_min) / static_cast<float>(height - 1)) : 1.0f;
        float freq = freq_min;
        for (int i = 0; i <= height; ++i) {
            float const bin = freq / bin_unit_hz + bin_offset;
            bins_bottom_up[static_cast<size_t>(i)] =
                std::clamp(bin, 0.0f, static_cast<float>(num_bins - 1));
            freq *= step;
        }

        // Output rows run top (freq_max) to bottom (freq_min), opposite to Audacity's pixel order.
        row_bin0_.resize(static_cast<size_t>(height));
        row_bin1_.resize(static_cast<size_t>(height));
        for (int y = 0; y < height; ++y) {
            int const aud_y = height - 1 - y;
            row_bin0_[static_cast<size_t>(y)] = bins_bottom_up[static_cast<size_t>(aud_y)];
            row_bin1_[static_cast<size_t>(y)] = bins_bottom_up[static_cast<size_t>(aud_y + 1)];
        }
    }

    float FindValueDb(std::span<const float> spectrum_db, int y) const noexcept {
        float const bin0 = row_bin0_[static_cast<size_t>(y)];
        float const bin1 = row_bin1_[static_cast<size_t>(y)];

        int index = std::min<int>(num_bins_ - 1, static_cast<int>(std::floor(0.5f + bin0)));
        int limit_index = std::min<int>(num_bins_, static_cast<int>(std::floor(0.5f + bin1)));
        index = std::max(index, 0);

        float value = spectrum_db[static_cast<size_t>(index)];
        while (++index < limit_index) {
            value = std::max(value, spectrum_db[static_cast<size_t>(index)]);
        }
        return value;
    }

    int Height() const noexcept {
        return height_;
    }
private:
    int height_ = 0;
    int num_bins_ = 0;
    std::vector<float> row_bin0_;
    std::vector<float> row_bin1_;
};
