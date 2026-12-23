#pragma once
#include "../interpolation.hpp"
#include "../window/kaiser.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <numbers>
#include <span>
#include <vector>

namespace qwqdsp_multirate {
class Resample {
public:
    /**
     * Builds a symmetric Kaiser-windowed sinc prototype at unity ratio.
     * The first-null estimate does not guarantee attenuation at Nyquist.
     * If the transition occupies the entire band, only the Kaiser window remains.
     * @param atten Positive sidelobe attenuation in dB used to select Kaiser beta.
     * @param kernel_len Odd prototype length of at least three samples.
     * @param oversample Number of intermediate table entries per sample interval.
     */
    void Init(float atten, size_t kernel_len, size_t oversample) {
        assert(kernel_len >= 3 && kernel_len % 2 == 1);
        assert(atten > 0.0f && oversample > 0);

        half_len_ = (kernel_len - 1) / 2;
        table_density_ = oversample + 1;
        size_t const last = half_len_ * table_density_;
        kernel_.resize(last + 2);
        float const beta = qwqdsp_window::Kaiser::Beta(atten);
        // Reserve the distance to the first Kaiser null below Nyquist.
        // Stretching the table scales both cutoff and transition width by min(1, ratio).
        double const width = qwqdsp_window::Kaiser::MainLobeWidth(beta) / static_cast<double>(half_len_);
        double const cutoff = std::max(0.0, 1.0 - width);
        double const norm = 1.0 / qwqdsp_cephes::Bessel::i0(beta);
        kernel_[0] = 1.0f;
        for (size_t i = 1; i <= last; ++i) {
            double const t = static_cast<double>(i) / table_density_;
            double const u = static_cast<double>(i) / last;
            double const window = qwqdsp_cephes::Bessel::i0(beta * std::sqrt(1.0 - u * u)) * norm;
            double const angle = std::numbers::pi * cutoff * t;
            // For very short kernels the normalized sinc tends to unity as cutoff approaches zero.
            double const sinc = angle == 0.0 ? 1.0 : std::sin(angle) / angle;
            kernel_[i] = static_cast<float>(window * sinc);
        }
        kernel_[last + 1] = 0.0f;
        SetRatio(1.0);
    }

    void Init(float source_fs, float target_fs, float atten, size_t kernel_len, size_t oversample) {
        assert(source_fs > 0.0f && target_fs > 0.0f);
        Init(atten, kernel_len, oversample);
        SetRatio(static_cast<double>(target_fs) / source_fs);
    }

    /** Sets output rate / input rate for subsequent calls without rebuilding the table. */
    void SetRatio(double target_over_source) noexcept {
        assert(!kernel_.empty() && std::isfinite(target_over_source) && target_over_source > 0.0);
        ratio_ = target_over_source;
        double const scale = std::min(1.0, ratio_);
        radius_ = half_len_ / scale;
        table_step_ = table_density_ * scale;
    }

    /** Resamples an independent buffer starting at input position zero. */
    std::vector<float> Process(std::span<const float> x) const {
        assert(!kernel_.empty());
        std::vector<float> result;
        double const length = static_cast<double>(x.size());
        for (size_t n = 0; ; ++n) {
            double const position = static_cast<double>(n) / ratio_;
            if (position >= length)
                break;

            size_t const begin = static_cast<size_t>(std::max(0.0, std::ceil(position - radius_)));
            size_t const end = static_cast<size_t>(std::min(length, std::floor(position + radius_) + 1.0));
            double sum{};
            double weight_sum{};
            for (size_t i = begin; i < end; ++i) {
                double const table_pos = std::min(std::abs(position - i) * table_step_,
                                                  static_cast<double>(kernel_.size() - 2));
                size_t const index = static_cast<size_t>(table_pos);
                float const frac = static_cast<float>(table_pos - index);
                float const weight = qwqdsp::Interpolation::Linear(kernel_[index], kernel_[index + 1], frac);
                sum += weight * x[i];
                weight_sum += weight;
            }
            // Normalization also cancels the common gain factor of the stretched kernel.
            result.push_back(std::abs(weight_sum) > 1.0e-12 ? static_cast<float>(sum / weight_sum) : 0.0f);
        }
        return result;
    }

private:
    size_t half_len_{};
    size_t table_density_{};
    double ratio_{};
    double radius_{};
    double table_step_{};
    std::vector<float> kernel_;
};
} // namespace qwqdsp_multirate
