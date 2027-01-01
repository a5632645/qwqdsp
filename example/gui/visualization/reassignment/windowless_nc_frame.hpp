#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <complex>
#include <numbers>
#include <span>
#include <vector>

#include <qwqdsp/spectral/real_fft_adv.hpp>

#include "raylib.h"

template <typename Colormap>
class WindowlessNcFrame {
    static constexpr int kPadding = 4;
    using Complex = std::complex<double>;
    using Triplet = std::array<Complex, 3>;
    static constexpr double kPi = std::numbers::pi;
    static constexpr double kMaxSeconds = 0.075;
    // Integral of sqrt(1-4u^2) sinc(u)/(1-u^2) over the central NC lobe.
    static constexpr double kLobeArea = 0.754740969612672;

    struct State {
        Triplet x{}, moment{};
        double previous_if{};
        bool valid{};
    };

    struct Bin {
        int n{}, stride{};
        double center{}, gain{}, density{}, blend{};
        bool track{};
        Triplet rotation{};
        Complex tail{};
        State state{};

        static Complex Hann(const Triplet& x) noexcept {
            return 2.0 * x[1] - x[0] - x[2];
        }

        double Magnitude() const noexcept {
            const double power = std::norm(Hann(state.x)) - gain * gain * std::norm(state.x[0] - state.x[2]);
            return std::sqrt(std::max(0.0, power)) / n;
        }

        template <bool Track>
        void Advance(double sample, double outgoing) noexcept {
            const Complex drop = tail * outgoing;
            for (int j = 0; j < 3; ++j) {
                auto& x = state.x[j];
                if constexpr (Track) {
                    // Each retained sample ages by one before the outgoing term is removed.
                    auto& m = state.moment[j];
                    m = rotation[j] * (m + x) - static_cast<double>(n) * drop;
                }
                x = rotation[j] * x + (sample - drop);
            }
        }
    };

    struct Cell {
        double plain{}, tf{};
    };

public:
    void Init(int sample_rate, int hop, int height, double low, double high, double floor_db,
              double bandwidth_scale, double min_periods) {
        rate_ = sample_rate;
        hop_ = hop;
        height_ = height;
        high_ = high;
        floor_db_ = floor_db;
        step_ = std::log(high / low) / height;
        const double q = 0.5 * std::round(1.0 / (bandwidth_scale * std::sinh(step_)));
        fade_start_ = q / kMaxSeconds;
        fade_end_ = q * rate_ / (4.0 * hop);
        InitHighBand(q);
        min_n_ = fft_rows_ ? fft_window_ : sample_rate;
        max_n_ = fft_rows_ ? fft_window_ : 0;
        bins_.assign(height, {});
        for (int y = fft_rows_; y < height; ++y) {
            auto& b = bins_[y];
            b.center = high * std::exp(-(y + 0.5) * step_);
            double cycles = q;
            if (y == 0 || y == height - 1) {
                const double neighbor = std::expm1(y == 0 ? -step_ : step_);
                cycles = 0.5 * std::round(2.0 / (bandwidth_scale * std::abs(neighbor)));
            }
            const double period = rate_ / b.center;
            const double cap = std::max(kMaxSeconds * rate_, min_periods * period);
            b.n = std::max(8, static_cast<int>(std::round(std::min(cycles * period, cap))));
            min_n_ = std::min(min_n_, b.n);
            max_n_ = std::max(max_n_, b.n);
            b.stride = hop;
            while (4 * b.stride > b.n && b.stride % 2 == 0)
                b.stride /= 2;

            const double angle = kPi / b.n;
            b.gain = std::tan(angle) / std::tan(0.5 * angle);
            b.density = std::min(1.0, step_ * b.n / (period * kLobeArea));
            if (fade_start_ < fade_end_) {
                const double u = std::log(b.center / fade_start_) / std::log(fade_end_ / fade_start_);
                b.blend = 0.5 + 0.5 * std::cos(kPi * std::clamp(u, 0.0, 1.0));
            }
            else {
                const double spread = std::max(0.21549 * period / (b.n * step_), 0.06382 * b.n / hop);
                const double u = std::clamp(2 * spread - 1, 0.0, 1.0);
                b.blend = u * u * (3 - 2 * u);
            }
            // Include neighboring sources whose reassigned peaks can cross the fade boundary.
            b.track = b.blend > 0 || b.center - rate_ / b.n < fade_end_;
            for (int j = 0; j < 3; ++j)
                b.rotation[j] = std::polar(1.0, -2 * kPi / period - 2 * angle * (j - 1));
            b.tail = std::polar(1.0, -2 * kPi * b.n / period);
        }
        delay_ = (max_n_ + hop - 1) / hop;
        columns_ = delay_ + 2;
        cells_.resize(columns_ * height);
        history_.resize(max_n_ + hop);
        pending_.resize(hop);
        column_.resize(height);
        Reset();
    }

    void Reset() noexcept {
        for (auto& b : bins_)
            b.state = {};
        std::fill(history_.begin(), history_.end(), 0.0);
        std::fill(cells_.begin(), cells_.end(), Cell{});
        filled_ = head_ = refresh_ = pending_count_ = 0;
    }

    void SetReassignment(bool enabled) noexcept { tf_ = enabled; }
    double FadeStart() const noexcept { return fade_start_; }
    double FadeEnd() const noexcept { return fade_end_; }
    double Crossover() const noexcept { return crossover_; }
    int FftSize() const noexcept { return fft_window_ * kPadding; }
    int FftStride() const noexcept { return fft_stride_; }
    int MinWindowSamples() const noexcept { return min_n_; }
    int MaxWindowSamples() const noexcept { return max_n_; }
    std::span<const Color> GetColumn() const noexcept { return column_; }

    template <typename Push>
    void ProcessAudio(std::span<const float> audio, Push&& push) noexcept {
        while (!audio.empty()) {
            const auto count = std::min(audio.size(), pending_.size() - pending_count_);
            std::copy_n(audio.begin(), count, pending_.begin() + pending_count_);
            pending_count_ += count;
            audio = audio.subspan(count);
            if (pending_count_ == pending_.size()) {
                ProcessHop();
                push(GetColumn());
                pending_count_ = 0;
            }
        }
    }

private:
    void InitHighBand(double q) {
        fft_window_ = 2 * hop_;
        fft_stride_ = fft_window_ / 8;
        const int size = FftSize();
        const double split = q * rate_ / fft_window_;
        fft_edges_.clear();
        fft_rows_ = 0;
        crossover_ = high_;
        if (fft_stride_ == 0 || !std::has_single_bit(static_cast<unsigned>(size)) || high_ > rate_ / 2)
            return;

        // Descending row edges partition the FFT centers into disjoint half-open ranges.
        fft_edges_.push_back(static_cast<int>(std::ceil(high_ * size / rate_)));
        for (int y = 0; y < height_; ++y) {
            const double center = high_ * std::exp(-(y + 0.5) * step_);
            const double lower = high_ * std::exp(-(y + 1) * step_);
            const int first = static_cast<int>(std::ceil(lower * size / rate_));
            if (center < split || first < kPadding || first >= fft_edges_.back())
                break;
            fft_edges_.push_back(first);
            crossover_ = lower;
            ++fft_rows_;
        }
        if (fft_rows_ == 0)
            return;

        fft_.Init(size);
        fft_input_.assign(size, 0.0f);
        spectrum_.resize(size / 2 + 1);
        moment_spectrum_.resize(spectrum_.size());
        moment_window_.resize(fft_window_);
        for (int i = 0; i < fft_window_; ++i) {
            const double hann = 2 - 2 * std::cos(2 * kPi * i / fft_window_);
            moment_window_[i] = static_cast<float>((0.5 * fft_window_ - i) * hann);
        }
        const double g = std::tan(kPi / fft_window_) / std::tan(0.5 * kPi / fft_window_);
        fft_gain_sq_ = static_cast<float>(g * g);
    }

    void ProcessHop() noexcept {
        std::move(history_.begin() + hop_, history_.end(), history_.begin());
        // Stagger exact resets to bound roundoff in the integrated first moments.
        if (fft_rows_ < height_) {
            Refresh(bins_[fft_rows_ + refresh_]);
            refresh_ = (refresh_ + 1) % (height_ - fft_rows_);
        }
        std::copy(pending_.begin(), pending_.end(), history_.begin() + max_n_);
        filled_ = std::min(max_n_ + hop_, filled_ + hop_);
        if (fft_rows_ > 0)
            ProcessHighBand();
        for (int y = fft_rows_; y < height_; ++y) {
            auto& b = bins_[y];
            const auto* samples = history_.data() + max_n_;
            Complex previous{};
            for (int i = 0; i < hop_; ++i) {
                if (b.track) {
                    if (i == hop_ - 1)
                        previous = Bin::Hann(b.state.x);
                    b.template Advance<true>(samples[i], samples[i - b.n]);
                }
                else {
                    b.template Advance<false>(samples[i], samples[i - b.n]);
                }
                if (b.stride < hop_ && (i + 1) % b.stride == 0 && filled_ - hop_ + i + 1 >= b.n) {
                    const double col = delay_ - (hop_ - 1 - i + 0.5 * b.n) / hop_;
                    auto& peak = At(y, static_cast<int>(std::round(col))).plain;
                    peak = std::max(peak, b.Magnitude());
                }
            }
            if (filled_ < b.n)
                continue;
            const double col = delay_ - 0.5 * b.n / hop_;
            const double mag = b.Magnitude();
            if (b.stride == hop_)
                Add(y, col, mag, false);
            if (b.track)
                Reassign(b, previous, col, mag);
        }
        for (int y = 0; y < height_; ++y) {
            auto& cell = At(y, 0);
            const double blend = y < fft_rows_ ? 1.0 : bins_[y].blend;
            const double gain = tf_ ? std::lerp(cell.plain, cell.tf, blend) : cell.plain;
            const double db = 20 * std::log10(std::max(1e-15, gain));
            const double level = std::clamp(1 - db / floor_db_, 0.0, 1.0);
            column_[y] = Colormap::kTable[static_cast<int>(255 * level)];
            cell = {};
        }
        head_ = (head_ + 1) % columns_;
    }

    void ProcessHighBand() noexcept {
        const int nyquist = FftSize() / 2;
        for (int age = hop_ - fft_stride_; age >= 0; age -= fft_stride_) {
            if (filled_ < fft_window_ + age)
                continue;
            // Index by sample age to share the sliding bank's exact N/2 delay.
            const auto end = history_.end() - age;
            std::reverse_copy(end - fft_window_, end, fft_input_.begin());
            fft_.FFT(fft_input_, spectrum_);
            // Keep both delayed outputs ready when the display mode changes.
            for (int i = 0; i < fft_window_; ++i)
                fft_input_[i] *= moment_window_[i];
            fft_.FFT(fft_input_, moment_spectrum_);
            const double center = delay_ - (age + 0.5 * fft_window_) / hop_;
            const int col = static_cast<int>(std::round(center));
            const double spacing = rate_ / FftSize();
            // Positive NC power bounds the frequency shift to half a window bin.
            const int first = std::max(kPadding, fft_edges_.back() - kPadding / 2);
            const int last = std::min(nyquist + 1, fft_edges_.front() + kPadding / 2);
            int y = fft_rows_ - 1;
            for (int k = first; k < last; ++k) {
                while (y > 0 && k >= fft_edges_[y])
                    --y;
                const auto left = spectrum_[k - kPadding];
                const int right_bin = k + kPadding;
                const auto right = right_bin <= nyquist ? spectrum_[right_bin]
                                                        : std::conj(spectrum_[2 * nyquist - right_bin]);
                const auto h = 2.0f * spectrum_[k] - left - right;
                const auto delta = left - right;
                const double norm = std::norm(h);
                const double power = norm - fft_gain_sq_ * std::norm(delta);
                if (!(power > 0))
                    continue;
                const double magnitude = std::sqrt(power) / fft_window_;
                if (k >= fft_edges_.back() && k < fft_edges_.front()) {
                    auto& plain = At(y, col).plain;
                    plain = std::max(plain, magnitude);
                }

                const auto inverse = std::conj(Complex{h}) / norm;
                const double frequency = spacing * (k + kPadding * (Complex{delta} * inverse).real());
                if (!(frequency >= crossover_ && frequency < high_))
                    continue;
                const int row = std::clamp(static_cast<int>(std::ceil(std::log(high_ / frequency) / step_)) - 1,
                                           0, fft_rows_ - 1);
                const double offset = (Complex{moment_spectrum_[k]} * inverse).real();
                const double half = 0.5 * fft_window_;
                // Stabilize half-column ties across single-precision FFT bins.
                constexpr double kTieTolerance = 1e-4;
                const double target = center + (std::clamp(offset, -half, half) + kTieTolerance) / hop_;
                if (!(target >= -0.5 && target < columns_ - 0.5))
                    continue;
                auto& peak = At(row, static_cast<int>(std::floor(target + 0.5))).tf;
                peak = std::max(peak, magnitude);
            }
        }
    }

    void Refresh(Bin& b) noexcept {
        b.state.x = {};
        b.state.moment = {};
        for (int i = max_n_ - std::min(b.n, filled_); i < max_n_; ++i) {
            if (b.track)
                b.template Advance<true>(history_[i], 0);
            else
                b.template Advance<false>(history_[i], 0);
        }
    }

    Cell& At(int row, int column) noexcept {
        return cells_[((head_ + column) % columns_) * height_ + row];
    }

    void Add(int row, double col, double gain, bool tf) noexcept {
        if (row < fft_rows_ || row >= height_ || !(col >= 0 && col < columns_ - 1))
            return;
        const int left = static_cast<int>(col);
        const double fraction = col - left;
        auto& a = At(row, left);
        auto& b = At(row, left + 1);
        (tf ? a.tf : a.plain) += gain * (1 - fraction);
        (tf ? b.tf : b.plain) += gain * fraction;
    }

    void Reassign(Bin& b, Complex previous, double col, double mag) noexcept {
        const auto h = Bin::Hann(b.state.x);
        const double threshold = 1e-12 * b.n * b.n;
        if (!(std::norm(h) > threshold && std::norm(previous) > threshold)) {
            b.state.valid = false;
            return;
        }
        const double freq = -rate_ * std::arg(h * std::conj(previous)) / (2 * kPi);
        const double slope = b.state.valid ? (freq - b.state.previous_if) / hop_ : 0;
        b.state.previous_if = freq;
        b.state.valid = true;
        if (mag <= 0)
            return;
        // The sliding sums index samples by age, so positive offsets reduce the delay.
        const double offset = 0.5 * b.n - (Bin::Hann(b.state.moment) / h).real();
        const double target = freq + slope * offset;
        if (!(std::abs(offset) <= 0.5 * b.n && target > 0))
            return;
        const double row = std::log(high_ / target) / step_ - 0.5;
        if (!(row > -1 && row < height_))
            return;
        const int top = static_cast<int>(std::floor(row));
        const double fraction = row - top;
        col += offset / hop_;
        Add(top, col, mag * b.density * (1 - fraction), true);
        Add(top + 1, col, mag * b.density * fraction, true);
    }

    double rate_{}, high_{}, step_{}, floor_db_{}, fade_start_{}, fade_end_{};
    int hop_{}, height_{}, min_n_{}, max_n_{}, filled_{}, head_{}, refresh_{}, delay_{}, columns_{};
    int fft_window_{}, fft_stride_{}, fft_rows_{};
    double crossover_{};
    float fft_gain_sq_{};
    qwqdsp_spectral::RealFftAdv fft_;
    std::vector<int> fft_edges_;
    std::vector<float> fft_input_;
    std::vector<float> moment_window_;
    std::vector<std::complex<float>> moment_spectrum_;
    std::vector<std::complex<float>> spectrum_;
    bool tf_{};
    size_t pending_count_{};
    std::vector<float> pending_;
    std::vector<Bin> bins_;
    std::vector<double> history_;
    std::vector<Cell> cells_;
    std::vector<Color> column_;
};
