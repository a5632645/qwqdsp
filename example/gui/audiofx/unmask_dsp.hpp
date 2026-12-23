#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <pffft/pffft.h>

namespace unmask_demo {

using Stereo = std::array<float, 2>;

enum Parameter {
    kAmount,
    kCut,
    kLift,
    kTemporal,
    kFloor,
    kRelease,
    kMix,
    kDelta,
    kBypass,
    kAuto,
    kTimeAmount,
    kCount
};

struct Range {
    const char* name;
    const char* unit;
    float min;
    float max;
    float initial;
};

inline constexpr Range kRanges[kCount] = {
    {"Amount", "%", 0, 300, 100},
    {"Masker cut", "dB", 0, 9, 3},
    {"Detail lift", "dB", 0, 9, 4},
    {"Temporal lift", "dB", 0, 6, 2},
    {"Detail floor", "dBFS", -110, -40, -80},
    {"Release", "ms", 15, 300, 85},
    {"Mix", "%", 0, 100, 100},
    {"Delta", "", 0, 1, 0},
    {"Bypass", "", 0, 1, 0},
    {"Auto", "", 0, 1, 1},
    {"Temporal Amount", "%", 0, 300, 100},
};

inline bool IsSwitch(unsigned id) { return id >= kDelta && id <= kAuto; }

using Settings = std::array<float, kCount>;

inline constexpr Settings kDefault = [] {
    Settings s{};
    for (int i = 0; i < kCount; ++i) {
        s[i] = kRanges[i].initial;
    }
    return s;
}();

class Engine {
public:
    explicit Engine(double rate)
        : size_(rate > 96000 ? 8192 : rate > 48000 ? 4096 : rate > 24000 ? 2048 : 1024),
          hop_(size_ / 8),
          short_size_(rate <= 12000 ? 128 : size_ / 4),
          step_(short_size_ / 8),
          rate_(float(rate)),
          fft_(pffft_new_setup(size_, PFFFT_REAL), pffft_destroy_setup),
          short_fft_(pffft_new_setup(short_size_, PFFFT_REAL), pffft_destroy_setup) {
        if (!fft_ || !short_fft_ || !(rate >= 8000 && rate <= 192000)) {
            throw std::invalid_argument("Unsupported rate");
        }
        for (auto* pair : {&input_, &time_output_, &output_, &spectrum_}) {
            for (auto& b : *pair) {
                b.resize(size_);
            }
        }
        for (auto* b : {&window_, &work_, &scratch_, &band_, &level_, &cut_, &lift_, &gain_, &prominence_}) {
            b->resize(size_);
        }
        peaks_.reserve(size_ / 2);
        time_window_.resize(short_size_);
        for (int i = 0; i < short_size_; ++i) {
            time_window_[i] = float(.5 - .5 * std::cos(2 * std::numbers::pi * i / short_size_));
        }
        smooth_ = 1 - std::exp(-1 / (0.005f * rate_));
        for (int i = 0; i < size_; ++i) {
            double a = 2 * std::numbers::pi * i / size_;
            window_[i] = float(.35875 - .48829 * cos(a) + .14128 * cos(2 * a) - .01168 * cos(3 * a));
            band_[i] = Band(i * rate_ / size_);
        }
        Reset();
    }

    int Latency() const { return size_; }

    void Reset() {
        for (auto* pair : {&input_, &time_output_, &output_}) {
            for (auto& b : *pair) {
                std::fill(b.begin(), b.end(), 0);
            }
        }
        std::fill(gain_.begin(), gain_.end(), 0);
        std::fill(prominence_.begin(), prominence_.end(), 0);
        pos_ = 0;
        for (auto& levels : history_) {
            levels.fill(-200);
        }
        forward_.fill(-200);
        age_.fill(0);
        time_gain_.fill(0);
        fresh_ = true;
    }

    Stereo Process(Stereo x, const Settings& s) {
        // Beyond unity, scale dB targets only. Extrapolating the mix can invert deep cuts.
        float wet = s[kMix] * std::min(100.f, s[kAmount]) * .0001f;
        float delta = s[kDelta];
        if (s[kBypass]) {
            wet = delta = 0;
        }
        mix_ = fresh_ ? wet : mix_ + smooth_ * (wet - mix_);
        delta_ = fresh_ ? delta : delta_ + smooth_ * (delta - delta_);
        fresh_ = false;
        if (pos_ % step_ == 0) {
            Temporal(s);
        }
        Stereo y{};
        for (int c = 0; c < 2; ++c) {
            float dry = input_[c][pos_];
            float change = output_[c][pos_] + time_output_[c][pos_];
            time_output_[c][pos_] = 0;
            y[c] = (1 - delta_) * dry + mix_ * change;
            input_[c][pos_] = std::isfinite(x[c]) ? x[c] : 0;
            output_[c][pos_] = 0;
        }
        pos_ = (pos_ + 1) & (size_ - 1);
        if (pos_ % hop_ == 0) {
            Frame(s);
        }
        return y;
    }

private:
    using Buffer = std::vector<float>;

    static float Fade(float x) {
        x = std::clamp(x, 0.f, 1.f);
        return x * x * (3 - 2 * x);
    }

    static float Db(float power) { return 10 * std::log10(power + 1e-20f); }

    static float Linear(float db) { return std::exp2(db / 6.0206f); }

    static float AutoDepth(const Settings& s) {
        return s[kAuto] ? std::max(1.f, s[kAmount] / 100.f) : 1.f;
    }

    static float Band(float hz) {
        static constexpr int kEdges[] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 10, 12, 14, 16, 20, 24, 28, 34, 40, 48, 60, 78, 100};
        float f = hz / 200;
        int i = 0;
        while (i < 20 && f > kEdges[i + 1]) {
            ++i;
        }
        return i + (f - kEdges[i]) / (kEdges[i + 1] - kEdges[i]);
    }

    void Spectrum(const Settings& s, float peak) {
        const int end = std::min(size_ / 2, int(20000 * size_ / rate_));
        const float scale = 2 / (.35875f * size_);
        float top = -200;
        peaks_.clear();
        for (int i = 1; i < end; ++i) {
            float p = 0;
            for (auto& b : spectrum_) {
                float x = b[2 * i], y = b[2 * i + 1];
                p = std::max(p, x * x + y * y);
            }
            level_[i] = Db(p * scale * scale);
            top = std::max(top, level_[i]);
            cut_[i] = lift_[i] = 0;
        }
        float floor = std::max(s[kFloor], top - 60);
        for (int i = 2; i < end - 1; ++i) {
            if (level_[i] > floor && level_[i] >= level_[i - 1] && level_[i] > level_[i + 1]) {
                peaks_.push_back(i);
            }
        }

        const bool automatic = s[kAuto] != 0;
        float room = Fade((1 - peak) / .65f);
        if (automatic) {
            for (int b : peaks_) {
                // Count quieter neighbours outside the main lobe to reject noise peaks.
                float contrast = 0;
                int count = 0;
                for (int i = std::max(1, b - 12); i <= std::min(end - 1, b + 12); ++i) {
                    if (std::abs(i - b) < 4) {
                        continue;
                    }
                    contrast += Fade((level_[b] - level_[i] - 3) / 15);
                    ++count;
                }
                work_[b] = Fade((contrast / count - .18f) / .57f);
            }
        }
    // Harmonics can have equally loud neighbours. Track the valleys on both sides
    // of each peak to distinguish sustained partials from random spectral maxima.
    std::fill(scratch_.begin(), scratch_.begin() + end, 0);
    for (int b : peaks_) {
        float left = level_[b], right = level_[b];
        for (int i = 1; i <= 4; ++i) {
            if (b - i >= 1) {
                left = std::min(left, level_[b - i]);
            }
            if (b + i < end) {
                right = std::min(right, level_[b + i]);
            }
        }
        float strength = Fade((level_[b] - std::max(left, right) - 4) / 12);
        scratch_[b] = strength;
    }
    const float follow = 1 - std::exp(-hop_ / (.05f * rate_));
    for (int i = 1; i < end; ++i) {
        prominence_[i] += follow * (scratch_[i] - prominence_[i]);
    }
    auto first = peaks_.begin();
    const float drive = AutoDepth(s);
    float margin = 9 + (70 - std::min(100.f, s[kAmount])) * .12f - 2 * (drive - 1);

    for (int a : peaks_) {
        float depth = 0;
        while (band_[*first] < band_[a] - 3) {
            ++first;
        }
        for (auto it = first; it != peaks_.end(); ++it) {
            int b = *it;
            float distance = band_[b] - band_[a];
            if (distance > 5) {
                break;
            }
            int gap = std::abs(b - a);
            if (distance < -3 || gap < 4 || level_[b] >= level_[a]) {
                continue;
            }
            float spread = distance > 0 ? 6 * distance : -12 * distance;
            float difference = level_[a] - level_[b];
            float tonal = Fade((std::min(prominence_[a], prominence_[b]) - .28f) / .52f);
            float close = tonal * Fade((difference - 1) / 5)
                        * Fade((difference - spread + 8 + 2 * (drive - 1)) / 20);
            float original = gap >= 5 ? Fade((difference - spread - margin) / 18) : 0;
            float risk = std::max(original, close)
                       * Fade((level_[b] - floor) / 14)
                       * Fade(distance > 0 ? 5 - distance : 3 + distance);
            float cut = risk, lift = risk;
            if (automatic) {
                float confidence = std::max(tonal, work_[b] * (.4f + .6f * work_[a]));
                float budget = 7.5f * drive * risk * confidence;
                float share = .38f + .32f * room * work_[b];
                cut = std::min(4.f * drive, budget * (1 - share));
                lift = budget * share;
            }
            depth = std::max(depth, cut);
            lift_[b] = std::max(lift_[b], lift);
        }
        cut_[a] = depth;
    }
        const float attack = 1 - std::exp(-hop_ / (.009f * rate_));
        const float release = 1 - std::exp(-1000 * hop_ / (s[kRelease] * rate_));
        std::fill(work_.begin(), work_.begin() + end, 0);
        std::fill(scratch_.begin(), scratch_.begin() + end, 0);
        for (int a : peaks_) {
            for (int k = std::max(1, a - 3); k <= std::min(end - 1, a + 3); ++k) {
                float weight = Fade((4.f - std::abs(k - a)) / 2.5f);
                work_[k] = std::max(work_[k], cut_[a] * weight);
                scratch_[k] = std::max(scratch_[k], lift_[a] * weight);
            }
        }
        for (int i = 1; i < size_ / 2; ++i) {
            float target = 0;
            if (i < end) {
                target = automatic ? scratch_[i] - work_[i] : scratch_[i] * s[kLift] - work_[i] * s[kCut];
            }
            float& g = gain_[i];
            g += (target - g) * (std::abs(target) > std::abs(g) || target * g < 0 ? attack : release);
            if (std::abs(g) < 1e-6f) {
                g = 0;
            }
            float diff = Linear(g) - 1;
            for (auto& b : spectrum_) {
                b[2 * i] *= diff;
                b[2 * i + 1] *= diff;
            }
        }
    }

    void Frame(const Settings& s) {
        float peak = 0;
        for (int c = 0; c < 2; ++c) {
            for (int i = 0; i < size_; ++i) {
                float x = input_[c][(pos_ + i) & (size_ - 1)];
                peak = std::max(peak, std::abs(x));
                work_[i] = x * window_[i];
            }
            pffft_transform_ordered(fft_.get(), work_.data(), spectrum_[c].data(), scratch_.data(), PFFFT_FORWARD);
        }
        Spectrum(s, peak);
        // Eight shifts of the squared periodic Blackman-Harris window sum to a constant.
        constexpr double kNorm = 8 * (.35875 * .35875 + .5 * (.48829 * .48829 + .14128 * .14128 + .01168 * .01168));
        for (int c = 0; c < 2; ++c) {
            spectrum_[c][0] = spectrum_[c][1] = 0;
            pffft_transform_ordered(fft_.get(), spectrum_[c].data(), work_.data(), scratch_.data(), PFFFT_BACKWARD);
            for (int i = 0; i < size_; ++i) {
                output_[c][(pos_ + i) & (size_ - 1)] += work_[i] * window_[i] * float(1 / (size_ * kNorm));
            }
        }
    }

    void Temporal(const Settings& s) {
        constexpr int kCenter = 6;
        const int n = short_size_;
        const float dt = 1000.f * step_ / rate_;
        for (size_t i = 1; i < history_.size(); ++i) {
            history_[i - 1] = history_[i];
        }
        auto& future = history_.back();
        future.fill(0);
        // The long transform's delay already contains the short window and eight future hops.
        for (int c = 0; c < 2; ++c) {
            for (int i = 0; i < n; ++i) {
                work_[i] = input_[c][(pos_ + n + i) & (size_ - 1)] * time_window_[i];
            }
            auto& b = spectrum_[c];
            pffft_transform_ordered(short_fft_.get(), work_.data(), b.data(), scratch_.data(), PFFFT_FORWARD);
            for (int k = 1; k < n / 2; ++k) {
                int band = int(band_[k * (size_ / n)]);
                if (band >= kBands) {
                    break;
                }
                future[band] += b[2 * k] * b[2 * k] + b[2 * k + 1] * b[2 * k + 1];
            }
        }
        for (auto& power : future) {
            power = Db(power / (.375f * n * n));
        }

        const float amount = s[kTimeAmount] / 100.f;
        const float depth = s[kAuto] ? 5.f * std::sqrt(AutoDepth(s)) : s[kTemporal];
        const float max_lift = std::min(16.f, amount * depth);
        for (int b = 0; b < kBands; ++b) {
            float now = history_[kCenter][b];
            float before = history_.front()[b];
            float after = history_.back()[b];
            float backward = now;
            for (int j = 1; j <= 8; ++j) {
                backward = std::max(backward, history_[kCenter + j][b] - 1.35f * j * dt);
            }

            forward_[b] -= .22f * dt;
            age_[b] += dt;
            if (now >= forward_[b]) {
                forward_[b] = now;
                age_[b] = 0;
            }
            float post = Fade((forward_[b] - now - 3) / 15) * Fade((100 - age_[b]) / 38);
            float pre = Fade((backward - now - 4) / 18);
            float gate = Fade((now - s[kFloor]) / 18);
            float slope = std::abs(history_[kCenter + 1][b] - history_[kCenter - 1][b]);
            float stable = 1 - Fade((slope - 4) / 11);
            float lift = std::max(post, .72f * pre) * stable * gate * Fade((-now - 2) / 14);
            float attack = Fade((now - before - 4) / 15) * Fade((now - after - 2) / 12) * gate;
            float target = max_lift * lift - std::min(7.f, .52f * max_lift) * attack;
            float tau = target < time_gain_[b] ? 1.2f : 3.5f;
            time_gain_[b] += (target - time_gain_[b]) * (1 - std::exp(-dt / tau));
            if (std::abs(time_gain_[b]) < 1e-6f) {
                time_gain_[b] = 0;
            }
        }

        // Apply a separate residual so overlapping windows never reprocess their own output.
        for (int c = 0; c < 2; ++c) {
            for (int i = 0; i < n; ++i) {
                int j = (pos_ + i) & (size_ - 1);
                work_[i] = (input_[c][j] + output_[c][j]) * time_window_[i];
            }
            auto& bins = spectrum_[c];
            pffft_transform_ordered(short_fft_.get(), work_.data(), bins.data(), scratch_.data(), PFFFT_FORWARD);
            bins[0] = bins[1] = 0;
            for (int k = 1; k < n / 2; ++k) {
                float band = band_[k * (size_ / n)];
                float u = std::clamp(band - .5f, 0.f, float(kBands - 1));
                int lo = int(u);
                float db = std::lerp(time_gain_[lo], time_gain_[std::min(lo + 1, kBands - 1)], u - lo);
                float diff = Linear(db * Fade(kBands - band)) - 1;
                bins[2 * k] *= diff;
                bins[2 * k + 1] *= diff;
            }
            pffft_transform_ordered(short_fft_.get(), bins.data(), work_.data(), scratch_.data(), PFFFT_BACKWARD);
            for (int i = 0; i < n; ++i) {
                time_output_[c][(pos_ + i) & (size_ - 1)] += work_[i] * time_window_[i] / (3 * n);
            }
        }
    }

    static constexpr int kBands = 21;
    using Bands = std::array<float, kBands>;

    std::array<Bands, 15> history_{};
    Bands forward_{}, age_{}, time_gain_{};
    std::array<Buffer, 2> time_output_;
    Buffer time_window_;
    int size_, hop_, short_size_, step_, pos_{};
    float rate_, mix_, delta_, smooth_;
    bool fresh_{};
    std::unique_ptr<PFFFT_Setup, decltype(&pffft_destroy_setup)> fft_, short_fft_;
    std::array<Buffer, 2> input_, output_, spectrum_;
    Buffer window_, work_, scratch_, band_, level_, cut_, lift_, gain_, prominence_;
    std::vector<int> peaks_;
};

} // namespace unmask_demo
