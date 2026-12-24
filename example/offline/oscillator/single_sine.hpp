#pragma once
#include <qwqdsp/minimax_sine.hpp>
#include <qwqdsp/oscillator/table_sine_v3.hpp>
#include <qwqdsp/oscillator/vic_sine_osc.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <utility>

namespace single_sine {

inline constexpr double kSampleRate = 48000.0;
inline constexpr double kTau = 2 * std::numbers::pi;

// One cycle occupies 62 bits. The two extra bits are ignored on readout.
inline uint64_t Encode(double cycles) {
    return uint64_t(int64_t(std::nearbyint(cycles * 0x1p62)));
}

struct Phase {
    uint64_t phase_{};
    uint64_t step_{};

    void Reset(double phase) {
        phase_ = Encode(std::remainder(phase, kTau) / kTau);
    }

    void SetFreq(float frequency) {
        step_ = Encode(frequency * (1.0 / kSampleRate));
    }

    uint32_t Advance() {
        phase_ += step_;
        return uint32_t(phase_ >> 30);
    }
};

template<int kBits>
struct Quadratic : Phase {
    struct Row {
        float constant, linear, quadratic;
    };

    static constexpr int kSize = 1 << kBits;
    inline static const auto kTable = [] {
        std::array<Row, kSize> table{};
        constexpr double kH = kTau / kSize;
        for (int i = 0; i < kSize; ++i) {
            double x = (i + 0.5) * kH;
            // Project t^3 onto t at the three Chebyshev nodes on [-1/2,1/2].
            table[i] = {
                float(std::sin(x)),
                float(kH * std::cos(x) * (1 - kH * kH / 32)),
                float(-0.5 * kH * kH * std::sin(x))
            };
        }
        return table;
    }();

    float Tick() {
        auto p = Advance();
        auto row = kTable[p >> (32 - kBits)];
        float t = float(int32_t((p << kBits) ^ 0x80000000u)) * 0x1p-32f;
        return row.constant + t * (row.linear + t * row.quadratic);
    }
};

inline float Evaluate(int32_t centered) {
    double t = 0.25 - std::abs(double(centered)) * 0x1p-32;
    namespace mm = qwqdsp::minimax_sine;
    return float(mm::detail::Horner(mm::kSin9Coeffs, t));
}

struct Polynomial : Phase {
    float Tick() {
        return Evaluate(int32_t(Advance() - 0x40000000u));
    }
};

struct BatchPolynomial : Phase {
    void Render(const float* frequencies, float* output, int n) {
        while (n > 0) {
            int count = std::min(64, n);
            uint64_t steps[64];
            int32_t centered[64];
            // Isolate the serial prefix sum so the other loops can vectorize.
            for (int i = 0; i < count; ++i)
                steps[i] = Encode(frequencies[i] * (1.0 / kSampleRate));
            for (int i = 0; i < count; ++i) {
                phase_ += steps[i];
                centered[i] = int32_t(uint32_t(phase_ >> 30) - 0x40000000u);
            }
            for (int i = 0; i < count; ++i)
                output[i] = Evaluate(centered[i]);
            frequencies += count;
            output += count;
            n -= count;
        }
    }
};

struct Table : Phase {
    float Tick() {
        return qwqdsp_oscillator::TableSineV3<float>::Sine(Advance());
    }
};

struct MergedShears {
    double y_{}, w_{1}, a_{}, b_{}, sign_{1};

    void Reset(double phase) {
        y_ = std::sin(phase);
        w_ = std::cos(phase) - a_ * y_;
    }

    void SetFreq(float frequency) {
        double f = frequency;
        sign_ = 1;
        if (std::abs(f) > kSampleRate / 4) {
            f -= std::copysign(kSampleRate / 2, f);
            sign_ = -1;
        }
        double a = std::tan(f * (std::numbers::pi / kSampleRate));
        // Preserve w = cos(phase) - a * sin(phase) across frequency changes.
        w_ += (a_ - a) * y_;
        a_ = a;
        b_ = 2 * a / (1 + a * a);
    }

    float Tick() {
        y_ += b_ * w_;
        w_ -= 2 * a_ * y_;
        y_ *= sign_;
        w_ *= sign_;
        return float(y_);
    }
};

struct Unit {
    double sine, cosine;
};

inline Unit Lookup(uint64_t phase) {
    static const auto kTable = [] {
        std::array<Unit, 512> table{};
        for (int i = 0; i < 512; ++i) {
            double w = (i < 256 ? i : i - 512) * (kTau / 512);
            table[i] = {std::sin(w), std::cos(w)};
        }
        table[128] = {1, 0};
        table[256] = {0, -1};
        table[384] = {-1, 0};
        return table;
    }();
    // Sign-extend the low 53 bits as an offset from the nearest table entry.
    auto [s, c] = kTable[((phase + (1ULL << 52)) >> 53) & 511];
    double x = double(int64_t(phase << 11)) * (kTau * 0x1p-73);
    double z = x * x;
    double a = x * (1 + z * (-1.0 / 6 + z / 120));
    double b = 1 + z * (-0.5 + z * (1.0 / 24 - z / 720));
    return {s * b + c * a, c * b - s * a};
}

template<bool kFast>
struct Rotation {
    Unit state_{0, 1}, rotation_{0, 1};

    void Reset(double phase) {
        state_ = {std::sin(phase), std::cos(phase)};
    }

    void SetFreq(float frequency) {
        if constexpr (kFast) {
            rotation_ = Lookup(Encode(frequency * (1.0 / kSampleRate)));
        } else {
            double w = frequency * (kTau / kSampleRate);
            rotation_ = {std::sin(w), std::cos(w)};
        }
    }

    float Tick() {
        auto [s, c] = state_;
        auto [a, b] = rotation_;
        state_ = {s * b + c * a, c * b - s * a};
        return float(state_.sine);
    }
};

struct Resonator : Phase {
    static constexpr int kInterval = 256;
    double y_{}, previous_{}, coefficient_{2};
    int remaining_{};

    void Reset(double phase) {
        Phase::Reset(phase);
        remaining_ = 0;
    }

    void SetFreq(float frequency) {
        Phase::SetFreq(frequency);
        coefficient_ = 2 * Lookup(step_).cosine;
        remaining_ = 0;
    }

    void Seed() {
        y_ = Lookup(phase_).sine;
        previous_ = Lookup(phase_ - step_).sine;
        remaining_ = kInterval;
    }

    double Next() {
        previous_ = std::exchange(y_, coefficient_ * y_ - previous_);
        return y_;
    }

    float Tick() {
        if (!remaining_) Seed();
        --remaining_;
        phase_ += step_;
        return float(Next());
    }
};

struct ParallelResonator : Resonator {
    void Render(float* output, int n) {
        // Three doublings give 2*cos(8*w) for eight independent recurrences.
        double stride = coefficient_;
        for (int i = 0; i < 3; ++i) stride = stride * stride - 2;
        while (n > 0) {
            int count = std::min(n, kInterval);
            Seed();
            double a[8], b[8];
            int first = std::min(count, 16);
            for (int i = 0; i < first; ++i) {
                double y = Next();
                (i < 8 ? a[i] : b[i - 8]) = y;
                output[i] = float(y);
            }
            int j = first;
            for (; j + 8 <= count; j += 8) {
                for (int i = 0; i < 8; ++i) {
                    double next = stride * b[i] - a[i];
                    a[i] = b[i];
                    b[i] = next;
                    output[i + j] = float(next);
                }
            }
            for (int i = 0; j < count; ++j, ++i)
                output[j] = float(stride * b[i] - a[i]);
            phase_ += count * step_;
            output += count;
            n -= count;
        }
        remaining_ = 0;
    }
};

} // namespace single_sine
