#pragma once
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <qwqdsp/filter/readout4.hpp>

namespace ott_demo {
constexpr int kRate = 48000;
using Filter = qwqdsp_filter::Readout4<>;
using Bands = Filter::Bands;
enum Field {
    Input,
    Below,
    Up,
    Above,
    Down,
    Attack,
    Release,
    Output,
    Count
};
enum Global {
    Low = 3 * Count,
    High,
    Trim,
    Time,
    Amount,
    Knee,
    Rms,
    Solo,
    Bypass,
    Total
};
using Params = std::array<float, Total>;

// Rows are stored in detector order, low to high. Ratios use reciprocal slope.
static constexpr Params kDefault{5.2f,   -33.8f, 4.17f, -33.8f, 66.7f, 47.8f, 282,    10.3f, 5.2f,   -41.8f, 4.17f,
                                 -30.2f, 66.7f,  22.4f, 282,    5.7f,  5.2f,  -40.8f, 4.17f, -35.5f, 100,    13.5f,
                                 132,    10.3f,  88.3f, 2500,   0,     100,   100,    1,     1,      0,      0};

inline float Linear(float db) {
    return std::exp2(db / 6.020599913f);
}
inline float Db(float x) {
    return 20 * std::log10(std::max(x, 1.e-6f));
}
inline float Bend(float x, float width) {
    if (x >= width * .5f)
        return x;
    if (x <= -width * .5f)
        return 0;
    float d = x + width * .5f;
    return d * d / (2 * width);
}

struct Engine {
    Filter filter_;
    Bands env_{};
    Bands gain_db_{};
    Bands levels_{-120, -120, -120};
    Bands dynamics_{};
    Bands attack_{};
    Bands release_{};
    Params p_{};
    float trim_db_{};
    float wet_{};
    float solo_[3]{};
    float monitor_{};

    void Configure(Params p) {
        if (p[Low] != p_[Low] || p[High] != p_[High]) {
            filter_.SetCutoff(p[Low], p[High], kRate);
            filter_.Reset();
            wet_ = 0;
        }
        for (int i = 0; i < 3; ++i) {
            auto* row = p.data() + i * Count;
            row[Above] = std::max(row[Below], row[Above]);
            float dt = -100000.f / (kRate * p[Time]);
            attack_[i] = -std::expm1(dt / row[Attack]);
            release_[i] = -std::expm1(dt / row[Release]);
        }
        p_ = p;
    }

    float Tick(float x) {
        auto frame = filter_.Analyze(x);
        auto bands = filter_.Detect(frame);
        Bands gains;
        float solo = 0;
        float width = p_[Knee] * 6;
        for (int i = 0; i < 3; ++i) {
            auto* row = p_.data() + i * Count;
            float power = bands[i] * bands[i];
            float coeff = power > env_[i] ? attack_[i] : release_[i];
            if (!p_[Rms]) {
                float peak = std::sqrt(env_[i]);
                peak += coeff * (std::sqrt(power) - peak);
                env_[i] = peak * peak;
            }
            else
                env_[i] += coeff * (power - env_[i]);
            if (env_[i] < 1.e-25f)
                env_[i] = 0;
            float level = 10 * std::log10(std::max(env_[i], 1.e-12f)) + row[Input];
            float boost = Bend(row[Below] - level, width) * (1 - 1 / row[Up]);
            float slope = row[Down] >= 100 ? 0 : 1 / row[Down];
            float cut = Bend(level - row[Above], width) * (1 - slope);
            // Limit upward gain on silence and fade it out near the noise floor.
            boost = std::min(boost, 24.f) * std::clamp((level + 90) / 20, 0.f, 1.f);
            levels_[i] = level;
            dynamics_[i] = (boost - cut) * p_[Amount] * .01f;
            float target = row[Input] + row[Output] + dynamics_[i];
            gain_db_[i] += .01f * (target - gain_db_[i]);
            gains[i] = Linear(gain_db_[i]);
            solo_[i] += .01f * ((int(p_[Solo]) & (1 << i) ? 1.f : 0.f) - solo_[i]);
            solo += solo_[i] * bands[i] * gains[i];
        }
        auto mix = filter_.Prepare(gains);
        trim_db_ += .01f * (p_[Trim] - trim_db_);
        float trim = Linear(trim_db_);
        wet_ += .01f * ((1 - p_[Bypass]) - wet_);
        monitor_ += .01f * ((p_[Solo] ? 1.f : 0.f) - monitor_);
        float y = Filter::Synthesize(x, frame, mix);
        return x + wet_ * (trim * ((1 - monitor_) * y + solo) - x);
    }
};
} // namespace ott_demo
