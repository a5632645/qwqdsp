#include <AudioFile.h>
#include <work_dir.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <span>
#include <vector>

namespace {
constexpr int kRate = 48000;
constexpr double kRt60 = 5.0;

struct Group {
    int count;
    double a1, a2;
};

#include "spring_fdn_coeffs.hpp"

struct Biquad {
    double b0, b1, b2, a1, a2;
    double s1 = 0, s2 = 0;

    double Tick(double x) {
        double y = b0 * x + s1;
        s1 = b1 * x - a1 * y + s2;
        s2 = b2 * x - a2 * y;
        return y;
    }
};

using Cascade = std::vector<Biquad>;

double Filter(Cascade& sections, double x) {
    for (auto& section : sections) {
        x = section.Tick(x);
    }
    return x;
}

class Branch {
public:
    Branch(int delay, double corner, std::span<const Group> groups)
        : buffer_(delay), drive_(corner ? 0.5 : 0.09) {
        if (corner) {
            double w = std::tan(std::numbers::pi * 1.05 * corner / kRate);
            for (int i : {1, 3}) {
                double damping = 2 * w * std::cos(i * std::numbers::pi / 8);
                double norm = 1 / (1 + damping + w*w);
                double b = w*w * norm;
                input_.push_back({b, 2*b, b, 2*(w*w - 1)*norm, (1 - damping + w*w)*norm});
            }
        }

        double alpha = std::log(1000.0) / (kRate * kRt60);
        gain_ = std::exp(-alpha * delay);
        for (auto [count, a1, a2] : groups) {
            dispersion_.insert(dispersion_.end(), count, Biquad{a2, a1, 1, a1, a2});
            // The radial derivative of log magnitude gives group delay.
            // Split the symmetric difference to limit error near narrow peaks.
            constexpr int kSplits = 4;
            double r = std::exp(-alpha * count / kSplits);
            loss_.insert(loss_.end(), kSplits, Biquad{r*r, a1*r, a2, a1*r, a2*r*r});
        }
    }

    double Read() {
        return Filter(dispersion_, buffer_[cursor_]);
    }

    double Attenuate(double x) {
        return gain_ * Filter(loss_, x);
    }

    void Write(double impulse, double feedback) {
        buffer_[cursor_] = drive_ * Filter(input_, impulse) + feedback;
        cursor_ = (cursor_ + 1) % buffer_.size();
    }

private:
    std::vector<double> buffer_;
    size_t cursor_ = 0;
    double drive_, gain_;
    Cascade input_, dispersion_, loss_;
};

using Frame = std::array<double, 4>;

Frame Mix(Frame x) {
    auto [a, b, c, d] = x;
    return {(a+b+c+d)/2, (a-b+c-d)/2, (a+b-c-d)/2, (a-b-c+d)/2};
}
}

int main() {
    Branch branches[] = {
        {2099, 4300, kBranch0},
        {2399, 4275, kBranch1},
        {2711, 4980, kBranch2},
        // The last wide biquad includes one extra sample of delay.
        {3181 - 1, 0, kBranch3},
    };
    AudioFile<float> ir;
    ir.setSampleRate(kRate);
    ir.setBitDepth(32);
    ir.setAudioBufferSize(2, 9 * kRate);
    float peak = 0;
    for (int n = 0; n < ir.getNumSamplesPerChannel(); ++n) {
        Frame returned, feedback;
        for (int i = 0; i < 4; ++i) {
            returned[i] = branches[i].Read();
            feedback[i] = branches[i].Attenuate(returned[i]);
        }
        auto output = Mix(returned);
        feedback = Mix(feedback);
        for (int i = 0; i < 4; ++i) {
            branches[i].Write(n == 0, feedback[i]);
        }
        for (int ch = 0; ch < 2; ++ch) {
            float sample = static_cast<float>(output[ch + 2]);
            if (!std::isfinite(sample)) return 1;
            ir.samples[ch][n] = sample;
            peak = std::max(peak, std::abs(sample));
        }
    }
    if (peak == 0) return 1;
    for (auto& channel : ir.samples) {
        for (auto& sample : channel) sample *= std::pow(10.0f, -0.05f) / peak;
    }
    return ir.save(qwqdsp_support::OutputFile("spring_fdn_full_ir.wav")) ? 0 : 1;
}
