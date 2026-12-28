#include <qwqdsp/filter/bilinear_svf_design.hpp>
#include <qwqdsp/filter/tpt_svf.hpp>
#include <qwqdsp/filter/biquad.hpp>
#include <qwqdsp/filter/rbj.hpp>
#include <qwqdsp/convert.hpp>
#include <algorithm>
#include <complex>
#include <cstdio>

using namespace qwqdsp_filter;
using One = TptSvf<1>;
using Two = TptSvf<2>;
using Complex = std::complex<double>;

template<int N>
struct Baseline {
    Biquad low_[N];
    Biquad high_[N];

    void SetCutoff(float f, float fs) {
        float const w = qwqdsp::convert::Freq2W(f, fs);
        for (int i = 0; i < N; ++i) {
            float const q = N == 1 ? 0.5f : N == 2 ? std::numbers::sqrt2_v<float> * 0.5f
                : N == 3 ? (i == 0 ? 0.5f : 1.f) : (i < 2 ? 1.3065630f : 0.54119610f);
            RBJ design;
            design.Lowpass(w, q);
            low_[i].Set(design.ToBiquadCoeff());
            design.Highpass(w, q);
            high_[i].Set(design.ToBiquadCoeff());
        }
    }

    std::pair<float, float> Tick(float x) {
        float low = x;
        float high = x;
        for (int i = 0; i < N; ++i) {
            low = low_[i].Tick(low);
            high = high_[i].Tick(high);
        }
        return {low, N % 2 ? -high : high};
    }
};

template<int N>
struct Split {
    static constexpr float kA = 1.847759065f;
    static constexpr float kB = 0.765366865f;
    static constexpr float kRoot = std::numbers::sqrt2_v<float>;
    One pole_[2];
    Two first_[2];
    Two second_[2];
    One::Coeffs p_;
    Two::Coeffs a_;
    Two::Coeffs b_;

    void SetCutoff(float f, float fs) {
        auto w = qwqdsp::convert::Freq2W(f, fs);
        BilinearSvfDesign design;
        if constexpr (N == 3) p_ = One::Prepare(design.Lowpass(w));
        constexpr float kDamping = N == 1 ? 2 : N == 2 ? kRoot : N == 3 ? 1 : kA;
        a_ = Two::Prepare(design.SecondOrder(w, kDamping / 2, 1, 0, 0));
        if constexpr (N == 4) b_ = Two::Prepare(design.SecondOrder(w, kB / 2, 1, 0, 0));
    }

    std::pair<float, float> Tick(float x) {
        float u = x;
        if constexpr (N == 3) u = pole_[0].Tick(x, p_);
        auto [h, b, l] = first_[0].TickModes(u, a_);
        if constexpr (N == 1) return {l, -h};
        float ap = x - (2 * kRoot) * b;
        if constexpr (N == 3) ap = (2 * l - x) + 4 * h;
        if constexpr (N == 4) {
            auto modes = second_[0].TickModes(l, b_);
            ap = x + (2 * (kA + kB)) * (kB * modes[0] - b);
            l = modes[2];
        }
        if constexpr (N == 3) l = pole_[1].Tick(l, p_);
        l = first_[1].Tick(l, a_);
        if constexpr (N == 4) l = second_[1].Tick(l, b_);
        return {l, ap - l};
    }
};

template<int N>
struct Symmetric {
    static constexpr float kA = Split<4>::kA;
    static constexpr float kB = Split<4>::kB;
    static constexpr float kRoot = Split<4>::kRoot;
    Two stages_[N];
    Two::Coeffs first_;
    Two::Coeffs last_;

    void SetCutoff(float f, float fs) {
        auto w = qwqdsp::convert::Freq2W(f, fs);
        BilinearSvfDesign design;
        constexpr float kFirst = N == 2 ? kRoot : N == 3 ? 2 : kA;
        constexpr float kLast = N == 2 ? kRoot : N == 3 ? 1 : kB;
        first_ = Two::Prepare(design.SecondOrder(w, kFirst / 2, 1, 0, 0));
        last_ = Two::Prepare(design.SecondOrder(w, kLast / 2, 1, 0, 0));
    }

    std::pair<float, float> Tick(float x) {
        auto [h1, b1, l1] = stages_[0].TickModes(x, first_);
        auto [h2, b2, l2] = stages_[1].TickModes(b1, N == 4 ? first_ : last_);
        if constexpr (N == 2) {
            return {l1 - kRoot*l2 - b2, h1 - kRoot*h2 - b2};
        }
        else {
            auto [h3, b3, l3] = stages_[2].TickModes(b2, last_);
            if constexpr (N == 3) {
                float common = b3 - b2;
                return {l1 - 2*l2 + common, -(h1 - 2*h2 + common)};
            }
            else {
                auto [h4, b4, l4] = stages_[3].TickModes(b3, last_);
                constexpr float kC = kA + 2*kB;
                constexpr float kD = 4 - 3*kRoot;
                constexpr float kE = kA - kB;
                float common = (2*kB*b3 - b2) + (kRoot - 1)*b4;
                return {l1 - kC*l2 + kD*l3 + kE*l4 + common,
                        h1 - kC*h2 + kD*h3 + kE*h4 + common};
            }
        }
    }
};

template<int N, class Filter>
bool Check(char const* name) {
    constexpr double kPi = std::numbers::pi;
    double worst = 0;
    double ripple = 0;
    double leakage = 0;
    double upper = 0;
    for (float fc : {30.f, 1000.f, 10000.f, 20000.f}) {
        double g = std::tan(kPi * fc / 48000);
        for (double r : {0., .01, .1, .25, .5, .9, 1., 1.1, 2., 4., 10., 100.}) {
            Filter filter{};
            filter.SetCutoff(fc, 48000);
            Complex step = std::polar(1., -2 * std::atan(g * r));
            Complex phase = 1;
            Complex low{};
            Complex high{};
            for (int i = 0; i < 65536; ++i) {
                auto [l, h] = filter.Tick(i == 0 ? 1.f : 0.f);
                low += double(l) * phase;
                high += double(h) * phase;
                phase *= step;
            }
            Complex d = 1;
            for (int j = 0; j < N; ++j) {
                auto pole = std::polar(1., kPi * (N + 1 + 2*j) / (2*N));
                d *= Complex(0, r) - pole;
            }
            auto ref = 1. / (d*d);
            double err = std::max(std::abs(low - ref), std::abs(high - std::pow(r, 2*N)*ref));
            if (!std::isfinite(err)) return false;
            worst = std::max(worst, err);
            ripple = std::max(ripple, std::abs(std::abs(low + high) - 1));
            if (r == 100) upper = std::max(upper, std::abs(low - ref));
            if (r == 0) leakage = std::max(leakage, std::abs(high));
        }
    }
    std::printf("LR%d %s  complex %.3g  sum %.3g  HP@DC %.3g LPerr@100 %.3g\n", 2*N, name, worst, ripple, leakage, upper);
    return worst < 1e-4 && ripple < 1e-4;
}

int main() {
    Check<1, Baseline<1>>("RBJ");
    Check<2, Baseline<2>>("RBJ");
    Check<3, Baseline<3>>("RBJ");
    Check<4, Baseline<4>>("RBJ");
    return !(Check<1, Split<1>>("SVF") && Check<2, Split<2>>("SVF")
          && Check<3, Split<3>>("SVF") && Check<4, Split<4>>("SVF")
          && Check<2, Symmetric<2>>("BP") && Check<3, Symmetric<3>>("BP")
          && Check<4, Symmetric<4>>("BP"));
}
