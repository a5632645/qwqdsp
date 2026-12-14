// Vicanek 反相 IIR：H_rev(z) = H(z)H(1/z)，因此幅度是原型的平方，脉冲响应关于峰值对称。
// https://vicanek.de/articles/ReverseIIR.pdf
#include <qwqdsp/convert.hpp>
#include <qwqdsp/filter/biquad.hpp>
#include <qwqdsp/filter/rbj.hpp>
#include <qwqdsp/spectral/real_fft_adv.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <format>
#include <iostream>
#include <numbers>
#include <string_view>

namespace {
int g_failures = 0;

void Check(bool ok, std::string_view what, double got, double limit) {
    if (!ok) {
        ++g_failures;
        std::cout << std::format("  FAIL {}: got {:.3e}, limit {:.3e}\n", what, got, limit);
    }
}

template <int NDelay>
class Delay {
public:
    static constexpr int kMask = NDelay - 1;

    void Reset() noexcept {
        wpos_ = 0;
        buffer_.fill(0.0f);
    }

    float Get() noexcept {
        return buffer_[wpos_];
    }

    void Push(float x) noexcept {
        buffer_[wpos_] = x;
        ++wpos_;
        wpos_ &= kMask;
    }
private:
    std::array<float, NDelay> buffer_;
    int wpos_{};
};

/// 把二阶节的极点逐次平方，累加到 2^NState 个抽头的延迟线上。
template <int NState> requires (NState >= 0)
class ReverseState {
public:
    void Reset() noexcept {
        s1_.Reset();
        s2_.Reset();
    }

    void Set(float a1, float a2) noexcept {
        float re_c = -a1 / 2.0f;
        float c2 = a2;
        for (int i = 0; i < NState; ++i) {
            re_c = 2 * re_c * re_c - c2;
            c2 = c2 * c2;
        }
        a1_ = 2 * re_c;
        a2_ = c2;
    }

    float Tick(float x) noexcept {
        float y = a2_ * x + s2_.Get() + a1_ * s1_.Get();
        s2_.Push(s1_.Get());
        s1_.Push(x);
        return y;
    }
private:
    static constexpr int kDelay = 1 << NState;
    Delay<kDelay> s1_;
    Delay<kDelay> s2_;
    float a2_{};
    float a1_{};
};

class ReverseFilter {
public:
    void Reset() noexcept {
        biquad_.Reset();
        s0_.Reset();
        s1_.Reset();
        s2_.Reset();
        s3_.Reset();
        s4_.Reset();
        s5_.Reset();
        biquad2_.Reset();
    }

    void Set(qwqdsp_filter::BiquadCoeff c) noexcept {
        biquad_.Set(c);
        s0_.Set(c.a1, c.a2);
        s1_.Set(c.a1, c.a2);
        s2_.Set(c.a1, c.a2);
        s3_.Set(c.a1, c.a2);
        s4_.Set(c.a1, c.a2);
        s5_.Set(c.a1, c.a2);

        c.a1 = 0;
        c.a2 = 0;
        biquad2_.Set(c);
    }

    float Tick(float x) noexcept {
        x = s0_.Tick(x);
        x = s1_.Tick(x);
        x = s2_.Tick(x);
        x = s3_.Tick(x);
        x = s4_.Tick(x);
        x = s5_.Tick(x);
        x = biquad_.Tick(x);
        x = biquad2_.Tick(x);
        return x;
    }
private:
    qwqdsp_filter::Biquad biquad_;
    qwqdsp_filter::Biquad biquad2_;
    ReverseState<0> s0_;
    ReverseState<1> s1_;
    ReverseState<2> s2_;
    ReverseState<3> s3_;
    ReverseState<4> s4_;
    ReverseState<5> s5_;
};
} // namespace

int main() {
    constexpr size_t kIrLen = 1024;

    qwqdsp_filter::RBJ rbj;
    rbj.Lowpass(std::numbers::pi_v<float> / 2, std::numbers::sqrt2_v<float> / 2);
    auto coeff = rbj.ToBiquadCoeff();

    ReverseFilter reverse;
    reverse.Reset();
    reverse.Set(coeff);

    qwqdsp_filter::Biquad forward;
    forward.Set(coeff);

    float ir_reverse[kIrLen]{1.0f};
    float ir_forward[kIrLen]{1.0f};
    for (size_t i = 0; i < kIrLen; ++i) {
        ir_reverse[i] = reverse.Tick(ir_reverse[i]);
        ir_forward[i] = forward.Tick(ir_forward[i]);
    }

    // 零相位：脉冲响应必须关于峰值对称。
    size_t peak = 0;
    float peak_abs = 0.0f;
    for (size_t i = 0; i < kIrLen; ++i) {
        float const a = std::abs(ir_reverse[i]);
        if (a > peak_abs) {
            peak_abs = a;
            peak = i;
        }
    }
    double max_asym = 0.0;
    for (size_t d = 0; peak >= d && peak + d < kIrLen; ++d) {
        max_asym = std::max(max_asym, std::abs(ir_reverse[peak - d] - ir_reverse[peak + d]) / (peak_abs + 1e-30));
    }
    Check(max_asym < 1e-5, "反相滤波器脉冲响应关于峰值对称", max_asym, 1e-5);

    qwqdsp_spectral::RealFftAdv fft;
    fft.Init(kIrLen);

    float gains_reverse[kIrLen / 2 + 1];
    float gains_forward[kIrLen / 2 + 1];
    fft.FFTGainPhase(ir_reverse, gains_reverse);
    fft.FFTGainPhase(ir_forward, gains_forward);

    // 幅度是原型的平方；只在原型仍有意义的频段内比较，深阻带只剩舍入噪声。
    double max_dev = 0.0;
    for (size_t i = 0; i < kIrLen / 2 + 1; ++i) {
        double const db_forward = qwqdsp::convert::Gain2Db<-200.0f>(gains_forward[i]);
        if (db_forward < -60.0) {
            continue;
        }
        double const db_reverse = qwqdsp::convert::Gain2Db<-200.0f>(gains_reverse[i]);
        max_dev = std::max(max_dev, std::abs(db_reverse - 2.0 * db_forward));
    }
    Check(max_dev < 0.5, "反相滤波器幅度谱为原型幅度的平方 (dB)", max_dev, 0.5);

    if (g_failures != 0) {
        std::cout << std::format("{} failure(s)\n", g_failures);
        return 1;
    }
    std::cout << "PASS\n";
    return 0;
}
