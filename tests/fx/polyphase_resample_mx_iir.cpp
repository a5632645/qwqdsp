// Mx polyphase IIR resampler tests: analytic mask for every built-in prime-M preset
// (all target >= 100 dB stopband) plus real float32 kernel tone/count checks.
#include <qwqdsp/multirate/polyphase_resample_mx_iir.hpp>

#include <cmath>
#include <complex>
#include <cstddef>
#include <format>
#include <iostream>
#include <numbers>
#include <string_view>
#include <vector>

namespace {
using namespace qwqdsp_multirate;
using namespace qwqdsp_multirate::polyphase_resample_mx_iir_coeff;

int g_failures = 0;

void Check(bool ok, std::string_view what, double got, double limit) {
    if (!ok) {
        ++g_failures;
        std::cout << std::format("FAIL {}: got {:.4e}, limit {:.4e}\n", what, got, limit);
    }
}

template <class TCoeff>
std::complex<double> AnalyticH(double x) {
    using Kind = SectionKind;
    std::complex<double> const v = std::polar(1.0, -static_cast<double>(TCoeff::kM) * std::numbers::pi * x);
    std::complex<double> total{};
    for (std::size_t k = 0; k < TCoeff::kM; ++k) {
        std::complex<double> h{1.0, 0.0};
        for (std::size_t idx = TCoeff::kBranchOffsets[k]; idx < TCoeff::kBranchOffsets[k + 1]; ++idx) {
            Section const s = TCoeff::kSections[idx];
            double const a = s.a;
            double const b = s.b;
            std::complex<double> num{};
            std::complex<double> den{1.0, 0.0};
            if (s.kind == Kind::A) {
                num = a + v;
                den = 1.0 + a * v;
            }
            else if (s.kind == Kind::G) {
                num = (a + b) + (1.0 - b) * v;
                den = 1.0 + a * v;
            }
            else if (s.kind == Kind::K) {
                num = a * (1.0 + v);
                den = 1.0 + (2.0 * a - 1.0) * v;
            }
            else if (s.kind == Kind::F) {
                num = a + (1.0 - a) * v;
            }
            else {
                num = v;
            }
            h *= num / den;
        }
        total += h * std::polar(1.0, -std::numbers::pi * static_cast<double>(k) * x);
    }
    return total / static_cast<double>(TCoeff::kM);
}

template <class TCoeff>
void CheckAnalyticMask(std::string_view name, double w, double rp, double db) {
    constexpr int kGrid = 8192;
    double const m = static_cast<double>(TCoeff::kM);
    double const pass = (1.0 - w) / m;
    double const stop = (1.0 + w) / m;
    double pb_min = 1e30;
    double pb_max = 0.0;
    double sb_max = 0.0;
    for (int i = 0; i <= kGrid; ++i) {
        double const x = static_cast<double>(i) / kGrid;
        double const amp = std::abs(AnalyticH<TCoeff>(x));
        if (x <= pass) {
            pb_min = std::min(pb_min, amp);
            pb_max = std::max(pb_max, amp);
        }
        if (x >= stop) {
            sb_max = std::max(sb_max, amp);
        }
    }
    double const dc_err = std::abs(std::abs(AnalyticH<TCoeff>(0.0)) - 1.0);
    double const ripple = 20.0 * std::log10(pb_max / pb_min);
    double const stop_db = -20.0 * std::log10(std::max(sb_max, 1e-30));
    std::cout << std::format("{} M={} pass [{:.6f}] stop {:.2f} dB ripple {:.4f} dB dc {:.2e}\n",
                             name, TCoeff::kM, pass, stop_db, ripple, dc_err);
    Check(dc_err < 1e-6, "analytic DC error", dc_err, 1e-6);
    Check(ripple <= rp, "analytic passband ripple", ripple, rp);
    Check(stop_db >= 100.0, "analytic stopband >= 100 dB", stop_db, 100.0);
    Check(stop_db >= db, "analytic stopband target", stop_db, db);
}

double ToneAmplitude(std::vector<double> const& x, double omega) {
    double c = 0.0;
    double s = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        c += x[i] * std::cos(omega * static_cast<double>(i));
        s += x[i] * std::sin(omega * static_cast<double>(i));
    }
    double const mag = std::hypot(c, s) / static_cast<double>(x.size());
    if (std::abs(std::sin(omega)) < 1e-9) {
        return mag;
    }
    return 2.0 * mag;
}

template <class TCoeff>
void CheckKernel(std::string_view name, double w, double db) {
    using Up = PolyphaseUpsamplerMxIir<float, TCoeff>;
    using Down = PolyphaseDownsamplerMxIir<float, TCoeff>;
    constexpr std::size_t M = TCoeff::kM;
    constexpr int kN = 512;
    constexpr int kSettle = 256;
    double const m = static_cast<double>(M);
    double const df = 2.0 / (m * kN);
    int const max_k = static_cast<int>(m * kN / 2);

    auto up_amp = [&](double f_in, double g_out) {
        Up up;
        up.Reset();
        std::vector<double> out;
        out.reserve(kN * M);
        for (int i = 0; i < kSettle + kN; ++i) {
            float y[M];
            up.Tick(static_cast<float>(std::cos(std::numbers::pi * f_in * m * i)), y);
            if (i >= kSettle) {
                for (std::size_t k = 0; k < M; ++k) out.push_back(y[k]);
            }
        }
        return ToneAmplitude(out, std::numbers::pi * g_out);
    };
    auto down_amp = [&](double f_in) {
        Down down;
        down.Reset();
        std::vector<double> out;
        out.reserve(kN);
        for (int i = 0; i < kSettle + kN; ++i) {
            float x[M];
            for (std::size_t k = 0; k < M; ++k) {
                int const t = i * static_cast<int>(M) + static_cast<int>(k);
                x[k] = static_cast<float>(std::cos(std::numbers::pi * f_in * t));
            }
            float const y = down.Tick(x);
            if (i >= kSettle) out.push_back(y);
        }
        return ToneAmplitude(out, std::numbers::pi * f_in * m);
    };

    double const pass = (1.0 - w) / m;
    double const stop = (1.0 + w) / m;
    int const kp = std::max(1, static_cast<int>(std::floor(pass / df)));
    double const f_pass = 0.5 * kp * df;

    double const amp_up = up_amp(f_pass, f_pass);
    double const amp_dn = down_amp(f_pass);
    Check(std::abs(amp_up - 1.0) < 0.01, "kernel up passband amplitude", std::abs(amp_up - 1.0), 0.01);
    Check(std::abs(amp_dn - 1.0) < 0.01, "kernel down passband amplitude", std::abs(amp_dn - 1.0), 0.01);

    int const ks = static_cast<int>(std::ceil(stop / df));
    double stop_max = 0.0;
    for (int i = 0; i <= 6; ++i) {
        int const k = std::min(max_k, ks + (max_k - ks) * i / 6);
        double const f = k * df;
        stop_max = std::max(stop_max, down_amp(f));
    }
    for (int j = 1; j <= static_cast<int>(M) / 2; ++j) {
        double const center = 2.0 * static_cast<double>(j) / m;
        for (double sgn : {-1.0, 1.0}) {
            double const g = center + sgn * f_pass;
            if (g >= stop && g <= 1.0) {
                stop_max = std::max(stop_max, up_amp(f_pass, g));
            }
        }
    }
    double const stop_db = -20.0 * std::log10(std::max(stop_max, 1e-30));
    Check(stop_db >= 100.0, "kernel stopband/image >= 100 dB", stop_db, 100.0);
    std::cout << std::format("{} kernel pass up={:.6f} dn={:.6f} stop/img={:.2f} dB\n",
                             name, amp_up, amp_dn, stop_db);

    // Whole-buffer Process, Tick equivalence, and Reset reproducibility.
    std::vector<float> low(37);
    for (std::size_t i = 0; i < low.size(); ++i) {
        low[i] = std::sin(0.37f * static_cast<float>(i));
    }
    Up up1;
    up1.Reset();
    auto up_full = up1.Process(low);
    Check(up_full.size() == low.size() * M, "up Process output length",
          static_cast<double>(up_full.size()), static_cast<double>(low.size() * M));
    Up up2;
    up2.Reset();
    std::vector<float> up_ticks;
    up_ticks.reserve(low.size() * M);
    for (float s : low) {
        float y[M];
        up2.Tick(s, y);
        up_ticks.insert(up_ticks.end(), y, y + M);
    }
    bool same = up_full.size() == up_ticks.size();
    for (std::size_t i = 0; same && i < up_full.size(); ++i) {
        same = up_full[i] == up_ticks[i];
    }
    Check(same, "up Process matches Tick", same ? 0.0 : 1.0, 0.0);

    std::vector<float> high(low.size() * M);
    for (std::size_t i = 0; i < high.size(); ++i) {
        high[i] = std::cos(0.21f * static_cast<float>(i));
    }
    Down dn1;
    dn1.Reset();
    auto dn_full = dn1.Process(high);
    Check(dn_full.size() == high.size() / M, "down Process output length",
          static_cast<double>(dn_full.size()), static_cast<double>(high.size() / M));
    Down dn2;
    dn2.Reset();
    std::vector<float> dn_ticks;
    for (std::size_t i = 0; i < high.size(); i += M) {
        dn_ticks.push_back(dn2.Tick(std::span<const float, M>{high.data() + i, M}));
    }
    same = dn_full.size() == dn_ticks.size();
    for (std::size_t i = 0; same && i < dn_full.size(); ++i) {
        same = dn_full[i] == dn_ticks[i];
    }
    Check(same, "down Process matches Tick", same ? 0.0 : 1.0, 0.0);

    std::vector<float> partial(high.begin(), high.begin() + M + 1);
    auto dn_partial = dn1.Process(partial);
    Check(dn_partial.size() == 2, "down Process zero-pads trailing partial block",
          static_cast<double>(dn_partial.size()), 2.0);

    dn1.Reset();
    auto dn_again = dn1.Process(high);
    same = dn_again.size() == dn_full.size();
    for (std::size_t i = 0; same && i < dn_again.size(); ++i) {
        same = dn_again[i] == dn_full[i];
    }
    Check(same, "Reset reproduces whole-buffer output", same ? 0.0 : 1.0, 0.0);
}
} // namespace

int main() {
    CheckAnalyticMask<Chain3x100W30>("Chain3x100W30", 0.30, 0.10, 100.0);
    CheckAnalyticMask<Chain3x100W20>("Chain3x100W20", 0.20, 0.02, 100.0);
    CheckAnalyticMask<Chain3x100W10>("Chain3x100W10", 0.10, 0.005, 100.0);
    CheckAnalyticMask<Chain5x100W20>("Chain5x100W20", 0.20, 0.02, 100.0);
    CheckAnalyticMask<Chain5x100W10>("Chain5x100W10", 0.10, 0.005, 100.0);
    CheckAnalyticMask<Chain7x100W20>("Chain7x100W20", 0.20, 0.02, 100.0);
    CheckAnalyticMask<Chain11x100W20>("Chain11x100W20", 0.20, 0.02, 100.0);

    CheckKernel<Chain3x100W20>("Chain3x100W20", 0.20, 100.0);
    CheckKernel<Chain5x100W20>("Chain5x100W20", 0.20, 100.0);
    CheckKernel<Chain7x100W20>("Chain7x100W20", 0.20, 100.0);

    if (g_failures == 0) {
        std::cout << "all checks passed\n";
    }
    return g_failures;
}
