#include <qwqdsp/filter/linkwitz_riley.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <numbers>
#include <vector>

namespace {
using Complex = std::complex<double>;
using ThreeWay = qwqdsp_filter::LinkwitzRiley4ThreeWay;
using Bands = std::array<float, 3>;

std::pair<Complex, Complex> ReferenceLR4(double r) {
    Complex const d{1 - r*r, std::numbers::sqrt2 * r};
    Complex const low = 1.0 / (d*d);
    return {low, (r*r*r*r) * low};
}

bool CheckThreeWay(ThreeWay::Mode mode) {
    constexpr double kPi = std::numbers::pi;
    double worst = 0;
    double sum_error = 0;
    double phase_error = 0;
    ThreeWay filter;
    std::vector<Bands> impulse(32768);
    for (auto [f1, f2, fs] : {Bands{88.3f, 2500, 48000}, Bands{250, 2500, 44100},
                              Bands{1000, 1100, 48000}, Bands{1000, 1000, 48000},
                              Bands{80, 16000, 48000}, Bands{16000, 23000, 48000},
                              Bands{500, 8000, 96000}}) {
        filter.SetCutoff(f1, f2, fs);
        filter.Tick(1, mode);
        filter.Reset();
        if (filter.Tick(0, mode) != Bands{}) return false;
        for (size_t i = 0; i < impulse.size(); ++i) {
            impulse[i] = filter.Tick(i == 0 ? 1.f : 0.f, mode);
        }
        double const g1 = std::tan(kPi * f1 / fs);
        double const g2 = std::tan(kPi * f2 / fs);
        for (double w : {0., 2*std::atan(g1), 2*std::atan(g2), 2*std::atan(std::sqrt(g1*g2)),
                         2*std::atan(g1/2), 2*std::atan(2*g2), kPi/2, kPi}) {
            auto const [l1, h1] = ReferenceLR4(std::tan(w/2) / g1);
            auto const [l2, h2] = ReferenceLR4(std::tan(w/2) / g2);
            Complex const cross = mode == ThreeWay::Mode::Symmetric ? l1*h2 : 0.;
            std::array<Complex, 3> const ref{l1*(l2+h2)-cross, h1*l2+cross, h1*h2};
            std::array<Complex, 3> y{};
            Complex const step = std::polar(1., -w);
            Complex phase = 1;
            for (auto const& bands : impulse) {
                for (int j = 0; j < 3; ++j) y[j] += double(bands[j]) * phase;
                phase *= step;
            }
            for (int j = 0; j < 3; ++j) {
                double const error = std::abs(y[j] - ref[j]);
                if (!std::isfinite(error)) return false;
                worst = std::max(worst, error);
            }
            Complex const ap = (l1+h1)*(l2+h2);
            sum_error = std::max(sum_error, std::abs(y[0]+y[1]+y[2]-ap));
            Complex const eq = 0.25*y[0] + 4.*y[1] + 0.5*y[2];
            phase_error = std::max(phase_error, std::abs(std::arg(eq / ap)));
        }
    }
    std::printf("LR4 three-way %s  branch %.3g  sum %.3g  phase %.3g rad\n",
                mode == ThreeWay::Mode::Traditional ? "traditional" : "symmetric",
                worst, sum_error, phase_error);
    return worst < 1e-4 && sum_error < 1e-4 && phase_error < 2e-4;
}

bool CheckModeSwitch() {
    ThreeWay traditional;
    ThreeWay symmetric;
    ThreeWay switching;
    for (auto* filter : {&traditional, &symmetric, &switching}) {
        filter->SetCutoff(1000, 1100, 48000);
    }
    for (int i = 0; i < 512; ++i) {
        float const x = i == 0 ? 1.f : 0.f;
        auto const a = traditional.Tick(x);
        auto const b = symmetric.Tick(x, ThreeWay::Mode::Symmetric);
        auto const mode = i%2 ? ThreeWay::Mode::Symmetric : ThreeWay::Mode::Traditional;
        if (switching.Tick(x, mode) != (i%2 ? b : a)) return false;
    }
    return true;
}

template<std::size_t N>
bool CheckTree() {
    using Tree = qwqdsp_filter::LinkwitzRiley4Tree<N>;
    constexpr float kRate = 48000;
    constexpr double kPi = std::numbers::pi;
    Tree tree;
    typename Tree::Cutoffs cuts{};
    std::vector<typename Tree::Bands> impulse(16384);
    double worst = 0;
    double sum_error = 0;
    double phase_error = 0;
    for (int layout = 0; layout < 3; ++layout) {
        for (std::size_t i = 0; i < cuts.size(); ++i) {
            if (layout == 0)
                cuts[i] = float(100 * std::pow(100., double(i) / std::max<std::size_t>(1, N - 2)));
            else
                cuts[i] = layout == 1 ? 1000.f + float(i) : 1000.f;
        }
        tree.SetCutoff(cuts, kRate);
        tree.Tick(1);
        tree.Reset();
        if (tree.Tick(0) != typename Tree::Bands{}) return false;
        for (std::size_t i = 0; i < impulse.size(); ++i)
            impulse[i] = tree.Tick(i == 0 ? 1.f : 0.f);

        std::vector<double> frequencies{0, 50, 700, 3000, 16000, kRate/2};
        frequencies.insert(frequencies.end(), cuts.begin(), cuts.end());
        for (double f : frequencies) {
            double const w = 2*kPi*f/kRate;
            Complex const step = std::polar(1., -w);
            Complex phase = 1;
            std::array<Complex, N> y{};
            for (auto const& bands : impulse) {
                for (std::size_t j = 0; j < N; ++j) y[j] += double(bands[j])*phase;
                phase *= step;
            }

            // Each leaf has the full allpass phase and only its path's magnitude factors.
            Complex ap = 1;
            std::array<double, N - 1> low{};
            for (std::size_t i = 0; i < cuts.size(); ++i) {
                double const r = std::tan(w/2) / std::tan(kPi*cuts[i]/kRate);
                auto const [l, h] = ReferenceLR4(r);
                ap *= l+h;
                low[i] = 1 / (1 + r*r*r*r);
            }
            Complex sum{};
            Complex eq{};
            for (std::size_t j = 0; j < N; ++j) {
                std::size_t first = 0;
                std::size_t last = N;
                double gain = 1;
                while (last - first > 1) {
                    auto const mid = (first + last) / 2;
                    if (j < mid) {
                        gain *= low[mid-1];
                        last = mid;
                    } else {
                        gain *= 1 - low[mid-1];
                        first = mid;
                    }
                }
                double const err = std::abs(y[j] - gain*ap);
                if (!std::isfinite(err)) return false;
                worst = std::max(worst, err);
                sum += y[j];
                eq += (j%2 ? 2. : 0.5)*y[j];
            }
            sum_error = std::max(sum_error, std::abs(sum-ap));
            phase_error = std::max(phase_error, std::abs(std::arg(eq/ap)));
        }
    }
    std::printf("LR4 tree %zu bands  branch %.3g  sum %.3g  phase %.3g rad\n",
                N, worst, sum_error, phase_error);
    return worst < 1e-4 && sum_error < 1e-4 && phase_error < 2e-4;
}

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
            filter.Tick(1);
            filter.Reset();
            if (filter.Tick(0) != std::pair{0.f, 0.f}) return false;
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
            if (!std::isfinite(std::abs(low)) || !std::isfinite(std::abs(high))) return false;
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

} // namespace

int main() {
    using namespace qwqdsp_filter;
    bool ok = Check<1, LinkwitzRiley2>("Cytomic");
    ok &= Check<2, LinkwitzRiley4>("Cytomic");
    ok &= Check<3, LinkwitzRiley6>("Cytomic");
    ok &= Check<4, LinkwitzRiley8>("Cytomic");
    ok &= CheckThreeWay(ThreeWay::Mode::Traditional);
    ok &= CheckThreeWay(ThreeWay::Mode::Symmetric);
    ok &= CheckModeSwitch();
    ok &= CheckTree<2>();
    ok &= CheckTree<3>();
    ok &= CheckTree<4>();
    ok &= CheckTree<5>();
    ok &= CheckTree<8>();
    ok &= CheckTree<16>();
    return ok ? 0 : 1;
}
