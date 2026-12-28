#include <qwqdsp/filter/linkwitz_riley.hpp>
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <numbers>

namespace {
using Complex = std::complex<double>;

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
    return ok ? 0 : 1;
}
