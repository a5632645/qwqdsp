#include <qwqdsp/oscillator/table_sine.hpp>
#include <qwqdsp/oscillator/table_sine_v2.hpp>
#include <qwqdsp/oscillator/table_sine_v3.hpp>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <type_traits>

using namespace qwqdsp_oscillator;
using Legacy = TableSineV3<float>;
static_assert(std::is_same_v<TableSineV2<double>, TableSine<double, 12, LinearInterpolation>>);
static_assert(std::is_same_v<Legacy, TableSine<float, 12>>);
static_assert(Legacy::FreqPhaseInc(-12000, 48000) == 0xc0000000u);
static_assert(Legacy::FloatPhase2Phase(1) == 0);
static_assert(Legacy::Omega2PhaseInc(std::numbers::pi_v<float>) == 0x80000000u);

template<class T, int kBits, class Interpolator, bool kPrecompute>
bool Check(double tolerance) {
    using Table = TableSine<T, kBits, Interpolator, kPrecompute>;
    double peak = 0;
    auto sample = [&](uint32_t phase) {
        auto value = Table::GetCpx(phase);
        double angle = phase * (2 * std::numbers::pi / Table::kScale);
        double error = std::max(std::abs(value.imag() - std::sin(angle)),
                                std::abs(value.real() - std::cos(angle)));
        if (!std::isfinite(error)) return false;
        peak = std::max(peak, error);
        return true;
    };
    for (uint32_t i = 0; i < (1u << 18); ++i) {
        uint32_t phase = i << 14;
        if (!sample(phase) || !sample(phase - 1)) return false;
    }
    std::printf("%zu-bit, %u segments, order %d, precomputed %d, %zu bytes, peak %.4g\n",
                sizeof(T) * 8, Table::kTableSize, int(Interpolator::kTerms) - 1, kPrecompute,
                sizeof(Table::kSineTable), peak);
    return peak < tolerance;
}

template<class T, int kBits, class Interpolator>
bool Compare(double tolerance) {
    return Check<T, kBits, Interpolator, false>(tolerance) && Check<T, kBits, Interpolator, true>(tolerance);
}

int main() {
    if (!Compare<double, 8, LinearInterpolation>(7.54e-5)) return 1;
    if (!Compare<double, 8, QuadraticInterpolation>(9.5e-7)) return 2;
    if (!Compare<double, 8, CubicInterpolation>(8.6e-9)) return 3;
    if (!Compare<float, 12, LinearInterpolation>(4e-7)) return 4;
    if (!Compare<float, 9, QuadraticInterpolation>(2e-7)) return 5;
    if (!Compare<float, 8, CubicInterpolation>(1e-7)) return 6;
}
