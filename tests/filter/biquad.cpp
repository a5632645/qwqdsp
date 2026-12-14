// 双二阶（直接型）与格型双二阶在同一组系数下的脉冲响应比对。
#include <qwqdsp/filter/biquad.hpp>
#include <qwqdsp/filter/lattice_biquad.hpp>
#include <qwqdsp/filter/rbj.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <iostream>
#include <string_view>

namespace {
int g_failures = 0;

void Check(bool ok, std::string_view what, double got, double limit) {
    if (!ok) {
        ++g_failures;
        std::cout << std::format("  FAIL {}: got {:.3e}, limit {:.3e}\n", what, got, limit);
    }
}
} // namespace

int main() {
    constexpr size_t kIrLen = 256;
    float ir_biquad[kIrLen]{1.0f};
    float ir_lattice[kIrLen]{1.0f};

    qwqdsp_filter::RBJ design;
    design.Lowpass(0.1f, 10.0f);
    auto coeff = design.ToBiquadCoeff();

    qwqdsp_filter::Biquad biquad;
    qwqdsp_filter::LatticeBiquad lattice;
    biquad.Set(coeff);
    lattice.Set(coeff);

    for (size_t i = 0; i < kIrLen; ++i) {
        ir_biquad[i] = biquad.Tick(ir_biquad[i]);
        ir_lattice[i] = lattice.Tick(ir_lattice[i]);
    }

    float max_diff = 0.0f;
    for (size_t i = 0; i < kIrLen; ++i) {
        max_diff = std::max(max_diff, std::abs(ir_biquad[i] - ir_lattice[i]));
    }
    Check(max_diff < 1e-5f, "格型与直接型的脉冲响应一致", max_diff, 1e-5);

    if (g_failures != 0) {
        std::cout << std::format("{} failure(s)\n", g_failures);
        return 1;
    }
    std::cout << "PASS\n";
    return 0;
}
