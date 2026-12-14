// 均匀分块卷积：单位脉冲输入必须还原出 IR 本身。
#include "qwqdsp/fx/uniform_convolution.hpp"

#include <algorithm>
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
} // namespace

int main() {
    constexpr size_t kBlockSize = 256;
    constexpr size_t kIrLen = 513;
    constexpr size_t kBufferLen = 4096;

    float sin[kIrLen];
    for (size_t i = 0; i < kIrLen; ++i) {
        sin[i] = std::sin(std::numbers::pi_v<float> * 2 * i / 513.0f);
    }

    qwqdsp_fx::UniformConvolution conv;
    conv.Init(kBlockSize);
    conv.SetIR(sin);

    float test[kBufferLen]{};
    test[0] = 1.0f;
    test[1024] = 1.0f;
    conv.Process(test);

    // 卷积输出应与输入对齐（无额外延迟），脉冲处直接还原 IR。
    double max_err_first = 0.0;
    double max_err_second = 0.0;
    for (size_t i = 0; i < kIrLen; ++i) {
        max_err_first = std::max(max_err_first, std::abs(static_cast<double>(test[i]) - sin[i]));
        max_err_second = std::max(max_err_second, std::abs(static_cast<double>(test[1024 + i]) - sin[i]));
    }
    Check(max_err_first < 1e-5, "脉冲在 0 处还原 IR", max_err_first, 1e-5);
    Check(max_err_second < 1e-5, "脉冲在 1024 处还原 IR", max_err_second, 1e-5);

    if (g_failures != 0) {
        std::cout << std::format("{} failure(s)\n", g_failures);
        return 1;
    }
    std::cout << "PASS\n";
    return 0;
}
