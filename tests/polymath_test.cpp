#include <qwqdsp/polymath.hpp>
#include <cstdio>
#include <limits>

namespace {
using namespace qwqdsp::polymath;

template<auto kShape>
bool Check(const char* name, float limit, double max_error) {
    static_assert(kShape(0.0f) == 0.0f);
    constexpr float kTolerance = 6 * std::numeric_limits<float>::epsilon();
    constexpr float kStep = 0x1p-14f;
    if (std::abs(kShape(kStep) / kStep - 1.0f) > kTolerance) return false;
    float const plateau = kShape(limit);
    if (std::abs(plateau - 1.0f) > kTolerance ||
        std::abs(kShape(std::numeric_limits<float>::max()) - plateau) > kTolerance) return false;

    float previous = 0.0f;
    double peak = 0;
    for (int i = 0; i <= 16 * 16384; ++i) {
        float x = i * kStep;
        float y = kShape(x);
        if (!std::isfinite(y) || kShape(-x) != -y || y < previous - kTolerance ||
            y > 1.0f + kTolerance || (x >= limit && std::abs(y - plateau) > kTolerance)) {
            std::printf("%s failed at x=%g, y=%g\n", name, x, y);
            return false;
        }
        previous = y;
        peak = std::max(peak, std::abs(y - std::tanh(double(x))));
    }
    std::printf("%s peak absolute error vs tanh = %.8g\n", name, peak);
    return peak <= max_error;
}
}

int main() {
    if (!Check<TanhFast>("TanhFast", 3.0f, 0.02353)) return 1;
    if (!Check<Tanh>("Tanh", 5.08335828f, 0.000211)) return 2;
    if (!Check<PolySaturate>("PolySaturate", 2.1875f, 0.06863)) return 3;
}
