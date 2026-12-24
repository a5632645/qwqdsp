#pragma once
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <numbers>

namespace qwqdsp_oscillator {

/// Linear interpolation between the segment endpoints.
struct LinearInterpolation {
    static constexpr std::size_t kTerms = 2;
    static constexpr std::size_t kPrefix = 0;

    template<class T>
    static constexpr auto Coefficients(const T* y) noexcept {
        return std::array{y[0], y[1] - y[0]};
    }
};

/// Three-point forward Lagrange interpolation.
struct QuadraticInterpolation {
    static constexpr std::size_t kTerms = 3;
    static constexpr std::size_t kPrefix = 0;

    template<class T>
    static constexpr auto Coefficients(const T* y) noexcept {
        T const right = y[1] - y[0];
        T const quadratic = ((y[2] - y[0]) - 2 * right) * T(0.5);
        return std::array{y[0], right - quadratic, quadratic};
    }
};

/// Four-point Lagrange interpolation on nodes -1, 0, 1, 2.
struct CubicInterpolation {
    static constexpr std::size_t kTerms = 4;
    static constexpr std::size_t kPrefix = 1;

    template<class T>
    static constexpr auto Coefficients(const T* y) noexcept {
        T const right = y[2] - y[1];
        T const second = (y[3] - y[1]) - 2 * right;
        T const curvature = (right + (y[0] - y[1])) * T(0.5);
        T const cubic = (second - 2 * curvature) * (T(1) / 6);
        return std::array{y[1], right - curvature - cubic, curvature, cubic};
    }
};

/// One turn spans the full uint32_t range. The upper kTableBits select a segment.
/// @tparam Interpolator Coefficients reads kTerms samples starting kPrefix nodes
/// before the segment and returns coefficients in ascending powers of t.
/// @tparam kPrecompute Store polynomial coefficients per segment instead of samples.
template<class T, std::size_t kTableBits = 10,
         class Interpolator = QuadraticInterpolation, bool kPrecompute = false>
class TableSine {
    static_assert(kTableBits >= 2 && kTableBits < 32);
    static constexpr auto kTerms = Interpolator::kTerms;
    static constexpr auto kPrefix = Interpolator::kPrefix;
    static_assert(kPrefix < kTerms);

public:
    static constexpr uint32_t kTableSize = 1u << kTableBits;
    static constexpr uint32_t kFracLen = 32 - kTableBits;
    static constexpr uint64_t kScale = 1ULL << 32;
    static constexpr uint32_t kQuadPhase = kScale / 4;
    static constexpr uint32_t kShift = kFracLen;
    static constexpr T kFracFactor = T(1) / (1u << kShift);

private:
    static double Sample(uint32_t i) noexcept {
        return std::sin((i & (kTableSize - 1)) * (2 * std::numbers::pi / kTableSize));
    }

    static auto MakeTable() {
        if constexpr (kPrecompute) {
            std::array<std::array<T, kTerms>, kTableSize> table{};
            for (uint32_t i = 0; i < kTableSize; ++i) {
                std::array<double, kTerms> window{};
                for (uint32_t j = 0; j < kTerms; ++j)
                    window[j] = Sample(i + j - static_cast<uint32_t>(kPrefix));
                auto row = Interpolator::Coefficients(window.data());
                for (std::size_t j = 0; j < kTerms; ++j)
                    table[i][j] = static_cast<T>(row[j]);
            }
            return table;
        } else {
            std::array<T, kTableSize + kTerms - 1> table{};
            for (uint32_t i = 0; i < table.size(); ++i)
                table[i] = static_cast<T>(Sample(i - static_cast<uint32_t>(kPrefix)));
            return table;
        }
    }

public:
    inline static const auto kSineTable = MakeTable();

    static T Sine(uint32_t phase) noexcept {
        uint32_t const i = phase >> kShift;
        T const t = static_cast<T>(phase & ((1u << kShift) - 1)) * kFracFactor;
        auto const row = [i] {
            if constexpr (kPrecompute)
                return kSineTable[i];
            else
                return Interpolator::Coefficients(kSineTable.data() + i);
        }();
        T result = row[kTerms - 1];
        for (std::size_t j = kTerms - 1; j > 0; --j)
            result = row[j - 1] + t * result;
        return result;
    }

    static T Cosine(uint32_t phase) noexcept {
        return Sine(phase + kQuadPhase);
    }

    static std::complex<T> GetCpx(uint32_t phase) noexcept {
        return {Cosine(phase), Sine(phase)};
    }

    static constexpr uint32_t FloatPhase2Phase(T cycles) noexcept {
        return static_cast<uint32_t>(static_cast<int64_t>(cycles * kScale));
    }

    static constexpr uint32_t Omega2PhaseInc(T omega) noexcept {
        return FloatPhase2Phase(omega / (2 * std::numbers::pi_v<T>));
    }

    static constexpr uint32_t FreqPhaseInc(T f, T fs) noexcept {
        return FloatPhase2Phase(f / fs);
    }
};

} // namespace qwqdsp_oscillator
