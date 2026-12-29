#pragma once
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <span>
#include <type_traits>
#if defined(__SSE2__) || defined(_M_X64)
#include <immintrin.h>
#endif

namespace qwqdsp_filter {

/** State realization for the three-band LR4 minimum-phase equalizer. */
enum class Readout4Mode {
    Matrix,
    Svf
};

namespace detail {
struct ReadoutFrame {
    std::array<double, 4> low;
    std::array<double, 4> high;
    double top;
};

class ReadoutMatrix {
    static constexpr double kK = std::numbers::sqrt2;
    using Row = std::array<double, 8>;
    using Frame = ReadoutFrame;
public:
    void Set(double u, double v, double r) noexcept {
        r2_ = r * r;
        scale_ = 1 + r2_ * r2_;
        half_inverse_upper_ = 0.5 / v;

        // Coefficients of F(s)^2 F(rs)^2 in the scaled monomial basis.
        double d1 = 2 * kK * (1 + r);
        double d2 = 4 * (1 + r) * (1 + r);
        double d3 = d1 * (1 + 3 * r + r2_);
        double d4 = scale_ + 8 * r * (1 + r) * (1 + r);
        double const d[]{1, d1, d2, d3, d4, d3, d2, d1, 1};

        // Eliminate the chain w_i - g_i * w_(i+1) = state_i in both
        // directions. The transposed matrix maps [state, x] to the next state.
        double left[9]{1};
        double right[9]{};
        for (int i = 0; i < 8; ++i)
            left[i + 1] = d[i + 1] + left[i] * (i < 4 ? u : v);
        for (int i = 7; i >= 0; --i)
            right[i] = (d[i + 1] + right[i + 1]) / (i < 4 ? u : v);
        for (int i = 0; i < 8; ++i) {
            double b = 1 / (left[i] + right[i]);
            matrix_[8][i] = 2 * b;
            for (int j = 0; j < 8; ++j)
                matrix_[j][i] = 2 * b * (j < i ? -left[j] : right[j]) - (i == j);
        }
    }

    void Reset() noexcept {
        state_ = {};
    }

    /** Advance once, even when the current gains select the dry signal. */
    Frame Analyze(float x) noexcept {
        Row w;
        Row next;
#if defined(__AVX512F__)
        auto pair = [this](int i) {
            auto a = _mm512_mul_pd(_mm512_set1_pd(state_[i]), _mm512_load_pd(matrix_[i].data()));
            return _mm512_fmadd_pd(_mm512_set1_pd(state_[i + 1]), _mm512_load_pd(matrix_[i + 1].data()), a);
        };
        auto left = _mm512_add_pd(pair(0), pair(2));
        auto right = _mm512_add_pd(pair(4), pair(6));
        auto updated =
            _mm512_fmadd_pd(_mm512_set1_pd(x), _mm512_load_pd(matrix_[8].data()), _mm512_add_pd(left, right));
        auto old = _mm512_load_pd(state_.data());
        auto y = _mm512_mul_pd(_mm512_set1_pd(0.5), _mm512_add_pd(updated, old));
        _mm512_storeu_pd(w.data(), y);
        _mm512_storeu_pd(next.data(), updated);
#else
        for (int i = 0; i < 8; ++i) {
            double left = matrix_[0][i] * state_[0] + matrix_[1][i] * state_[1];
            left += matrix_[2][i] * state_[2] + matrix_[3][i] * state_[3];
            double right = matrix_[4][i] * state_[4] + matrix_[5][i] * state_[5];
            right += matrix_[6][i] * state_[6] + matrix_[7][i] * state_[7];
            next[i] = (left + right) + matrix_[8][i] * x;
        }
        for (int i = 0; i < 8; ++i)
            w[i] = 0.5 * (state_[i] + next[i]);
#endif
        // Recover the last monomial from the last integrator's increment.
        double w8 = (next[7] - state_[7]) * half_inverse_upper_;
        state_ = next;
        return {
            {w[0], w[1], w[2], w[3]},
            {w[4], w[5], w[6], w[7]},
            w8
        };
    }
private:
    alignas(64) Row state_{};
    alignas(64) std::array<Row, 9> matrix_{};
    double half_inverse_upper_{};
public:
    double r2_{};
    double scale_{};
};

class ReadoutSvf {
    static constexpr double kK = std::numbers::sqrt2;
    using Frame = ReadoutFrame;
public:
    void Set(double u, double v, double r) noexcept {
        r_ = r;
        r2_ = r * r;
        scale_ = 1 + r2_ * r2_;
        low_.Set(u);
        high_.Set(v);
    }

    void Reset() noexcept {
        state_ = {};
    }

    Frame Analyze(float x) noexcept {
        auto z = Pair(x, high_, state_[0], state_[1]);
        auto w = Pair(z[0], low_, state_[2], state_[3]);
        // z[j] = (rs)^j F(s)^2 / D. Remove the lower powers in ascending order.
        double a = 2 * kK * r_;
        double b = 4 * r2_;
        double c = a * r2_;
        double d = r2_ * r2_;
        double w5 = z[1] - r_ * (w[1] + 2 * kK * (w[2] + w[4]) + 4 * w[3]);
        double w6 = z[2] - r2_ * (w[2] + 2 * kK * w[3] + 4 * w[4]) - a * w5;
        double w7 = z[3] - r_ * r2_ * w[3] - c * w[4] - b * w5 - a * w6;
        double w8 = z[4] - d * w[4] - c * w5 - b * w6 - a * w7;
        return {
            {w[0], w[1], w[2], w[3]},
            {w[4], w5,   w6,   w7  },
            w8
        };
    }
private:
    struct State {
        double bp;
        double lp;
    };
    struct Section {
        double a1;
        double a2;
        double a3;

        void Set(double g) noexcept {
            a1 = 1 / (1 + g * (g + kK));
            a2 = g * a1;
            a3 = g * a2;
        }

        std::array<double, 3> Tick(double x, State& state) const noexcept {
            double diff = x - state.lp;
            double bp = a1 * state.bp + a2 * diff;
            double lp = state.lp + a2 * state.bp + a3 * diff;
            state.bp = 2 * bp - state.bp;
            state.lp = 2 * lp - state.lp;
            return {lp, bp, x - lp - kK * bp};
        }
    };

    // Return the five numerator powers over two identical Butterworth sections.
    static std::array<double, 5> Pair(double x, Section const& section, State& first, State& second) noexcept {
        auto a = section.Tick(x, first);
        auto b = section.Tick(a[0], second);
        double third = a[1] - b[1] - kK * b[2];
        return {b[0], b[1], b[2], third, a[2] - b[2] - kK * third};
    }

    Section low_{};
    Section high_{};
    std::array<State, 4> state_{};
    double r_{};
public:
    double r2_{};
    double scale_{};
};
} // namespace detail

/**
 * Three-band minimum-phase EQ matching the magnitude of a symmetric LR4
 * crossover with positive, linear low/mid/high gains. Only the input drives
 * the eight states. Matrix favors SIMD throughput, Svf uses less storage.
 * Use one instance per channel with fixed cutoffs. Call SetCutoff first.
 */
template <Readout4Mode Mode = Readout4Mode::Matrix>
class Readout4 {
    using Four = std::array<double, 4>;
    static std::array<double, 2> Roots(double x, double y) noexcept {
#if defined(__SSE2__) || defined(_M_X64)
        std::array<double, 2> result;
        _mm_storeu_pd(result.data(), _mm_sqrt_pd(_mm_setr_pd(x, y)));
        return result;
#else
        return {std::sqrt(x), std::sqrt(y)};
#endif
    }
public:
    using Bands = std::array<float, 3>;
    /** Nine normalized monomial outputs in ascending degree. */
    using Frame = detail::ReadoutFrame;
    /** Gain-dependent readout coefficients returned by Prepare. */
    struct Mix {
        Four low;
        Four high;
        double top;
        bool flat;
    };

    /**
     * Prepare the state transition without clearing history. Reset after changing cutoffs.
     * @pre 0 < low_hz <= high_hz < fs / 2, in Hz.
     */
    void SetCutoff(float low_hz, float high_hz, float fs) noexcept {
        double u = std::tan(std::numbers::pi * low_hz / fs);
        double v = std::tan(std::numbers::pi * high_hz / fs);
        double r = u / v;
        engine_.Set(u, v, r);
    }

    /** Clear the analysis history while retaining the coefficients. */
    void Reset() noexcept {
        engine_.Reset();
    }

    /** Advance exactly once per input sample, including during bypass. */
    Frame Analyze(float x) noexcept {
        return engine_.Analyze(x);
    }

    /** Return the three symmetric LR4 bands of an existing analysis frame. */
    Bands Detect(Frame const& frame) const noexcept {
        return {float(frame.low[0]), float(engine_.scale_ * frame.high[0]), float(frame.top)};
    }

    /** Prepare positive linear gains. Reuse only with the same crossover ratio. */
    Mix Prepare(Bands gain) const noexcept {
        if (gain[0] == gain[1] && gain[1] == gain[2])
            return {{}, {}, gain[0], true};
        auto [a, h] = Roots(gain[0], gain[2]);
        double ae = a * (engine_.r2_ * h);
        double mid = engine_.scale_ * gain[1];
        auto [u, v] = Roots(ae, mid + 2 * ae);
        double c = 2 * u + v;
        double ac = a * c;
        double hc = h * c;
        auto [b, d] = Roots(2 * ac, 2 * hc);
        // The central coefficient reduces to mid + 8*c*u by (c - 2*u)^2.
        double side = 2 * (c + u);
        double cross = 8 * c * u;
        return {
            {gain[0],     2 * a * b, 4 * ac, b * side },
            {mid + cross, d * side,  4 * hc, 2 * h * d},
            gain[2], false
        };
    }

    /** Combine a frame with its original sample without advancing the state. */
    static float Synthesize(float x, Frame const& frame, Mix const& mix) noexcept {
        if (mix.flat)
            return float(mix.top * x);
        // Match the grouping and intermediate products in the four-lane render.
        Four products;
        for (int i = 0; i < 4; ++i) {
            double low = frame.low[i] * mix.low[i];
            double high = frame.high[i] * mix.high[i];
            products[i] = low + high;
        }
        double top = mix.top * frame.top;
        return float(top + ((products[0] + products[1]) + (products[2] + products[3])));
    }

    /** Advance one sample with a prepared mix. */
    float Apply(float x, Mix const& mix) noexcept {
        return Synthesize(x, Analyze(x), mix);
    }

    /** Advance one sample with positive linear low, mid and high gains. */
    float Tick(float x, Bands gain) noexcept {
        return Apply(x, Prepare(gain));
    }

    /** Apply one gain triple per sample. Both spans must have the same length. */
    void ApplyBatch(std::span<float> samples, std::span<Bands const> gains) noexcept {
        assert(gains.size() == samples.size());
        std::size_t i = 0;
        for (; i + 4 <= samples.size(); i += 4) {
            Frame frames[4]{Analyze(samples[i]), Analyze(samples[i + 1]), Analyze(samples[i + 2]),
                            Analyze(samples[i + 3])};
            Render(samples.data() + i, frames, gains.data() + i);
        }
        for (; i < samples.size(); ++i)
            samples[i] = Tick(samples[i], gains[i]);
    }

    /** Feed the symmetric LR4 bands to controller.Tick and apply its gains. */
    template <class Controller>
    float TickControlled(float x, Controller& controller) {
        auto frame = Analyze(x);
        return Synthesize(x, frame, Prepare(controller.Tick(Detect(frame))));
    }

    /** The controller receives detector samples in order and returns linear gains. */
    template <class Controller>
    void ProcessBlock(std::span<float> samples, Controller& controller) {
        std::size_t i = 0;
        for (; i + 4 <= samples.size(); i += 4) {
            Frame frames[4]{Analyze(samples[i]), Analyze(samples[i + 1]), Analyze(samples[i + 2]),
                            Analyze(samples[i + 3])};
            Bands gains[4];
            for (int j = 0; j < 4; ++j)
                gains[j] = controller.Tick(Detect(frames[j]));
            Render(samples.data() + i, frames, gains);
        }
        for (; i < samples.size(); ++i) {
            samples[i] = TickControlled(samples[i], controller);
        }
    }
private:
#if defined(__AVX__)
    // Keep state updates in time order, then vectorize four independent readouts.
    template <bool High>
    static void Transpose(Frame const* frames, __m256d* columns) noexcept {
        auto load = [frames](int i) { return _mm256_loadu_pd((High ? frames[i].high : frames[i].low).data()); };
        auto a = load(0);
        auto b = load(1);
        auto c = load(2);
        auto d = load(3);
        auto ab0 = _mm256_unpacklo_pd(a, b);
        auto ab1 = _mm256_unpackhi_pd(a, b);
        auto cd0 = _mm256_unpacklo_pd(c, d);
        auto cd1 = _mm256_unpackhi_pd(c, d);
        columns[0] = _mm256_permute2f128_pd(ab0, cd0, 0x20);
        columns[1] = _mm256_permute2f128_pd(ab1, cd1, 0x20);
        columns[2] = _mm256_permute2f128_pd(ab0, cd0, 0x31);
        columns[3] = _mm256_permute2f128_pd(ab1, cd1, 0x31);
    }

    void Render(float* samples, Frame const* frames, Bands const* gains) const noexcept {
        auto load = [gains](int k) {
            return _mm256_cvtps_pd(_mm_setr_ps(gains[0][k], gains[1][k], gains[2][k], gains[3][k]));
        };
        auto l = load(0);
        auto m = load(1);
        auto h = load(2);
        auto flat = _mm256_and_pd(_mm256_cmp_pd(l, m, _CMP_EQ_OQ), _mm256_cmp_pd(l, h, _CMP_EQ_OQ));
        auto dry = _mm256_mul_pd(l, _mm256_cvtps_pd(_mm_loadu_ps(samples)));
        if (_mm256_movemask_pd(flat) == 15) {
            _mm_storeu_ps(samples, _mm256_cvtpd_ps(dry));
            return;
        }
        auto a = _mm256_sqrt_pd(l);
        auto z = _mm256_sqrt_pd(h);
        auto ae = _mm256_mul_pd(a, _mm256_mul_pd(_mm256_set1_pd(engine_.r2_), z));
        auto mid = _mm256_mul_pd(_mm256_set1_pd(engine_.scale_), m);
        auto u = _mm256_sqrt_pd(ae);
        auto v = _mm256_sqrt_pd(_mm256_add_pd(mid, _mm256_add_pd(ae, ae)));
        auto c = _mm256_add_pd(_mm256_add_pd(u, u), v);
        auto ac = _mm256_mul_pd(a, c);
        auto hc = _mm256_mul_pd(z, c);
        auto b = _mm256_sqrt_pd(_mm256_add_pd(ac, ac));
        auto d = _mm256_sqrt_pd(_mm256_add_pd(hc, hc));
        auto side = _mm256_mul_pd(_mm256_set1_pd(2), _mm256_add_pd(c, u));
        auto center = _mm256_add_pd(mid, _mm256_mul_pd(_mm256_mul_pd(_mm256_set1_pd(8), c), u));
        __m256d low[4];
        __m256d high[4];
        Transpose<false>(frames, low);
        Transpose<true>(frames, high);
        auto top = _mm256_setr_pd(frames[0].top, frames[1].top, frames[2].top, frames[3].top);
        auto dot = [](__m256d x, __m256d y, __m256d p, __m256d q) {
            return _mm256_add_pd(_mm256_mul_pd(x, p), _mm256_mul_pd(y, q));
        };
        auto y0 = dot(low[0], high[0], l, center);
        auto y1 = dot(low[1], high[1], _mm256_mul_pd(_mm256_add_pd(a, a), b), _mm256_mul_pd(d, side));
        auto y2 = dot(low[2], high[2], _mm256_mul_pd(_mm256_set1_pd(4), ac), _mm256_mul_pd(_mm256_set1_pd(4), hc));
        auto y3 = dot(low[3], high[3], _mm256_mul_pd(b, side), _mm256_mul_pd(_mm256_add_pd(z, z), d));
        auto y = _mm256_add_pd(_mm256_mul_pd(h, top), _mm256_add_pd(_mm256_add_pd(y0, y1), _mm256_add_pd(y2, y3)));
        _mm_storeu_ps(samples, _mm256_cvtpd_ps(_mm256_blendv_pd(y, dry, flat)));
    }
#else
    void Render(float* samples, Frame const* frames, Bands const* gains) const noexcept {
        for (int i = 0; i < 4; ++i)
            samples[i] = Synthesize(samples[i], frames[i], Prepare(gains[i]));
    }
#endif

    std::conditional_t<Mode == Readout4Mode::Matrix, detail::ReadoutMatrix, detail::ReadoutSvf> engine_;
};

} // namespace qwqdsp_filter
