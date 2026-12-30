#pragma once
#include <cmath>
#include <array>
#if defined(__AVX2__) && (defined(__FMA__) || defined(_MSC_VER))
#include <immintrin.h>
#endif

namespace vocoder_svf::detail {

// Structural TPT LP->BP section in the spirit of
// qwqdsp_filter::SvfTPTBandpass, generalized from an imaginary-axis zero pair to
// an arbitrary complex zero pair so the transformed prototype is a bell.
//
// Analog prototype (one conjugate pole pair, one conjugate zero pair, unit gain):
//   H(s) = (s^2 - 2*Re(z)*s + |z|^2) / (s^2 - 2*Re(p)*s + |p|^2)
//
// In the vocoder all pole/zero pairs lie on Butterworth angles with |unit| = 1:
//   p = r * u,  z = u / r,  r = G^(-1/N)
// so only cos(angle) and r are needed.
class TptLp2BpBell {
public:
    void Init(float w1, float w2) noexcept {
        float const low = std::tan(w1 * 0.5f);
        float const high = std::tan(w2 * 0.5f);
        float const bw = high - low;
        g_ = std::sqrt(low * high);
        float const d = 1.0f + g_ * g_;
        two_over_d_ = 2.0f / d;
        bw_over_d_ = bw / d;
        bw_over_g_ = bw / g_;
        states_ = {};
    }

    // All pole pairs in this band share the radius and warped edges.
    template<int Pairs>
    float Tick(float x, float r, std::array<float, 6> const& damping) noexcept {
        static_assert(Pairs > 0 && Pairs <= 6);
        float const t = r * bw_over_d_;
        float const base = 1.0f + t * t;
        float const h = 1.0f / (r * r);
        float const p = 0.5f * bw_over_g_ * r * (h - 1.0f);
        float const h1 = h + 1.0f;
        float const h1t = h1 * t;

        for (int i = 0; i < Pairs; ++i) {
            // Normalize the determinant by (1 + g^2)^2.
            float const k = damping[i];
            float const kt = k * t;
            float const a1 = two_over_d_ / (base + kt);
            float const a2 = t * a1;
            float const a3 = (1.0f + kt) * a1;
            float const pa1 = p * a1;
            float const m1 = pa1 * (k + h1t);
            float const m2 = pa1 * (h1 + kt * h);

            auto& s = states_[i];
            float const u = s.sb1 + g_ * (x - s.sl1);
            float const v = s.sb2 - g_ * s.sl2;
            s.sb1 = (a1 * u - s.sb1) - a2 * v;
            s.sb2 = (a3 * v - s.sb2) + a2 * u;
            s.sl1 = (s.sl1 + (g_ * a1) * u) - (g_ * a2) * v;
            s.sl2 = (s.sl2 + (g_ * a3) * v) + (g_ * a2) * u;
            x = x + m1 * u + m2 * v;
        }
        return x;
    }

private:
    struct State {
        float sb1;
        float sl1;
        float sb2;
        float sl2;
    };

    std::array<State, 6> states_{};
    float g_{};
    float two_over_d_{};
    float bw_over_d_{};
    float bw_over_g_{};
};

#if defined(__AVX2__) && (defined(__FMA__) || defined(_MSC_VER))
// Lane j processes sample n-j in band j. The first and last partial vectors
// freeze inactive lanes, so the pipeline never crosses a callback boundary.
class BellWavefront {
public:
    static constexpr int kBlock = 64;
    static constexpr int kBands = 24;
    using Radii = std::array<std::array<float, kBands>, kBlock>;

    void Init(int band, float w1, float w2) noexcept {
        float const low = std::tan(w1 * 0.5f);
        float const high = std::tan(w2 * 0.5f);
        float const bw = high - low;
        float const g = std::sqrt(low * high);
        float const d = 1.0f + g * g;
        auto& group = groups_[band / 8];
        int const lane = band % 8;
        group.g[lane] = g;
        group.two_over_d[lane] = 2.0f / d;
        group.bw_over_d[lane] = bw / d;
        group.bw_over_g[lane] = bw / g;
        if (lane == 0) group.states = {};
    }

    template<int Pairs>
    void Process(float* audio, Radii const& radii, int count,
                 std::array<float, 6> const& damping) noexcept {
        static_assert(kBands % 8 == 0);
        for (int first = 0; first < kBands; first += 8) {
            constexpr int kLanes = 8;
            auto& group = groups_[first / 8];
            auto const g = _mm256_loadu_ps(group.g.data());
            auto const two = _mm256_loadu_ps(group.two_over_d.data());
            auto const bw_d = _mm256_loadu_ps(group.bw_over_d.data());
            auto const bw_g = _mm256_loadu_ps(group.bw_over_g.data());
            auto const one = _mm256_set1_ps(1.0f);
            auto const shift = _mm256_setr_epi32(7, 0, 1, 2, 3, 4, 5, 6);
            auto x = _mm256_setzero_ps();
            for (int n = 0; n < count + kLanes - 1; ++n) {
                // Zero marks a missing sample. Valid pole radii are positive.
                alignas(32) float diagonal[8]{};
                for (int j = 0; j < kLanes; ++j) {
                    if (n >= j && n - j < count) diagonal[j] = radii[n - j][first + j];
                }
                auto const raw = _mm256_load_ps(diagonal);
                auto const active = _mm256_cmp_ps(raw, _mm256_setzero_ps(), _CMP_GT_OQ);
                auto const r = _mm256_blendv_ps(one, raw, active);
                x = _mm256_permutevar8x32_ps(x, shift);
                x = _mm256_blend_ps(x, _mm256_set1_ps(n < count ? audio[n] : 0.0f), 1);
                auto const t = _mm256_mul_ps(r, bw_d);
                auto const base = _mm256_fmadd_ps(t, t, one);
                auto const h = _mm256_div_ps(one, _mm256_mul_ps(r, r));
                auto const half_bw = _mm256_mul_ps(_mm256_set1_ps(0.5f), bw_g);
                auto const p = _mm256_mul_ps(_mm256_mul_ps(half_bw, r), _mm256_sub_ps(h, one));
                auto const h1 = _mm256_add_ps(h, one);
                auto const h1t = _mm256_mul_ps(h1, t);
                for (int i = 0; i < Pairs; ++i) {
                    auto const k = _mm256_set1_ps(damping[i]);
                    auto const kt = _mm256_mul_ps(k, t);
                    auto const a1 = _mm256_div_ps(two, _mm256_add_ps(base, kt));
                    auto const a2 = _mm256_mul_ps(t, a1);
                    auto const a3 = _mm256_mul_ps(_mm256_add_ps(one, kt), a1);
                    auto const pa1 = _mm256_mul_ps(p, a1);
                    auto const m1 = _mm256_mul_ps(pa1, _mm256_add_ps(k, h1t));
                    auto const m2 = _mm256_mul_ps(pa1, _mm256_fmadd_ps(kt, h, h1));
                    auto& s = group.states[i];
                    auto const u = _mm256_fmadd_ps(g, _mm256_sub_ps(x, s.sl1), s.sb1);
                    auto const v = _mm256_fnmadd_ps(g, s.sl2, s.sb2);
                    auto const ga2 = _mm256_mul_ps(g, a2);
                    auto const b1 = _mm256_fnmadd_ps(a2, v, _mm256_fmsub_ps(a1, u, s.sb1));
                    auto const b2 = _mm256_fmadd_ps(a2, u, _mm256_fmsub_ps(a3, v, s.sb2));
                    auto const l1 = _mm256_fnmadd_ps(ga2, v, _mm256_fmadd_ps(_mm256_mul_ps(g, a1), u, s.sl1));
                    auto const l2 = _mm256_fmadd_ps(ga2, u, _mm256_fmadd_ps(_mm256_mul_ps(g, a3), v, s.sl2));
                    s.sb1 = _mm256_blendv_ps(s.sb1, b1, active);
                    s.sb2 = _mm256_blendv_ps(s.sb2, b2, active);
                    s.sl1 = _mm256_blendv_ps(s.sl1, l1, active);
                    s.sl2 = _mm256_blendv_ps(s.sl2, l2, active);
                    x = _mm256_fmadd_ps(m2, v, _mm256_fmadd_ps(m1, u, x));
                }
                if (n >= kLanes - 1) {
                    auto const upper = _mm256_extractf128_ps(x, 1);
                    audio[n - kLanes + 1] = _mm_cvtss_f32(_mm_shuffle_ps(upper, upper, 255));
                }
            }
        }
    }

private:
    struct State {
        __m256 sb1;
        __m256 sl1;
        __m256 sb2;
        __m256 sl2;
    };
    struct Group {
        std::array<float, 8> g{};
        std::array<float, 8> two_over_d{};
        std::array<float, 8> bw_over_d{};
        std::array<float, 8> bw_over_g{};
        std::array<State, 6> states{};
    };
    std::array<Group, kBands / 8> groups_{};
};
#endif

} // namespace vocoder_svf::detail
