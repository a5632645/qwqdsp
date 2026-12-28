#pragma once
#include <qwqdsp/filter/linkwitz_riley.hpp>
#include <array>
#include <cmath>
#include <numbers>
#include <tuple>

namespace three {
using namespace qwqdsp_filter;
using Svf = CytomicSvf<2>;
using Bands = std::array<float, 3>;
template<int N>
using LR = std::tuple_element_t<N-1, std::tuple<LinkwitzRiley2, LinkwitzRiley4, LinkwitzRiley6, LinkwitzRiley8>>;

constexpr double kA = 1.8477590650225735;
constexpr double kB = 0.7653668647301796;
constexpr double kRoot = std::numbers::sqrt2;
template<int N>
constexpr double Damping(int i) {
    if constexpr (N == 1) return 2;
    if constexpr (N == 2) return kRoot;
    if constexpr (N == 3) return i == 0 ? 2 : 1;
    return i % 2 ? kB : kA;
}

template<int N>
struct Direct {
    Svf stages_[N];
    Svf::ModeCoeffs coeffs_[N];
    LR<N> upper_;
    float lp_[N];
    float bp_[N];
    float scale_;

    void Set(float f1, float f2, float fs) {
        double g = std::tan(std::numbers::pi*f1/fs);
        double r = g/std::tan(std::numbers::pi*f2/fs);
        upper_.SetCutoff(f2,fs);
        std::array<double, 2*N+1> p{1};
        // Build D(-r*s)^2 by multiplying the reflected section denominators.
        for (int i = 0; i < N; ++i) {
            double k = Damping<N>(i);
            coeffs_[i] = detail::LinkwitzRileySection(float(g),float(k));
            for (int j = 2*i; j >= 0; --j) {
                p[j+2] += r*r*p[j];
                p[j+1] -= k*r*p[j];
            }
        }
        scale_ = float(std::pow(r,2*N));
        p[2*N] = 0;
        // Divide from the last section back to the first. Each remainder
        // supplies the LP and BP weights for that section.
        for (int i = N-1; i >= 0; --i) {
            std::array<double, 2*N+1> q{};
            for (int j = 2*i+1; j >= 2; --j) {
                q[j-2] = p[j];
                p[j-1] -= Damping<N>(i)*p[j];
                p[j-2] -= p[j];
            }
            lp_[i] = float(p[0]);
            bp_[i] = float(p[1]);
            p = q;
        }
    }

    Bands Tick(float x) {
        std::array<Bands,N> m;
        float l = x;
        float base = 0;
        for (int i = 0; i < N; ++i) {
            m[i] = stages_[i].TickModes(l,coeffs_[i]);
            l = m[i][2];
            base += lp_[i]*l + bp_[i]*m[i][1];
        }
        float h;
        if constexpr (N == 1) h = -m[0][0];
        if constexpr (N == 2) h = x - float(2*kRoot)*m[0][1] - l;
        if constexpr (N == 3) h = 4*m[0][1] - x + 2*(m[1][2]-m[1][1]) - l;
        if constexpr (N == 4) h = x + float(2*(kA+kB))*(float(kB)*m[1][0]-m[0][1]) - l;
        auto [mid, high] = upper_.Tick(h);
        return {base + scale_*((N%2 ? -h : h)-(mid+high)), mid, high};
    }
};

template<int N>
struct Explicit {
    LR<N> lower_;
    LR<N> upper_;
    CytomicSvf<1> one_;
    CytomicSvf<1>::Coeffs pole_;
    Svf pair_[2];
    Svf::Coeffs coeffs_[2];

    void Set(float f1, float f2, float fs) {
        lower_.SetCutoff(f1,fs);
        upper_.SetCutoff(f2,fs);
        float g = detail::LinkwitzRileyGain(f2,fs);
        if constexpr (N%2) pole_ = CytomicSvf<1>::Prepare(detail::SvfOnePole<float>{g,-1,1});
        for (int i = 0; i < N/2; ++i) {
            float k = float(Damping<N>(N == 3 ? 1 : i));
            coeffs_[i] = Svf::Prepare(detail::SvfTwoPole<float>{g,k,1,-k,1});
        }
    }

    Bands Tick(float x) {
        auto [low,h] = lower_.Tick(x);
        auto [mid,high] = upper_.Tick(h);
        if constexpr (N%2) low = one_.Tick(low,pole_);
        for (int i = 0; i < N/2; ++i) low = pair_[i].Tick(low,coeffs_[i]);
        return {low,mid,high};
    }
};
}
