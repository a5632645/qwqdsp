#pragma once
#include "../lr_svf/mix.hpp"
#include <array>
#include <stdexcept>

namespace multiband {
// N is the Butterworth order. M is the number of output bands.
template<int N, int M, class T = double>
struct Bank {
    static_assert(N > 0 && M >= 2);
    static constexpr int kCount = N*(M-1);
    static constexpr auto kDamping = mix::Mix<N>(mix::Sorted<N>(),0).k;
    using Poly = std::array<double,2*kCount+1>;
    using Output = std::array<T,M>;
    struct Section {
        T k;
        T a1;
        T a2;
        T a3;
        T s1;
        T s2;

        std::array<T,3> Tick(T x) {
            T v = x-s2;
            T b = a1*s1+a2*v;
            T l = s2+a2*s1+a3*v;
            s1 = 2*b-s1;
            s2 = 2*l-s2;
            return {x-k*b-l,b,l};
        }
    };
    Section stages_[kCount]{};
    T lp_[M-1][kCount]{};
    T bp_[M-1][kCount]{};

    void Set(std::array<double,M-1> const& cuts,double fs) {
        double previous = 0;
        for (double f : cuts) {
            if (!(f > 0 && f >= previous && f < fs/2))
                throw std::invalid_argument("Expected ascending cuts below Nyquist");
            previous = f;
        }
        std::array<double,kCount> r{};
        double first = std::tan(std::numbers::pi*cuts[0]/fs);
        for (int i=0;i<kCount;++i) {
            double g = std::tan(std::numbers::pi*cuts[i/N]/fs);
            r[i] = first/g;
            auto& section = stages_[i];
            section.k = T(kDamping[i%N]);
            T gain = T(g);
            section.a1 = 1/(1+gain*(gain+section.k));
            section.a2 = gain*section.a1;
            section.a3 = gain*section.a2;
        }

        // suffix[i] contains all denominator factors from i onwards.
        std::array<Poly,kCount+1> suffix{};
        suffix[kCount][0] = 1;
        for (int i=kCount-1;i>=0;--i) {
            for (int j=0;j<=2*(kCount-i-1);++j) {
                double v = suffix[i+1][j];
                suffix[i][j] += v;
                suffix[i][j+1] += v*kDamping[i%N]*r[i];
                suffix[i][j+2] += v*r[i]*r[i];
            }
        }

        for (int band=0;band<M-1;++band) {
            // Earlier HP stages already supply the preceding raw highpasses.
            // A = D(-s)D(s)/D(s)^2 has a sparse even numerator.
            Poly p{1};
            for (int later=band+1;later<M-1;++later) {
                double factor = (N%2 ? -1 : 1)*std::pow(r[later*N],2*N);
                for (int j=later-band-1;j>=0;--j) p[2*N*(j+1)] += factor*p[2*N*j];
            }
            double sign = (band*N)%2 ? -1 : 1;
            for (int i=band*N;i<kCount;++i) {
                auto const& q = suffix[i+1];
                double a = p[0];
                double b = p[1]-a*q[1];
                lp_[band][i] = T(sign*a);
                bp_[band][i] = T(sign*b/r[i]);
                // Remove the two lowest powers, then divide by (r[i]*s)^2.
                for (int j=0;j<=2*(kCount-i-1);++j)
                    p[j] = (p[j+2]-a*q[j+2]-b*q[j+1])/(r[i]*r[i]);
            }
        }
    }

    void Reset() {
        for (auto& stage : stages_) stage.s1 = stage.s2 = 0;
    }

    Output Tick(T x) {
        Output out{};
        for (int i=0;i<kCount;++i) {
            auto [h,b,l] = stages_[i].Tick(x);
            for (int j=0;j<=i/N;++j)
                out[j] += lp_[j][i]*l + bp_[j][i]*b;
            x = h;
        }
        out[M-1] = kCount%2 ? -x : x;
        return out;
    }
};
}
