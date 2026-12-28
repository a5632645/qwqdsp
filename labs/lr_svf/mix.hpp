#pragma once
#include <qwqdsp/filter/linkwitz_riley.hpp>
#include <algorithm>
#include <array>
#include <numbers>
#include <cmath>
#include <utility>
namespace mix {
using Svf = qwqdsp_filter::CytomicSvf<2>;
template<int N> using Vec = std::array<double,N>;
template<int N> using Order = std::array<int,N>;

constexpr double Cos(double x) {
    double y = 1;
    for (int i=14;i>0;--i) y=1-x*x*y/(2*i*(2*i-1));
    return y;
}

template<int N>
constexpr Order<N> Sorted() {
    Order<N> o{};
    for (int i=0;i<N;++i) o[i]=(i+N%2)/2;
    return o;
}

template<int N>
struct Mix {
    Vec<N> k{};
    Vec<N> a{};
    Vec<N> b{};
    Vec<N> c{};

    constexpr Mix(Vec<N> damping,Vec<N> low,Vec<N> common,Vec<N> correction)
        : k(damping),a(low),b(common),c(correction) {}

    constexpr void Step() {
        for (int i=0;i<N;++i) {
            double old=a[i];
            a[i]=(i+1<N ? a[i+1] : 0)-k[i]*old+b[i];
            b[i]=-old;
        }
    }

    constexpr explicit Mix(Order<N> o,int steps=N-1) {
        for (int i=0;i<N;++i)
            k[i]=2*Cos((2*o[i]+1-N%2)*std::numbers::pi/(2*N));
        a[N-1]=1;
        for (int j=0;j<steps;++j) Step();
        for (int i=0;i<N;++i) {
            c[i]=(i+1<N ? a[i+1] : 0)-k[i]*a[i]+2*b[i];
            if (c[i]<1e-12 && c[i]>-1e-12) c[i]=0;
        }
    }
};

template<int N>
struct Chain {
    Svf svf_[N];
    Svf::ModeCoeffs coeff_[N];
    void Prepare(float f,float fs,Mix<N> const& m) {
        float g=qwqdsp_filter::detail::LinkwitzRileyGain(f,fs);
        for (int i=0;i<N;++i)
            coeff_[i]=qwqdsp_filter::detail::LinkwitzRileySection(g,float(m.k[i]));
    }

    template<bool Sym>
    std::pair<float,float> Run(float x,Mix<N> const& m) {
        float u=x;
        float low=0;
        float common=0;
        float high=Sym ? 0 : x;
        #pragma clang loop unroll(full)
        for (int i=0;i<N;++i) {
            auto [h,b,l]=svf_[i].TickModes(u,coeff_[i]);
            u=b;
            if (m.a[i]!=0) low+=float(m.a[i])*l;
            if (m.b[i]!=0) common+=float(m.b[i])*b;
            if constexpr (Sym) { if (m.a[i]!=0) high+=float(m.a[i])*h; }
            else if (m.c[i]!=0) high+=float(m.c[i])*b;
        }
        low+=common;
        if constexpr (Sym) high+=common;
        else high-=low;
        return {low,N%2 ? -high : high};
    }
};

template<int N,bool Sym,Order<N> O=Sorted<N>()>
struct Split : Chain<N> {
    static constexpr auto kMix=[]() consteval {
        auto sorted=O;
        std::sort(sorted.begin(),sorted.end());
        if (sorted!=Sorted<N>()) throw "Invalid pole order";
        return Mix<N>(O);
    }();
    void SetCutoff(float f,float fs) { this->Prepare(f,fs,kMix); }
    auto Tick(float x) { return this->template Run<Sym>(x,kMix); }
};
}
