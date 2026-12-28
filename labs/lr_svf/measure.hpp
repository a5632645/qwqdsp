#pragma once
#include "mix.hpp"
#include <complex>
#include <cstdio>
#include <cstdlib>

namespace mix {
template<int N>
double Measure(Mix<N> const& m, char const* label) {
    using C=std::complex<double>;
    double peak=0;
    double gain=1;
    double weight=0;
    int nz=0;
    for (int i=0;i<N;++i) {
        gain/=m.k[i];
        peak=std::max(peak,gain);
        weight+=std::abs(m.a[i])+std::abs(m.b[i]);
        nz+=m.c[i]!=0;
    }
    double err[2]{};
    double sum[2]{};
    for (float fc : {80.f,1000.f,16000.f}) {
        Chain<N> sym{};
        Chain<N> folded{};
        sym.Prepare(fc,48000,m);
        folded.Prepare(fc,48000,m);
        constexpr int kSize=16384;
        static float y[kSize][4];
        for (int i=0;i<kSize;++i) {
            auto [l,h]=sym.template Run<true>(i==0,m);
            auto [a,b]=folded.template Run<false>(i==0,m);
            y[i][0]=l;
            y[i][1]=h;
            y[i][2]=a;
            y[i][3]=b;
        }
        for (double r : {0.,.1,.5,.8,.95,1.,1.05,1.2,2.,10.,100.}) {
            C step=std::polar(1.,-2*std::atan(r*std::tan(std::numbers::pi*fc/48000)));
            C phase=1;
            C out[4]{};
            for (auto& v:y) {
                for (int j=0;j<4;++j) out[j]+=phase*double(v[j]);
                phase*=step;
            }
            C d=1;
            for (int j=0;j<N;++j)
                d*=C(0,r)-std::polar(1.,std::numbers::pi*(N+1+2*j)/(2*N));
            C low=1./(d*d);
            C high=std::pow(r,2*N)*low;
            for (int j=0;j<2;++j) {
                auto l=out[2*j];
                auto h=out[2*j+1];
                if (!std::isfinite(std::abs(l)+std::abs(h))) std::abort();
                err[j]=std::max({err[j],std::abs(l-low),std::abs(h-high)});
                sum[j]=std::max(sum[j],std::abs(std::abs(l+h)-1));
            }
        }
    }
    std::printf("%d,%s",2*N,label);
    std::printf(",%d,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g\n",nz,peak,weight,err[0],sum[0],err[1],sum[1]);
    return std::max({err[0],err[1],sum[0],sum[1]});
}
}
