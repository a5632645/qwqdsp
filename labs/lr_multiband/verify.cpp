#include "three.hpp"
#include "three_mix.hpp"
#include <algorithm>
#include <complex>
#include <cstdio>
#include <vector>
using namespace three;
using C = std::complex<double>;
constexpr double kPi = std::numbers::pi;

template<int N>
std::array<C,2> Ref(double r) {
    C d = 1;
    for (int j = 0; j < N; ++j)
        d *= C(0,r)-std::polar(1.,kPi*(N+1+2*j)/(2*N));
    return {1./(d*d),std::pow(r,2*N)/(d*d)};
}

template<int N>
bool Check(float f1,float f2) {
    constexpr int kSize = 32768;
#ifdef LR_COMPARE_MIX
    mix::Three<N> direct{};
    Direct<N> ap{};
#else
    Direct<N> direct{};
    Explicit<N> ap{};
#endif
    direct.Set(f1,f2,48000);
    ap.Set(f1,f2,48000);
    std::vector<Bands> a(kSize);
    std::vector<Bands> b(kSize);
    for (int i=0;i<kSize;++i) {
        a[i]=direct.Tick(i==0);
        b[i]=ap.Tick(i==0);
    }
    double worst[3]{};
    double baseline=0;
    double diff=0;
    double ripple=0;
    double g1=std::tan(kPi*f1/48000);
    double g2=std::tan(kPi*f2/48000);
    for (int j=0;j<=99;++j) {
        double w=j==0 ? 0 : j==1 ? 2*std::atan(g1) : j==2 ? 2*std::atan(g2)
            : 2*kPi*std::pow(24000.,(j-3)/96.)/48000;
        auto [l,h]=Ref<N>(std::tan(w/2)/g1);
        auto [u,v]=Ref<N>(std::tan(w/2)/g2);
        C ref[]={l*(u+v),h*u,h*v};
        C end[3]{};
        C other[3]{};
        C phase=1;
        C step=std::polar(1.,-w);
        for (int i=0;i<kSize;++i) {
            for (int k=0;k<3;++k) {
                end[k]+=phase*double(a[i][k]);
                other[k]+=phase*double(b[i][k]);
            }
            phase*=step;
        }
        for (int k=0;k<3;++k) {
            if (!std::isfinite(std::abs(end[k]-other[k]))) return false;
            worst[k]=std::max(worst[k],std::abs(end[k]-ref[k]));
            baseline=std::max(baseline,std::abs(other[k]-ref[k]));
            diff=std::max(diff,std::abs(end[k]-other[k]));
        }
        ripple=std::max(ripple,std::abs(std::abs(end[0]+end[1]+end[2])-1));
    }
    std::printf("%d,%.0f,%.0f,%.3g,%.3g,%.3g,%.3g,%.3g,%.3g\n",2*N,f1,f2,worst[0],worst[1],worst[2],ripple,baseline,diff);
    return std::max({worst[0],worst[1],worst[2],ripple,diff,baseline})<1e-4;
}
int main() {
#ifdef LR_COMPARE_MIX
    std::puts("order,f1,f2,low,mid,high,sum,previous,difference");
#else
    std::puts("order,f1,f2,low,mid,high,sum,explicit,difference");
#endif
    bool ok=true;
    for (auto f : {Bands{80,2500},Bands{250,2500},Bands{500,2000},Bands{1000,1100},Bands{1000,1001},Bands{1000,1000},Bands{10000,20000}}) {
        ok &= Check<1>(f[0],f[1]);
        ok &= Check<2>(f[0],f[1]);
        ok &= Check<3>(f[0],f[1]);
        ok &= Check<4>(f[0],f[1]);
    }
    return !ok;
}
