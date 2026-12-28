#include "bank.hpp"
#include <complex>
#include <cstdio>
#include <vector>
using C = std::complex<double>;
constexpr double kPi = std::numbers::pi;

template<int N,int M,class T>
bool Test(char const* name,std::array<double,M-1> cuts) {
    multiband::Bank<N,M,T> bank;
    bank.Set(cuts,48000);
    bank.Tick(1);
    bank.Reset();
    std::vector<std::array<T,M>> y(32768);
    for (size_t i=0;i<y.size();++i) y[i]=bank.Tick(i==0);
    double worst=0;
    double ripple=0;
    double phase_error=0;
    double weight=0;
    for (auto& row:bank.lp_) for (T x:row) weight=std::max(weight,std::abs(double(x)));
    for (auto& row:bank.bp_) for (T x:row) weight=std::max(weight,std::abs(double(x)));
    std::vector<double> grid{0,24000};
    for (double f:cuts) grid.push_back(f);
    for (int i=0;i<96;++i) grid.push_back(std::pow(23999.,i/95.));
    for (double f:grid) {
        double w=2*kPi*f/48000;
        C step=std::polar(1.,-w);
        C phase=1;
        std::array<C,M> actual{};
        for (auto const& v:y) {
            for (int j=0;j<M;++j) actual[j]+=double(v[j])*phase;
            phase*=step;
        }
        std::array<C,M> target{};
        C rest=1;
        for (int i=0;i<M-1;++i) {
            double r=std::tan(w/2)/std::tan(kPi*cuts[i]/48000);
            C d=1;
            for (int j=0;j<N;++j) d*=C(0,r)-std::polar(1.,kPi*(N+1+2*j)/(2*N));
            C l=1./(d*d);
            C h=std::pow(r,2*N)*l;
            for (int j=0;j<i;++j) target[j]*=l+h;
            target[i]=rest*l;
            rest*=h;
        }
        target[M-1]=rest;
        C sum{};
        C expected{};
        for (int j=0;j<M;++j) {
            if (!std::isfinite(std::abs(actual[j]-target[j]))) return false;
            worst=std::max(worst,std::abs(actual[j]-target[j]));
            sum+=actual[j];
            expected+=target[j];
        }
        ripple=std::max(ripple,std::abs(std::abs(sum)-1));
        phase_error=std::max(phase_error,std::abs(sum-expected));
    }
    std::printf("%s,%d,%d,%s,%.5g,%.5g,%.5g,%.5g\n",sizeof(T)==4 ? "float":"double",2*N,M,name,worst,ripple,phase_error,weight);
    return sizeof(T)==4 || std::max({worst,ripple,phase_error})<1e-6;
}

template<int N,int M>
bool Both(char const* name,std::array<double,M-1> cuts) {
    bool ok=Test<N,M,float>(name,cuts);
    return Test<N,M,double>(name,cuts) && ok;
}

template<int N>
bool Suite() {
    bool ok=Both<N,2>("single",{1000});
    ok &= Both<N,3>("normal",{250,2500});
    ok &= Both<N,4>("wide",{80,1000,12000});
    ok &= Both<N,5>("normal",{100,400,1600,6400});
    ok &= Both<N,5>("close",{1000,1001,1002,1003});
    ok &= Both<N,5>("equal",{1000,1000,1000,1000});
    ok &= Both<N,8>("octave",{100,200,400,800,1600,3200,6400});
    return ok;
}
int main() {
    std::puts("precision,lr,bands,case,branch,ripple,sum_complex,max_weight");
    bool ok=Suite<1>();
    ok &= Suite<2>();
    ok &= Suite<3>();
    ok &= Suite<4>();
    return !ok;
}
