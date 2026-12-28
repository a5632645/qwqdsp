#pragma once
#include "../lr_svf/mix.hpp"
namespace mix {
template<int N,Order<N> O=Sorted<N>()>
struct Three : Split<N,false,O> {
    using Base=Split<N,false,O>;
    Base upper_;
    float lp_[N];
    float bp_[N];
    float scale_;

    void Set(float f1,float f2,float fs) {
        this->SetCutoff(f1,fs);
        upper_.SetCutoff(f2,fs);
        double r=std::tan(std::numbers::pi*f1/fs)/std::tan(std::numbers::pi*f2/fs);
        std::array<double,2*N+1> p{1};
        for (int i=0;i<N;++i) {
            for (int j=2*i;j>=0;--j) {
                p[j+2]+=r*r*p[j];
                p[j+1]-=Base::kMix.k[i]*r*p[j];
            }
        }
        scale_=float(p[2*N]);
        Vec<N> lp{};
        Vec<N> bp{};
        bp[N-1]=p[N];
        // The reflected numerator swaps LP and HP, preserving BP.
        Mix<N> m(O,0);
        for (int j=N-1;j>=0;--j) {
            for (int i=0;i<N;++i) {
                double f=p[j];
                double g=j ? p[2*N-j] : 0;
                lp[i]+=(f-g)*m.a[i];
                bp[i]+=(f+g)*m.b[i]-g*m.k[i]*m.a[i];
                if (i) bp[i-1]+=g*m.a[i];
            }
            if (j) m.Step();
        }
        for (int i=0;i<N;++i) {
            lp_[i]=float(lp[i]);
            bp_[i]=float(bp[i]);
        }
    }

    std::array<float,3> Tick(float x) {
        constexpr auto m=Base::kMix;
        float base=0;
        float low=0;
        float ap=x;
        float u=x;
        #pragma clang loop unroll(full)
        for (int i=0;i<N;++i) {
            auto [h,b,l]=this->svf_[i].TickModes(u,this->coeff_[i]);
            u=b;
            base+=lp_[i]*l+bp_[i]*b;
            if (m.a[i]!=0) low+=float(m.a[i])*l;
            if (m.b[i]!=0) low+=float(m.b[i])*b;
            if (m.c[i]!=0) ap+=float(m.c[i])*b;
        }
        float upper=N%2 ? low-ap : ap-low;
        auto [mid,high]=upper_.Tick(upper);
        return {base+scale_*((N%2 ? -upper : upper)-(mid+high)),mid,high};
    }
};
}
