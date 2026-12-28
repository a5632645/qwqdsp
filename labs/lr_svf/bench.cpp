#include "mix.hpp"
using namespace mix;
#include <algorithm>
#include <atomic>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <random>
#include <immintrin.h>

constexpr int kBlock = 128;
constexpr int kBlocks = 2048;
constexpr int kRounds = 13;
constexpr float kRate = 48000;
using Channel = std::array<float, kBlock>;
using Stereo = std::array<Channel, 2>;
Stereo inputs[64];
volatile double sink;

template<class Filter, bool Frame>
struct Bank {
    Filter split_[2];

    Bank() {
        for (auto& f : split_) f.SetCutoff(2000,kRate);
    }

    __declspec(noinline) void Process(Stereo const& input, Stereo* output) {
        for (int j = 0; j < (Frame ? kBlock : 2); ++j) {
            for (int k = 0; k < (Frame ? 2 : kBlock); ++k) {
                int c = Frame ? k : j;
                int i = Frame ? j : k;
                auto [low,high] = split_[c].Tick(input[c][i]);
                output[0][c][i]=low;
                output[1][c][i]=high;
            }
        }
    }
};

template<class F, bool M>
double Time() {
    Bank<F, M> bank;
    Stereo output[2];
    for (int i = 0; i < 64; ++i) bank.Process(inputs[i], output);
    using Clock = std::chrono::steady_clock;
    auto start = Clock::now();
    for (int i = 0; i < kBlocks; ++i) {
        bank.Process(inputs[i%64], output);
        std::atomic_signal_fence(std::memory_order_seq_cst);
    }
    auto stop = Clock::now();
    double sum = 0;
    for (auto& band : output)
        for (auto& channel : band)
            for (float x : channel) sum += x*x;
    sink = sum;
    if (!std::isfinite(sum) || sum == 0) std::abort();
    return std::chrono::duration<double, std::nano>(stop-start).count() / (kBlocks*kBlock);
}


template<bool Frame,class... Filters>
void Compare(int order,char const* label) {
    constexpr int kCount=sizeof...(Filters);
    double (*times[])()={Time<Filters,Frame>...};
    std::array<double,kRounds> results[kCount];
    for (int i=0;i<kRounds;++i) {
        for (int j=0;j<kCount;++j) {
            int k=(i+j)%kCount;
            results[k][i]=times[k]();
            std::fprintf(stderr,"%d,%s,%d,%d,%d,%.5f\n",order,label,Frame,i,k,results[k][i]);
        }
    }
    std::printf("%d,%s,%s",order,label,Frame ? "frame":"planar");
    for (auto& v:results) {
        std::sort(v.begin(),v.end());
        std::printf(",%.3f",v[kRounds/2]);
    }
    if (kCount==2) std::printf(",NA");
    std::puts("");
}
template<int N,Order<N> O,class... Ref>
void Suite(char const* name) {
    Compare<false,Split<N,true,O>,Split<N,false,O>,Ref...>(2*N,name);
    Compare<true,Split<N,true,O>,Split<N,false,O>,Ref...>(2*N,name);
}
int main() {
    using namespace qwqdsp_filter;
    _mm_setcsr(_mm_getcsr() | 0x8040);
    std::mt19937 rng(123);
    std::uniform_real_distribution<float> noise(-.5f,.5f);
    for (auto& block : inputs)
        for (auto& channel : block)
            for (auto& x : channel) x = noise(rng);
    std::puts("lr,order,layout,sym,fold,library");
    Suite<1,Sorted<1>(),LinkwitzRiley2>("A");
    Suite<2,Sorted<2>(),LinkwitzRiley4>("AA");
    Suite<3,Sorted<3>(),LinkwitzRiley6>("ABB");
    Suite<4,Sorted<4>(),LinkwitzRiley8>("AABB");
    Suite<4,Order<4>{0,1,0,1},LinkwitzRiley8>("ABAB");
    Suite<4,Order<4>{1,0,0,1},LinkwitzRiley8>("BAAB");
    Suite<5,Order<5>{1,0,1,2,2}>("BABCC");
    Suite<6,Order<6>{1,0,0,2,1,2}>("BAACBC");
    Suite<6,Order<6>{0,1,2,0,1,2}>("ABCABC");
}
