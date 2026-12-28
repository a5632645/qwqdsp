#include "three.hpp"
#include "three_mix.hpp"
using namespace three;
#include <algorithm>
#include <atomic>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <random>
#include <immintrin.h>

constexpr int kBlock = 128;
constexpr int kBlocks = 4096;
constexpr int kRounds = 21;
constexpr float kRate = 48000;
using Channel = std::array<float, kBlock>;
using Stereo = std::array<Channel, 2>;
Stereo inputs[64];
volatile double sink;

template<class Filter, bool Frame>
struct Bank {
    Filter split_[2];

    Bank() {
        for (auto& f : split_) f.Set(250,2500,kRate);
    }

    __declspec(noinline) void Process(Stereo const& input, Stereo* output) {
        for (int j = 0; j < (Frame ? kBlock : 2); ++j) {
            for (int k = 0; k < (Frame ? 2 : kBlock); ++k) {
                int c = Frame ? k : j;
                int i = Frame ? j : k;
                auto bands = split_[c].Tick(input[c][i]);
                for (int b = 0; b < 3; ++b) output[b][c][i] = bands[b];
            }
        }
    }
};

template<class F, bool M>
double Time() {
    Bank<F, M> bank;
    Stereo output[3];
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

template<class A, class B, bool M>
void Compare(int order, char const* name) {
    std::array<double, kRounds> old_time;
    std::array<double, kRounds> new_time;
    int wins = 0;
    for (int i = 0; i < kRounds; ++i) {
        if (i%2) new_time[i] = Time<B,M>();
        old_time[i] = Time<A,M>();
        if (!(i%2)) new_time[i] = Time<B,M>();
        wins += new_time[i] < old_time[i];
        std::fprintf(stderr,"%d,%s,%d,%.5f,%.5f\n",order,name,i,old_time[i],new_time[i]);
    }
    std::sort(old_time.begin(),old_time.end());
    std::sort(new_time.begin(),new_time.end());
    double a = old_time[kRounds/2];
    double b = new_time[kRounds/2];
    std::printf("%d,%s,%.3f,%.3f,%.2f,%d\n",order,name,a,b,100*(1-b/a),wins);
}

template<int N>
void Suite() {
#ifdef LR_COMPARE_MIX
    Compare<Direct<N>, mix::Three<N>,false>(2*N,"planar");
    Compare<Direct<N>, mix::Three<N>,true>(2*N,"frame");
#else
    Compare<Explicit<N>, Direct<N>,false>(2*N,"planar");
    Compare<Explicit<N>, Direct<N>,true>(2*N,"frame");
#endif
}
int main() {
    _mm_setcsr(_mm_getcsr() | 0x8040);
    std::mt19937 rng(123);
    std::uniform_real_distribution<float> noise(-.5f,.5f);
    for (auto& block : inputs)
        for (auto& channel : block)
            for (auto& x : channel) x = noise(rng);
#ifdef LR_COMPARE_MIX
    std::puts("order,case,previous_ns,mix_ns,saving_pct,mix_wins");
    std::fputs("order,case,round,previous_ns,mix_ns\n",stderr);
#else
    std::puts("order,case,explicit_ns,direct_ns,saving_pct,direct_wins");
    std::fputs("order,case,round,explicit_ns,direct_ns\n",stderr);
#endif
    Suite<1>();
    Suite<2>();
    Suite<3>();
    Suite<4>();
}
