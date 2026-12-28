#include "selected.hpp"
#include "measure.hpp"
#include <cstdio>
#include <immintrin.h>
using namespace mix;


template<int N>
void Search() {
    constexpr auto& o=Offline<N>::kOrder;
    if (Measure(Offline<N>::kMix,o)>1e-4) std::abort();
}
int main() {
    _mm_setcsr(_mm_getcsr()|0x8040);
    std::puts("lr,order,nz,bp_peak,l1,sym,sym_sum,fold,fold_sum");
    Search<1>(); Search<2>(); Search<3>(); Search<4>(); Search<5>(); Search<6>();
}
