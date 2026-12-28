#include "mix.hpp"
#include "measure.hpp"
#include <cstdio>
#include <immintrin.h>
using namespace mix;


template<int N>
void Search() {
    auto o=Sorted<N>();
    do {
        Mix<N> m(o);
        char label[N+1]{};
        for (int i=0;i<N;++i) label[i]=char('A'+o[i]);
        Measure(m,label);
    } while (std::next_permutation(o.begin(),o.end()));
}
int main() {
    _mm_setcsr(_mm_getcsr()|0x8040);
    std::puts("lr,order,nz,bp_peak,l1,sym,sym_sum,fold,fold_sum");
    Search<1>(); Search<2>(); Search<3>(); Search<4>(); Search<5>(); Search<6>();
}
