import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
from scipy.optimize import linprog
from pathlib import Path

def design(p):
    w=np.linspace(0,.8*np.pi,513)
    a=np.exp(-1j*w[:,None]*(np.arange(16)-8+p))
    # Tangent planes at error peaks approximate the complex minimax constraints.
    cuts=[]
    h=np.sinc(np.arange(16)-8+p)
    for iteration in range(50):
        err=a@h-1
        idx=np.flatnonzero((abs(err)>=abs(np.roll(err,1))) & (abs(err)>=abs(np.roll(err,-1))))
        idx=np.union1d(idx,[len(w)-1])
        rot=np.exp(-1j*np.angle(err[idx]))
        cuts.extend(np.c_[(a[idx]*rot[:,None]).real,-np.ones(len(idx)),rot.real])
        m=np.array(cuts)
        result=linprog(np.r_[np.zeros(16),1],m[:,:17],m[:,17],A_eq=[np.r_[np.ones(16),0]],b_eq=[1],bounds=[(-2,2)]*16+[(0,None)])
        assert result.success
        h=result.x[:16]
        if abs(a@h-1).max()<result.fun+2e-7:
            return h
    raise RuntimeError(p)

table=np.zeros((129,16))
table[0,8]=1
for i in range(1,65):
    table[i]=design(i/128)
table[64]=(table[64]+table[64,::-1])/2
table[65:]=table[63::-1,::-1]
path = Path(__file__).resolve().parents[1] / "include/qwqdsp/fx/minimax_sinc.hpp"
with path.open("w", encoding="utf-8") as out:
    out.write("""#pragma once
#include <cstddef>

namespace qwqdsp_fx {
/// Fractional delay optimized through 0.8 Nyquist by tools/minimax_sinc_gen.py.
struct MinimaxSincKernel {
    static constexpr size_t kTaps = 16;
    static constexpr size_t kPhases = 128;
    static constexpr float kTable[kPhases + 1][kTaps]{
""")
    for row in table:
        out.write("        {" + ", ".join(f"{v:.9e}f" for v in row) + "},\n")
    out.write("""    };
};
} // namespace qwqdsp_fx
""")
