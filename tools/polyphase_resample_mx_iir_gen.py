"""Design and emit arbitrary prime-M polyphase IIR resampler coefficient sets.

The designer follows the polyphase chain formulation: a symmetric lowpass
prototype is decomposed into M real section chains (A/G/K/F/D first-order
sections) that approximate the target passband/stopband mask.  The search is a
bounded numerical fit; if no solution is found within the budget it raises an
error.  Only prime M >= 2 is accepted because composite factors can be built by
chaining prime-M stages.

Usage:
  python tools/polyphase_resample_mx_iir_gen.py --m 3 --transition 0.2 --rp 0.02 --rs 100
  python tools/polyphase_resample_mx_iir_gen.py --m 5 --transition 0.1 --rp 0.005 --rs 100 \
      --name Chain5x100W10 --out temp/coeff.hpp --check

Output is a C++ struct using qwqdsp_multirate::polyphase_resample_mx_iir_coeff::Section,
ready to paste into include/qwqdsp/multirate/polyphase_resample_mx_iir.hpp.
"""
import argparse
import copy
import os
from itertools import permutations
import subprocess
import sys
import tempfile

import numpy as np
import scipy.optimize as opt
import scipy.signal as sig
from scipy.special import ellipj, ellipk
import mpmath as mp

mp.mp.dps = 65

LIB_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFAULT_INCLUDE = os.path.join(LIB_ROOT, 'include')
DEFAULT_CXX = os.environ.get('CXX', 'clang++')


# ------------------------------------------------------------
# analytic prototype bank
# ------------------------------------------------------------

def is_prime(n: int) -> bool:
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def nodes(w: float, n: int):
    r = np.tan(np.pi * (1 - w) / 4) ** 2
    u = ellipj(np.arange(1 - n, n, 2) * ellipk(r * r) / n, r * r)[0]
    return 4 / np.pi * np.arctan(np.sqrt(r) * u)


def factor(b, m: int):
    a = [sum(x * y for x, y in zip(b, b[i:])) * m for i in range(0, len(b), m)]
    if len(a) == 1:
        return np.ones(1)
    c = a[:0:-1] + a
    r = np.roots(np.array(c, float))
    roots = []
    for z in sorted(r, key=abs)[:len(a) - 1]:
        z = mp.mpc(z)
        for _ in range(30):
            v, d = mp.polyval(c, z, derivative=True)
            z -= v / d
            if abs(v / d) < 1e-48:
                break
        roots.append(z)
    h = [1]
    for z in roots:
        h = [x - z * y for x, y in zip(h + [0], [0] + h)]
    h = np.array([float(mp.re(x / sum(h))) for x in h])
    if np.max(abs(np.convolve(h, h[::-1]) - np.array(c, float))) > 1e-8:
        raise ValueError('spectral factor check failed')
    return h


def bank(m: int, w: float, n: int):
    b = [mp.mpf(1)]
    for x in nodes(w, n):
        v = [mp.expjpi(x * k / m) / m for k in range(m)]
        b = [sum(b[i - j] * v[j] for j in range(max(0, i - len(b) + 1), min(m, i + 1)))
             for i in range(len(b) + m - 1)]
    b = [mp.re(z / sum(b)) for z in b]
    return np.array(b, float), factor(b, m)


def response(b, a, m: int, x):
    z = np.exp(-1j * np.pi * x)
    return np.polynomial.polynomial.polyval(z, b) / np.polynomial.polynomial.polyval(z ** m, a)


# ------------------------------------------------------------
# section chains and transfer functions
# ------------------------------------------------------------

def coef(section):
    tag = section[0]
    if tag == 'D':
        return []
    p = section[1]
    if tag == 'K':
        return [1 / (1 + p)]
    if tag == 'F':
        return [(1 + p) / 2]
    return [(1 - p) / (1 + p)] + ([(section[2] + p) / (1 + p)] if tag == 'G' else [])


def transfer(section, quant=True):
    t = section[0]
    c = coef(section)
    if quant:
        c = np.array(c, 'f').astype(float)
    if t == 'D':
        return [0, 1], [1]
    if t == 'F':
        return [c[0], 1 - c[0]], [1]
    if t == 'K':
        return [c[0], c[0]], [1, 2 * c[0] - 1]
    b = c[1] if t == 'G' else 0
    return [c[0] + b, 1 - b], [1, c[0]]


def order_row(row):
    v = np.exp(-1j * np.linspace(0, np.pi, 129))
    h = []
    noise = []
    for section in row:
        b, a = transfer(section)
        u = np.polyval(a[::-1], v)
        h.append(abs(np.polyval(b[::-1], v) / u))
        noise.append(abs(1 / u) ** 2)
    n = len(h)
    perms = np.array(list(permutations(range(n))))
    best = np.inf
    for group in np.array_split(perms, 1 + len(perms) // 400):
        amp = np.array(h)[group]
        gain = amp.cumprod(axis=1)
        prev = np.concatenate([np.ones_like(gain[:, :1]), gain[:, :-1]], axis=1)
        suffix = np.concatenate([amp[:, ::-1].cumprod(axis=1)[:, ::-1][:, 1:],
                                 np.ones_like(gain[:, :1])], axis=1)
        risk = np.array(noise)[group] * (1 + prev.max(axis=2, keepdims=True)) ** 2 * suffix ** 2
        penalty = np.array([s[0] not in 'FD' for s in row])[group[:, -1]]
        scores = np.sqrt(risk.mean(axis=2).sum(axis=1)) + .4 * gain.max(axis=(1, 2)) + .2 * penalty
        if min(scores) < best:
            best = min(scores)
            perm = group[scores.argmin()]
    return [row[i] for i in perm]


# ------------------------------------------------------------
# numerical chain fitting
# ------------------------------------------------------------

def q_transform(a):
    r = np.roots(a)
    return (1 + r) / (1 - r)


def init_zeros(b, a, n, l):
    v = np.exp(-1j * np.linspace(0, np.pi, 301))
    h = np.polyval(b[::-1], v) / np.polyval(a[::-1], v)
    w = 1
    for _ in range(6):
        mat = np.column_stack([v ** j - 1 for j in range(1, l + 1)] +
                              [h * (1 - v ** j) for j in range(1, n + 1)])
        x = w * mat
        y = w.ravel() * (h - 1) if type(w) != int else h - 1
        sol = np.linalg.lstsq(np.vstack([x.real, x.imag]), np.r_[y.real, y.imag], rcond=None)[0]
        d = np.r_[1 - sol[l:].sum(), sol[l:]]
        u = np.r_[1 - sol[:l].sum(), sol[:l]]
        w = 1 / abs(np.polyval(d[::-1], v[:, None]))
    return q_transform(u), q_transform(d), max(abs(np.polyval(u[::-1], v) / np.polyval(d[::-1], v) - h))


def seed(m, spec, n, source):
    w, rp, db = spec
    b, a = source
    chains = []
    for v in b:
        z, p, _ = init_zeros(v, a, n, n + len(v) - len(a))
        z = list(z.real)
        p = sorted(p.real)
        while len(z) < len(p):
            z.append(1.)
        row = []
        for u in p[::-1]:
            j = np.argmin(abs(abs(np.array(z)) - u))
            row.append(['G', float(max(.012, u)), float(z.pop(j))])
        for t in z:
            row.append(['F', float(t)])
        chains.append(row)
    return chains


def pack(rows):
    return np.array([np.log(s[1]) if i == 1 and s[0] != 'F' else s[i]
                     for row in rows for s in row for i in range(1, len(s))])


def decode(x, rows):
    it = iter(x)
    return [[[s[0], *[float(np.exp(next(it)) if i == 1 and s[0] != 'F' else next(it))
                       for i in range(1, len(s))]] for s in row] for row in rows]


def grid(m, db, n):
    if isinstance(db, tuple):
        w, rp, db = db
    else:
        w, rp = {50: (.3, .1), 70: (.2, .02), 90: (.1, .005)}[db]
    y = np.linspace(0, 1, n)
    p = (1 - w) / m
    t = (1 + w) / m
    return np.r_[p * y, t + (1 - t) * np.linspace(0, 1, (m - 1) * n)], n, 1 - 10 ** (-rp / 40), 10 ** (-db / 20)


class Problem:
    def __init__(self, rows, db, n):
        self.rows = rows
        m = len(rows)
        x, self.n, self.rp, self.st = grid(m, db, n)
        self.ph = np.exp(-1j * np.pi * np.outer(np.arange(m), x)) / m
        self.d = (1 - np.exp(-1j * m * np.pi * x)) / 2
        self.c = 1 - self.d

    def eval(self, x):
        d, c = self.d, self.c
        y = 0
        jac = []
        for h, row in zip(self.ph, decode(x, self.rows)):
            start = len(jac)
            for s in row:
                if s[0] == 'F':
                    z = c + s[1] * d
                    h = h * z
                    jac.append(d / z)
                elif s[0] == 'D':
                    h = h * (c - d)
                else:
                    p = s[1]
                    a = c + p * d
                    z = c + (-p if s[0] == 'A' else 0 if s[0] == 'K' else s[2]) * d
                    h = h * (z / a)
                    jac.append(-p * d / a)
                    if s[0] == 'A':
                        jac[-1] -= p * d / z
                    elif s[0] != 'K':
                        jac.append(d / z)
            for i in range(start, len(jac)):
                jac[i] *= h
            y = y + h
        n = self.n
        jmat = np.array(jac).T
        r = np.r_[(abs(y[:n]) - 1) / self.rp, y[n:] / self.st]
        jmat[:n] *= (np.conj(y[:n]) / abs(y[:n]) / self.rp)[:, None]
        jmat[n:] /= self.st
        return r, jmat

    def fit(self, iterations=100, powers=(2, 4, 8)):
        x = pack(self.rows)
        self.jac = None

        def fun(x):
            r, j = self.eval(x)
            g = np.maximum(abs(r) / scale, 1e-9) ** power
            w = g[:, None] * (j + power * r[:, None] *
                              ((r.conj()[:, None] * j).real / np.maximum(abs(r[:, None]) ** 2, 1e-28)))
            self.jac = np.vstack((w.real, w[self.n:].imag))
            return np.r_[r.real * g, (r.imag * g)[self.n:]]

        low = np.array([np.log(.009) if i == 1 and s[0] != 'F' else -2.5
                        for row in self.rows for s in row for i in range(1, len(s))])
        high = np.where(low == -2.5, 2.5, np.log(2.5))
        x = np.clip(x, low, high)
        for p in powers:
            power = (p - 2) / 2
            scale = max(.01, max(abs(self.eval(x)[0])))
            result = opt.least_squares(fun, x, jac=lambda x: self.jac, bounds=(low, high),
                                       max_nfev=iterations, ftol=1e-10, gtol=1e-10)
            x = result.x
        return decode(x, self.rows), np.max(abs(self.eval(x)[0]))


def candidates(rows, db, notch=True):
    obj = Problem(rows, db, 33)
    x = pack(rows)
    r, j = obj.eval(x)
    t = np.vstack((j.real, j[obj.n:].imag))
    _, s, vt = np.linalg.svd(t, full_matrices=False)
    cov = (vt.T / (s ** 2 + 1.)) @ vt
    moves = []
    pos = 0
    for k, row in enumerate(rows):
        for j, section in enumerate(row):
            typ = section[0]

            def add(delta, g, sub, price):
                out = copy.deepcopy(rows)
                out[k][j:j + 1] = sub
                c = cov[pos:pos + len(g), pos:pos + len(g)]
                score = abs(delta) / np.sqrt(np.array(g) @ c @ g) / price
                moves.append((score, k, j, sub, out))

            if typ == 'G':
                _, p, z = section
                if z < 0:
                    add(z + p, [p, 1], [['A', np.sqrt(-z * p)]], 1)
                else:
                    add(z - p, [-p, 1], [], 2)
                if notch and abs(z) < .05:
                    add(z, [0, 1], [['K', p]], 1)
                add(np.log(p), [1, 0], [['F', z]], 1)
            if typ == 'F':
                z = section[1]
                if z < 0:
                    add(1 + z, [1], [['D']], 1)
                else:
                    add(1 - z, [1], [], 1)
            if typ == 'A':
                add(np.log(section[1]), [1], [['D']], 1)
            pos += len(section) - 1
    return sorted(moves, key=lambda v: v[0])


def refine(rows, db, n=90, steps=10):
    prob = Problem(rows, db, n)
    x = pack(rows)
    size = .005
    for _ in range(steps):
        r, j = prob.eval(x)
        val = max(abs(r))
        g = np.maximum(abs(r), 1e-10)
        rmat = (j * (np.conj(r) / g)[:, None]).real
        idx = np.arange(len(g))
        sel = np.unique(np.r_[idx[g > .72 * val], sig.find_peaks(g)[0], 0, n - 1, n, len(g) - 1])
        w = np.maximum(np.abs(x), .08)
        res = opt.linprog(np.eye(len(x) + 1)[-1], np.c_[rmat[sel] * w, -np.ones(len(sel))],
                          -g[sel], bounds=[(-size, size)] * len(x) + [(0, None)], method='highs')
        if not res.success:
            break
        for frac in (1, .5, .25, .125, .0625):
            trial = x + res.x[:-1] * w * frac
            if max(abs(prob.eval(trial)[0])) < val:
                x = trial
                size = min(.04, size * (1.25 if frac == 1 else .7))
                break
        else:
            size *= .25
        if size < 1e-7:
            break
    return decode(x, rows), max(abs(prob.eval(x)[0]))


def risk(rows, spec):
    m = len(rows)
    x, n, rp, t = grid(m, spec, 1000)
    v = np.exp(-1j * m * np.pi * x)
    total = np.zeros_like(v)
    max_peak = noise = 0.
    for k, row in enumerate(rows):
        h = 1.
        for j, section in enumerate(row):
            b, a = transfer(section)
            if len(a) > 1 and abs(a[1]) >= .98:
                return np.inf
            h = h * np.polyval(b[::-1], v) / np.polyval(a[::-1], v)
            max_peak = max(max_peak, max(abs(h)))
            u = sig.lfilter([1], a, np.eye(1, 1024)[0])
            for tail in row[j + 1:]:
                u = sig.lfilter(*transfer(tail), u)
            noise += np.dot(u, u)
        total += h * np.exp(-1j * np.pi * k * x) / m
    margin = 4 * np.finfo('f').eps * np.sqrt(noise) / m
    return (max(max(abs(abs(total[:n]) - 1)) / rp, max(abs(total[n:])) / t) +
            margin / min(rp, t) + max(0, max_peak - 3))


def design(m: int, transition: float, rp: float, db: float, max_order: int = 8):
    if not is_prime(m) or not (0 < transition < 1 and rp > 0 and db > 0):
        raise ValueError('m must be prime >= 2; transition in (0,1); rp, db > 0')
    spec = transition, rp, db
    for node_count in range(3, 22, 2):
        b, a = bank(m, transition, node_count)
        x = np.linspace((1 + transition) / m, 1, 8193)
        if max(abs(response(b, a, m, x))) < 10 ** (-db / 20):
            break
    source = [b[k::m] * m for k in range(m)], a
    if m == 2:
        rows = [[['A', float(-u)] for u in q_transform(v) if u < 0] for v in source[0]]
        if risk(rows, spec) < 1:
            return rows
    for n in range(max(1, len(a) // 2 - 1), min(len(a) - 1, max_order + 1)):
        rows = seed(m, spec, n, source)
        rows, err = Problem(rows, spec, 60).fit(130, (2, 4, 10, 16))
        if err > 1.15:
            continue
        rows, err = refine(rows, spec, 96)
        if risk(rows, spec) >= 1:
            continue
        while True:
            for _, _, _, _, cand in candidates(rows, spec)[:4]:
                if not all(cand):
                    continue
                r, e = Problem(cand, spec, 50).fit(60, (2, 6, 14))
                if e > 1.1:
                    continue
                r, e = refine(r, spec, 84)
                if risk(r, spec) < .98:
                    rows = r
                    break
            else:
                break
        return [order_row(row) for row in rows]
    raise ValueError('no solution within search budget')


# ------------------------------------------------------------
# C++ emission and optional probe
# ------------------------------------------------------------

def _float_hex(c):
    v = float(np.float32(c))
    return '0.0' if v == 0.0 else v.hex()


def emit(name: str, rows, comment: str = '') -> str:
    m = len(rows)
    offsets = [0]
    flat = []
    for row in rows:
        for section in row:
            c = coef(section)
            a = c[0] if c else 0.0
            b = c[1] if len(c) > 1 else 0.0
            flat.append((section[0], _float_hex(a), _float_hex(b)))
        offsets.append(len(flat))
    lines = []
    if comment:
        lines.append(f'// {comment}')
    lines += [
        f'struct {name} {{',
        f'    static constexpr std::size_t kM = {m};',
        f'    static constexpr std::array<std::size_t, {m + 1}> kBranchOffsets{{'
        + ', '.join(map(str, offsets)) + '};',
        f'    static constexpr std::array<Section, {len(flat)}> kSections{{{{',
    ]
    for kind, a, b in flat:
        lines.append(f'        {{SectionKind::{kind}, {a}, {b}}},')
    lines += ['    }};', '};']
    return '\n'.join(lines) + '\n'


CHECK_TEMPLATE = r"""
#include <cmath>
#include <cstdio>
#include <vector>
#include <qwqdsp/multirate/polyphase_resample_mx_iir.hpp>
#include "coeff.hpp"

namespace {
constexpr double kPi = 3.14159265358979323846;
constexpr int kN = 1024;
constexpr int kSettle = 256;
using Up = qwqdsp_multirate::PolyphaseUpsamplerMxIir<float, gen_check::%(name)s>;
using Down = qwqdsp_multirate::PolyphaseDownsamplerMxIir<float, gen_check::%(name)s>;
constexpr int kM = Up::kM;

double Amplitude(const std::vector<double>& x, double omega) {
    double c = 0.0, s = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        c += x[i] * std::cos(omega * static_cast<double>(i));
        s += x[i] * std::sin(omega * static_cast<double>(i));
    }
    double const mag = std::sqrt(c * c + s * s) / static_cast<double>(x.size());
    if (std::abs(std::sin(omega)) < 1e-9) return mag;
    return 2.0 * mag;
}

double UpAmplitude(double f_in, double g_out) {
    Up up;
    up.Reset();
    std::vector<double> out;
    out.reserve(kN * kM);
    for (int i = 0; i < kSettle + kN; ++i) {
        float y[kM];
        up.Tick(static_cast<float>(std::cos(kPi * f_in * kM * i)), y);
        if (i >= kSettle) {
            for (int k = 0; k < kM; ++k) out.push_back(y[k]);
        }
    }
    return Amplitude(out, kPi * g_out);
}

double DownAmplitude(double f_in) {
    Down down;
    down.Reset();
    std::vector<double> out;
    out.reserve(kN);
    for (int i = 0; i < kSettle + kN; ++i) {
        float x[kM];
        for (int k = 0; k < kM; ++k) {
            int const t = i * kM + k;
            x[k] = static_cast<float>(std::cos(kPi * f_in * t));
        }
        float y = down.Tick(x);
        if (i >= kSettle) out.push_back(y);
    }
    return Amplitude(out, kPi * f_in * kM);
}

} // namespace

int main() {
    constexpr double kPass = %(pass).17g;
    constexpr double kStop = %(stop).17g;
    constexpr double kRp = %(rp).17g;
    constexpr double kDb = %(db).17g;
    constexpr double kDf = 2.0 / (kM * kN);
    int const max_k = kM * kN / 2;
    int const kp = static_cast<int>(std::floor(kPass / kDf));
    int const ks = static_cast<int>(std::ceil(kStop / kDf));

    double up_lo = 10.0, up_hi = 0.0, dn_lo = 10.0, dn_hi = 0.0;
    for (int i = 0; i <= 8; ++i) {
        int const k = kp * i / 8;
        double const f = k * kDf;
        double const au = UpAmplitude(f, f);
        double const ad = DownAmplitude(f);
        up_lo = std::fmin(up_lo, au); up_hi = std::fmax(up_hi, au);
        dn_lo = std::fmin(dn_lo, ad); dn_hi = std::fmax(dn_hi, ad);
    }

    double stop = 0.0;
    for (int i = 0; i <= 16; ++i) {
        int const k = ks + (max_k - ks) * i / 16;
        double const f = k * kDf;
        stop = std::fmax(stop, DownAmplitude(f));
    }

    double const f0 = (kp > 4 ? (kp / 2) : 1) * kDf;
    for (int j = 1; j <= kM / 2; ++j) {
        double const center = 2.0 * j / kM;
        for (double sgn : {-1.0, 1.0}) {
            double const g = center + sgn * f0;
            if (g >= kStop && g <= 1.0) {
                stop = std::fmax(stop, UpAmplitude(f0, g));
            }
        }
    }

    double const dc_up = std::abs(UpAmplitude(0.0, 0.0) - 1.0);
    double const dc_dn = std::abs(DownAmplitude(0.0) - 1.0);
    double const dc_tol = 1.0 - std::pow(10.0, -kRp / 20.0);
    double const ripple_up = 20.0 * std::log10(up_hi / up_lo);
    double const ripple_dn = 20.0 * std::log10(dn_hi / dn_lo);
    double const stop_db = -20.0 * std::log10(std::fmax(stop, 1e-30));
    std::printf("ripple_db %%.9g %%.9g\n", ripple_up, ripple_dn);
    std::printf("dc_err %%.9g %%.9g %%.9g\n", dc_up, dc_dn, dc_tol);
    std::printf("stop_db %%.9g\n", stop_db);
    return 0;
}
"""


def run_check(cxx: str, include: str, name: str, text: str, m: int, transition: float, rp: float, db: float) -> int:
    with tempfile.TemporaryDirectory() as tmp:
        coeff_path = os.path.join(tmp, 'coeff.hpp')
        with open(coeff_path, 'w', encoding='utf-8') as f:
            f.write('#pragma once\n#include <array>\n#include <cstddef>\n'
                    '#include <qwqdsp/multirate/polyphase_resample_mx_iir.hpp>\n'
                    'namespace gen_check {\n'
                    'using qwqdsp_multirate::polyphase_resample_mx_iir_coeff::Section;\n'
                    'using qwqdsp_multirate::polyphase_resample_mx_iir_coeff::SectionKind;\n'
                    + text + '}\n')
        main_path = os.path.join(tmp, 'check.cpp')
        with open(main_path, 'w', encoding='utf-8') as f:
            f.write(CHECK_TEMPLATE % {'name': name,
                                      'pass': (1 - transition) / m, 'stop': (1 + transition) / m,
                                      'rp': rp, 'db': db})
        exe = os.path.join(tmp, 'check.exe')
        subprocess.run([cxx, '-std=c++20', '-O2', '-I', include, '-I', tmp, main_path, '-o', exe],
                       check=True)
        out = subprocess.run([exe], capture_output=True, text=True, check=True).stdout
    vals = {}
    for line in out.splitlines():
        parts = line.split()
        if parts:
            vals[parts[0]] = [float(v) for v in parts[1:]]
    ripple = max(vals['ripple_db'])
    dc_err, dc_tol = max(vals['dc_err'][:2]), vals['dc_err'][2]
    stop = vals['stop_db'][0]
    print(f'[check] passband ripple {ripple:.4f} dB (limit {rp:g}), '
          f'DC error {dc_err:.3e} (limit {dc_tol:.3e}), '
          f'stopband {stop:.2f} dB (target {db:g})')
    if ripple > rp or dc_err > dc_tol or stop < db:
        print('[check] failed: measured mask does not meet target', file=sys.stderr)
        return 1
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description='Design prime-M polyphase IIR chain coefficients')
    ap.add_argument('--m', type=int, default=3, help='decimation/interpolation factor (prime, default 3)')
    ap.add_argument('--transition', type=float, default=0.2,
                    help='relative transition width: center 1/M, pass=(1-transition)/M, stop=(1+transition)/M')
    ap.add_argument('--rp', type=float, default=0.02, help='passband peak-to-peak ripple dB (default 0.02)')
    ap.add_argument('--rs', type=float, default=100.0, help='stopband attenuation dB (default 100)')
    ap.add_argument('--max-order', type=int, default=8, help='search order cap (default 8)')
    ap.add_argument('--name', default=None, help='generated C++ struct name')
    ap.add_argument('--out', default=None, help='write generated struct to a file')
    ap.add_argument('--check', action='store_true', help='compile and run a real-kernel mask probe')
    ap.add_argument('--cxx', default=DEFAULT_CXX, help='compiler used by --check')
    ap.add_argument('--include', default=DEFAULT_INCLUDE, help='qwqdsp include directory')
    args = ap.parse_args()

    if not is_prime(args.m):
        raise SystemExit('--m must be a prime number >= 2')
    name = args.name or f'Chain{args.m}x{int(args.rs)}W{int(round(args.transition * 100)):02d}'
    rows = design(args.m, args.transition, args.rp, args.rs, args.max_order)
    text = emit(name, rows,
                comment=f'M={args.m}, transition={args.transition:g}, Rp={args.rp:g} dB, Rs={args.rs:g} dB; '
                        f'generated by tools/polyphase_resample_mx_iir_gen.py')
    if args.out:
        with open(args.out, 'w', encoding='utf-8') as f:
            f.write(text)
        print(f'[info] written to {args.out}')
    print('\n' + '=' * 78 + '\n' + text + '=' * 78)
    print('Paste the struct into qwqdsp_multirate::polyphase_resample_mx_iir_coeff and use '
          f'PolyphaseUpsamplerMxIir<T, {name}> / PolyphaseDownsamplerMxIir<T, {name}>.')
    if args.check:
        rc = run_check(args.cxx, args.include, name, text, args.m, args.transition, args.rp, args.rs)
        if rc != 0:
            return rc
        print('[check] passed')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
