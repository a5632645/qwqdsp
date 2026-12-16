"""Generate fixed-ratio Holters-Parker IIR resampler coefficients.

The resampler uses the continuous-time elliptic prototype sampled by an impulse
train, with the output evaluated at fractional times t = n * M / L (in input
sample intervals). For a fixed L/M ratio all fractional phase weights are
precomputed exactly, so no runtime LUT interpolation is needed:

  p_m        analog prototype poles in the upper half-plane (plus the real pole)
  r_m        residues; complex conjugate poles are doubled and the real part is
             taken at the output
  kPoleSteps[m] = exp(p_m)                     state recurrence per input sample
  kPhaseCoeffs[j * P + m] = r_m * exp(p_m*j/L) output weight for phase j

Both odd and even elliptic orders are supported. Even-order prototypes use the
same Mobius transform on s^2 as qwqdsp::IIRDesign::EllipticEvenOrderModify
(s'^2 = (1 - k^2 snL^2)(s^2 + snL^2) / (cnL^2 (1 + k^2 snL^2 s^2))), which
moves the lowest reflection zero to DC and the highest transmission zero to
infinity. The resulting prototype has unity DC gain and no direct term, so it is
strictly proper and can be used with the impulse-invariant resampler.

The default run generates the 44.1 kHz <-> 48 kHz quality presets into
qwqdsp/include/qwqdsp/multirate/resample_iir_fixed_coeff.hpp.

Usage:
  python tools/holters_parker_fixed_coeff_gen.py
  python tools/holters_parker_fixed_coeff_gen.py \
      --input-rate 48000 --output-rate 44100 --order 10 --rpass 0.05 --rstop 100 \
      --pass 18000 --name Elliptic48000To44100High --out coeff.hpp

Dependencies: numpy, scipy.
"""
import argparse
from fractions import Fraction
import os

import numpy as np
from scipy import special
import scipy.signal as signal

LIB_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFAULT_OUTPUT = os.path.join(LIB_ROOT, 'include', 'qwqdsp', 'multirate', 'resample_iir_fixed_coeff.hpp')

# (tier, analog elliptic order, passband ripple dB, stopband attenuation dB,
#  pass edge Hz, double precision kernel)
# These presets sit near libsoxr's LQ/MQ/HQ/VHQ quality levels. All use even
# orders (Mobius-corrected strictly proper prototypes).
DEFAULT_TIERS = (
    ('Fast', 14, 0.05, 125.0, 18500.0, False),
    ('Medium', 18, 0.04, 125.0, 20500.0, False),
    ('High', 22, 0.002, 150.0, 20500.0, True),
    ('Best', 26, 0.001, 172.0, 20500.0, True),
)
DEFAULT_RATES = ((44100, 48000), (48000, 44100))

CONCEPT_TEMPLATE = '''#pragma once
#include <array>
#include <complex>
#include <concepts>
#include <cstddef>
#include <tuple>
#include <type_traits>

namespace qwqdsp_multirate::resample_iir_fixed_coeff {
/**
 * @brief Compile-time coefficients for ResampleIIRFixed.
 *
 * kL and kM are the reduced rational factors (output rate = input rate * kL /
 * kM). kPoleSteps holds the per-input-sample state multipliers exp(p_m) and
 * kPhaseCoeffs holds the fractional output weights r_m * exp(p_m * j / kL)
 * laid out phase-major as j * kPoleSteps.size() + m. Complex poles are stored
 * once in the upper half-plane with doubled residues; the real part is taken
 * when summing outputs.
 */
template <class T>
concept CFixedResampleIirCoeff = requires {
    { T::kL } -> std::convertible_to<std::size_t>;
    { T::kM } -> std::convertible_to<std::size_t>;
    typename std::remove_cvref_t<decltype(T::kPoleSteps)>;
    typename std::remove_cvref_t<decltype(T::kPhaseCoeffs)>;
} && requires {
    requires (T::kL >= 1);
    requires (T::kM >= 1);
    requires (std::tuple_size_v<std::remove_cvref_t<decltype(T::kPoleSteps)>> >= 1);
    requires (std::tuple_size_v<std::remove_cvref_t<decltype(T::kPhaseCoeffs)>> ==
              T::kL * std::tuple_size_v<std::remove_cvref_t<decltype(T::kPoleSteps)>>);
    { T::kPoleSteps[0].real() } -> std::convertible_to<double>;
    { T::kPhaseCoeffs[0].real() } -> std::convertible_to<double>;
};
'''


def reduce_ratio(input_rate: int, output_rate: int) -> tuple[int, int]:
    ratio = Fraction(output_rate, input_rate)
    return ratio.numerator, ratio.denominator


def _cephes_cay(q: float) -> float:
    """Port of cephes cay(): recover the elliptic modulus from the nome."""
    eps = 2.220446049250313e-16
    a = 1.0
    b = 1.0
    r = 1.0
    p = q
    for _ in range(10000):
        r *= p
        a += 2.0 * r
        t1 = abs(r / a)
        r *= p
        b += r
        p *= q
        t2 = abs(r / b)
        t1 = max(t1, t2)
        if not t1 > eps:
            break
    return 4.0 * np.sqrt(q) * (b / a) ** 2


def design_even_modified(order: int, rpass_db: float, rstop_db: float,
                         wpass: float):
    """Even-order elliptic prototype with the Mobius even-order modification.

    Mirrors qwqdsp_filter::IIRDesign::Elliptic(..., even_order_modify=true).
    Returns (poles, zeros, gain) of the scaled continuous-time prototype; the
    number of zeros is order - 2, so the rational function is strictly proper
    (no direct term) and has unity DC gain.
    """
    eps_p = np.sqrt(10.0 ** (rpass_db / 10.0) - 1.0)
    eps_s = np.sqrt(10.0 ** (rstop_db / 10.0) - 1.0)
    m1 = eps_p / eps_s
    m1_sq = m1 * m1
    Kk1 = special.ellipk(m1_sq)
    Kpk1 = special.ellipkm1(m1_sq)
    q = np.exp(-np.pi * Kpk1 / (order * Kk1))
    k = _cephes_cay(q)
    if not (0.0 < k < 1.0):
        raise SystemExit('failed to compute elliptic modulus')
    m = k * k
    Kk = special.ellipk(m)
    u = special.ellipkinc(np.arctan(1.0 / eps_p), 1.0 - m1_sq) * Kk / (order * Kk1)
    sn1, cn1, dn1, _ = special.ellipj(u, 1.0 - m)

    sections = []
    sn_last = 0.0
    for i in range(order // 2):
        arg = (order - 1.0 - 2.0 * i) * Kk / order
        sn, cn, dn, _ = special.ellipj(arg, m)
        zero = complex(0.0, 1.0 / (k * sn))
        r = k * sn * sn1
        den = cn1 * cn1 + r * r
        pole = complex(-cn * dn * sn1 * cn1 / den, sn * dn1 / den)
        sections.append([zero, pole])
        if i + 1 == order // 2:
            sn_last = sn

    a = sn_last * sn_last
    k2a = k * k * a

    def mobius_root(z: complex, keep_imag_sign: bool) -> complex:
        z2 = z * z
        v = np.sqrt((1.0 - k2a) * (z2 + a) / ((1.0 - a) * (1.0 + k2a * z2)))
        if keep_imag_sign:
            return v if v.imag * z.imag >= 0.0 else -v
        return v if v.real < 0.0 else -v

    poles = []
    zeros = []
    gain = 1.0 + 0.0j
    for i, (zero, pole) in enumerate(sections):
        p = mobius_root(pole, False) * wpass
        poles.extend([p, np.conj(p)])
        if i + 1 == len(sections):
            z = None
        else:
            z = mobius_root(zero, True) * wpass
            zeros.extend([z, np.conj(z)])
        section_k = abs(p) ** 2 / abs(z) ** 2 if z is not None else abs(p) ** 2
        gain *= section_k
    return np.array(poles), np.array(zeros), complex(gain)


def design_odd(order: int, rpass_db: float, rstop_db: float, wpass: float):
    """Odd-order elliptic prototype (strictly proper without modification)."""
    z, p, k = signal.ellip(order, rpass_db, rstop_db, wpass, analog=True, output='zpk')
    return np.asarray(p, dtype=np.complex128), np.asarray(z, dtype=np.complex128), complex(k)


def design(input_rate: int, output_rate: int, order: int, rpass_db: float,
           rstop_db: float, pass_hz: float, digits: int):
    if input_rate <= 0 or output_rate <= 0:
        raise SystemExit('rates must be positive')
    if order < 3:
        raise SystemExit('--order must be an integer >= 3')
    if pass_hz <= 0.0 or pass_hz >= 0.5 * min(input_rate, output_rate):
        raise SystemExit('--pass must be positive and below min(input_rate, output_rate) / 2')

    L, M = reduce_ratio(input_rate, output_rate)
    wpass = 2.0 * np.pi * pass_hz / input_rate
    even_modified = (order % 2 == 0)
    if even_modified:
        poles, zeros, gain = design_even_modified(order, rpass_db, rstop_db, wpass)
    else:
        poles, zeros, gain = design_odd(order, rpass_db, rstop_db, wpass)

    if len(zeros) >= len(poles):
        raise SystemExit('prototype is not strictly proper (would have a direct term)')

    upper = poles[poles.imag >= -1e-12].copy()
    upper[np.abs(upper.imag) < 1e-9] = upper[np.abs(upper.imag) < 1e-9].real
    upper = upper[np.argsort(upper.imag, kind='stable')]

    residues = np.empty(upper.size, dtype=np.complex128)
    for i, root in enumerate(upper):
        denom = 1.0 + 0.0j
        for pole in poles:
            if abs(pole - root) < 1e-9:
                continue
            denom *= root - pole
        num = np.prod(root - zeros) if zeros.size else 1.0 + 0.0j
        value = gain * num / denom
        if abs(root.imag) > 1e-9:
            value *= 2.0
        residues[i] = value

    pole_steps = np.exp(upper)
    if np.max(np.abs(pole_steps)) >= 1.0:
        raise SystemExit('discrete poles are not stable')

    phases = np.arange(L, dtype=np.float64)[:, None]
    phase_coeffs = residues[None, :] * np.exp(upper[None, :] * phases / float(L))

    freqs = np.linspace(0.0, input_rate, 65537)
    s = 1j * 2.0 * np.pi * freqs / input_rate
    num = np.ones_like(s, dtype=np.complex128)
    if zeros.size:
        num = np.prod(s[:, None] - zeros[None, :], axis=1)
    den = np.prod(s[:, None] - poles[None, :], axis=1)
    resp = gain * num / den
    db = 20.0 * np.log10(np.maximum(np.abs(resp), 1e-30))
    pass_band = db[freqs <= pass_hz]
    ripple_db = float(pass_band.max() - pass_band.min())
    stop_idx = np.where((freqs > pass_hz) & (db <= -rstop_db))[0]
    stop_hz = float(freqs[stop_idx[0]]) if stop_idx.size else float('nan')
    dc_gain = float(np.real(gain * (np.prod(-zeros) if zeros.size else 1.0) / np.prod(-poles)))

    return {
        'input_rate': input_rate,
        'output_rate': output_rate,
        'L': L,
        'M': M,
        'order': order,
        'even_modified': even_modified,
        'rpass_db': rpass_db,
        'rstop_db': rstop_db,
        'pass_hz': pass_hz,
        'ripple_db': ripple_db,
        'stop_hz': stop_hz,
        'dc_gain': dc_gain,
        'pole_steps': pole_steps,
        'phase_coeffs': phase_coeffs,
        'residues': residues,
        'roots': upper,
    }


def format_complex(value: complex, digits: int) -> str:
    def fmt(v: float) -> str:
        text = f'{float(v):.{digits}g}'
        if 'e' not in text and 'E' not in text and '.' not in text:
            text += '.0'
        return text
    return f'{{{fmt(value.real)}, {fmt(value.imag)}}}'


def format_complex_array(values, digits: int, per_line: int = 2) -> list[str]:
    lines = []
    flat = list(values)
    for start in range(0, len(flat), per_line):
        chunk = flat[start:start + per_line]
        lines.append('        ' + ', '.join(format_complex(v, digits) for v in chunk) + ',')
    return lines


def render_struct(d, name: str, digits: int) -> str:
    L, M = d['L'], d['M']
    pole_steps = d['pole_steps']
    phase_coeffs = d['phase_coeffs'].reshape(-1)
    proto_kind = 'even Mobius-modified' if d['even_modified'] else 'odd'
    info = (
        f'Elliptic N={d["order"]} ({proto_kind}) / Rp={d["rpass_db"]:g} dB / '
        f'Rs={d["rstop_db"]:g} dB / pass < {d["pass_hz"]:g} Hz @ {d["input_rate"]} Hz input; '
        f'L/M = {L}/{M} ({d["input_rate"]} -> {d["output_rate"]} Hz), '
        f'ripple {d["ripple_db"]:.4g} dB, stop edge {d["stop_hz"]:.6g} Hz, '
        f'DC {d["dc_gain"]:.7g}, {len(pole_steps)} states, '
        f'{"double" if d["double_kernel"] else "float"} kernel. '
        f'Generated by tools/holters_parker_fixed_coeff_gen.py.'
    )
    lines = [
        f'/// {info}',
        f'struct {name} {{',
        f'    static constexpr bool kUseDoubleKernel = {"true" if d["double_kernel"] else "false"};',
        f'    static constexpr std::size_t kL = {L};',
        f'    static constexpr std::size_t kM = {M};',
        f'    static constexpr std::array<std::complex<double>, {pole_steps.size}> kPoleSteps{{{{',
    ]
    lines += format_complex_array(pole_steps, digits)
    lines.append('    }};')
    lines.append(
        f'    static constexpr std::array<std::complex<double>, {phase_coeffs.size}> kPhaseCoeffs{{{{'
    )
    lines += format_complex_array(phase_coeffs, digits)
    lines.append('    }};')
    lines.append('};')
    return '\n'.join(lines) + '\n'


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--input-rate', type=int, default=None,
                        help='input sample rate in Hz (default: generate built-in presets)')
    parser.add_argument('--output-rate', type=int, default=None,
                        help='output sample rate in Hz')
    parser.add_argument('--name', default=None, help='generated C++ struct name')
    parser.add_argument('--order', type=int, default=15,
                        help='analog elliptic order (any integer >= 3; even uses Mobius modification)')
    parser.add_argument('--rpass', type=float, default=0.005, help='passband ripple in dB (default 0.005)')
    parser.add_argument('--rstop', type=float, default=120.0, help='stopband attenuation in dB (default 120)')
    parser.add_argument('--pass', dest='pass_hz', type=float, default=20000.0,
                        help='passband edge in Hz of the input rate (default 20000)')
    parser.add_argument('--double-kernel', action='store_true',
                        help='run the kernel state/output arithmetic in double (custom mode)')
    parser.add_argument('--digits', type=int, default=15, help='coefficient significant digits (default 15)')
    parser.add_argument('--out', default=DEFAULT_OUTPUT, help='output header path')
    args = parser.parse_args()

    if (args.input_rate is None) != (args.output_rate is None):
        parser.error('--input-rate and --output-rate must be given together')

    custom = args.input_rate is not None
    if custom:
        name = args.name or f'Elliptic{args.input_rate}To{args.output_rate}'
        presets = [(args.input_rate, args.output_rate, name, args.order, args.rpass,
                    args.rstop, args.pass_hz, args.double_kernel)]
    else:
        presets = []
        for input_rate, output_rate in DEFAULT_RATES:
            for tier, order, rpass, rstop, pass_hz, double_kernel in DEFAULT_TIERS:
                name = f'Elliptic{input_rate}To{output_rate}{tier}'
                presets.append((input_rate, output_rate, name, order, rpass, rstop,
                                pass_hz, double_kernel))

    structs = []
    for input_rate, output_rate, name, order, rpass, rstop, pass_hz, double_kernel in presets:
        d = design(input_rate, output_rate, order, rpass, rstop, pass_hz, args.digits)
        d['double_kernel'] = double_kernel
        print(f'[info] {name}: L={d["L"]} M={d["M"]} N={d["order"]} '
              f'{"even/Mobius" if d["even_modified"] else "odd"} '
              f'states={len(d["pole_steps"])} taps={d["phase_coeffs"].size} '
              f'ripple={d["ripple_db"]:.4g} dB stop_edge={d["stop_hz"]:.6g} Hz '
              f'DC={d["dc_gain"]:.7f} kernel={"double" if double_kernel else "float"}')
        structs.append(render_struct(d, name, args.digits))

    if not custom:
        structs.append('''
/// Default Best-tier aliases (kept for compatibility).
using Elliptic44100To48000 = Elliptic44100To48000Best;
using Elliptic48000To44100 = Elliptic48000To44100Best;
''')

    text = CONCEPT_TEMPLATE + '\n' + '\n'.join(structs) + '} // namespace qwqdsp_multirate::resample_iir_fixed_coeff\n'
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, 'w', encoding='utf-8', newline='\n') as f:
        f.write(text)
    print(f'[info] written to {args.out}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
