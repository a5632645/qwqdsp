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

The default run generates the 44.1 kHz <-> 48 kHz presets into
qwqdsp/include/qwqdsp/multirate/resample_iir_fixed_coeff.hpp.

Usage:
  python tools/holters_parker_fixed_coeff_gen.py
  python tools/holters_parker_fixed_coeff_gen.py \
      --input-rate 48000 --output-rate 44100 --name Elliptic48000To44100 --out coeff.hpp

Dependencies: numpy, scipy.
"""
import argparse
from fractions import Fraction
import os

import numpy as np
import scipy.signal as signal

LIB_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFAULT_OUTPUT = os.path.join(LIB_ROOT, 'include', 'qwqdsp', 'multirate', 'resample_iir_fixed_coeff.hpp')

DEFAULT_PRESETS = (
    (44100, 48000, 'Elliptic44100To48000'),
    (48000, 44100, 'Elliptic48000To44100'),
)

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


def design(input_rate: int, output_rate: int, order: int, rpass_db: float,
           rstop_db: float, pass_hz: float, digits: int):
    if input_rate <= 0 or output_rate <= 0:
        raise SystemExit('rates must be positive')
    if order < 3 or order % 2 == 0:
        raise SystemExit('--order must be an odd integer >= 3 (strictly proper prototype)')
    if pass_hz <= 0.0 or pass_hz >= 0.5 * min(input_rate, output_rate):
        raise SystemExit('--pass must be positive and below min(input_rate, output_rate) / 2')

    L, M = reduce_ratio(input_rate, output_rate)
    wpass = 2.0 * np.pi * pass_hz / input_rate
    z, p, k = signal.ellip(order, rpass_db, rstop_db, wpass, analog=True, output='zpk')
    if len(z) >= len(p):
        raise SystemExit('prototype is not strictly proper')

    roots = p[p.imag >= 0.0].copy()
    roots[np.abs(roots.imag) < 1e-12] = roots[np.abs(roots.imag) < 1e-12].real
    roots = roots[np.argsort(roots.imag, kind='stable')]

    residues = np.empty(roots.size, dtype=np.complex128)
    for i, root in enumerate(roots):
        denom = 1.0 + 0.0j
        for pole in p:
            if abs(pole - root) < 1e-12:
                continue
            denom *= root - pole
        value = k * np.prod(root - z) / denom
        if abs(root.imag) > 1e-12:
            value *= 2.0
        residues[i] = value

    pole_steps = np.exp(roots)
    if np.max(np.abs(pole_steps)) >= 1.0:
        raise SystemExit('discrete poles are not stable')

    phases = np.arange(L, dtype=np.float64)[:, None]
    phase_coeffs = residues[None, :] * np.exp(roots[None, :] * phases / float(L))

    b, a = signal.zpk2tf(z, p, k)
    w = 2.0 * np.pi * np.linspace(0.0, input_rate, 65537) / input_rate
    _, resp = signal.freqs(b, a, worN=w)
    freqs = w * input_rate / (2.0 * np.pi)
    db = 20.0 * np.log10(np.maximum(np.abs(resp), 1e-30))
    pass_band = db[freqs <= pass_hz]
    ripple_db = float(pass_band.max() - pass_band.min())
    stop_idx = np.where(db <= -rstop_db)[0]
    stop_hz = float(freqs[stop_idx[0]]) if stop_idx.size else float('nan')

    return {
        'input_rate': input_rate,
        'output_rate': output_rate,
        'L': L,
        'M': M,
        'order': order,
        'rpass_db': rpass_db,
        'rstop_db': rstop_db,
        'pass_hz': pass_hz,
        'ripple_db': ripple_db,
        'stop_hz': stop_hz,
        'pole_steps': pole_steps,
        'phase_coeffs': phase_coeffs,
        'residues': residues,
        'roots': roots,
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
    info = (
        f'Elliptic N={d["order"]} / Rp={d["rpass_db"]:g} dB / Rs={d["rstop_db"]:g} dB / '
        f'pass < {d["pass_hz"]:g} Hz @ {d["input_rate"]} Hz input; '
        f'L/M = {L}/{M} ({d["input_rate"]} -> {d["output_rate"]} Hz), '
        f'ripple {d["ripple_db"]:.4g} dB, stop edge {d["stop_hz"]:.6g} Hz. '
        f'Generated by tools/holters_parker_fixed_coeff_gen.py.'
    )
    lines = [
        f'/// {info}',
        f'struct {name} {{',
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
    parser.add_argument('--order', type=int, default=15, help='analog elliptic order (odd, default 15)')
    parser.add_argument('--rpass', type=float, default=0.005, help='passband ripple in dB (default 0.005)')
    parser.add_argument('--rstop', type=float, default=120.0, help='stopband attenuation in dB (default 120)')
    parser.add_argument('--pass', dest='pass_hz', type=float, default=20000.0,
                        help='passband edge in Hz of the input rate (default 20000)')
    parser.add_argument('--digits', type=int, default=12, help='coefficient significant digits (default 12)')
    parser.add_argument('--out', default=DEFAULT_OUTPUT, help='output header path')
    args = parser.parse_args()

    if (args.input_rate is None) != (args.output_rate is None):
        parser.error('--input-rate and --output-rate must be given together')

    if args.input_rate is None:
        presets = [(inp, out, name) for inp, out, name in DEFAULT_PRESETS]
    else:
        name = args.name or f'Elliptic{args.input_rate}To{args.output_rate}'
        presets = [(args.input_rate, args.output_rate, name)]

    structs = []
    for input_rate, output_rate, name in presets:
        d = design(input_rate, output_rate, args.order, args.rpass, args.rstop, args.pass_hz, args.digits)
        print(f'[info] {name}: L={d["L"]} M={d["M"]} poles={len(d["pole_steps"])} '
              f'taps={d["phase_coeffs"].size} ripple={d["ripple_db"]:.4g} dB '
              f'stop_edge={d["stop_hz"]:.6g} Hz')
        structs.append(render_struct(d, name, args.digits))

    text = CONCEPT_TEMPLATE + '\n' + '\n'.join(structs) + '} // namespace qwqdsp_multirate::resample_iir_fixed_coeff\n'
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, 'w', encoding='utf-8', newline='\n') as f:
        f.write(text)
    print(f'[info] written to {args.out}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
