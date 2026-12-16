"""Generate compile-time coefficient sets for qwqdsp/multirate/polyphase_resample_fir.hpp.

A rational L/M resampler needs one lowpass prototype running at the high rate
L * fs_in. It is designed with the Remez exchange algorithm (scipy.signal.remez)
for a unity-DC response, with passband edge and stopband edge given in Hz of that
high rate. The class scales the prototype by L internally, so the emitted
coefficients are an ordinary unity-gain FIR.

For resampling between fs_lo and fs_hi, both directions share the same
prototype when L * fs_in is equal (e.g. 160 * 44100 == 147 * 48000) and the
passband/stopband edges are chosen symmetrically around min(fs_in, fs_out) / 2.

Usage:
  python tools/polyphase_resample_fir_gen.py
  python tools/polyphase_resample_fir_gen.py \
      --input-rate 44100 --output-rate 48000 --phase-taps 32 \
      --pass 18000 --stop 26100 --name Remez44100To48000

Dependencies: numpy, scipy.
"""
import argparse
from fractions import Fraction

import numpy as np
import scipy.signal as signal

DEFAULT_INPUT_RATE = 44100
DEFAULT_OUTPUT_RATE = 48000
DEFAULT_PHASE_TAPS = 32
DEFAULT_GRID_DENSITY = 20


def reduced_ratio(input_rate: int, output_rate: int) -> tuple[int, int]:
    ratio = Fraction(output_rate, input_rate)
    return ratio.numerator, ratio.denominator


def design_remez(taps: int, fp: float, fst: float, maxiter: int, grid_density: int):
    last_err = None
    grid_densities = []
    for gd in (grid_density, 20, 16, 24, 12, 8):
        if gd not in grid_densities:
            grid_densities.append(gd)
    for gd in grid_densities:
        try:
            h = signal.remez(
                taps,
                [0.0, fp, fst, 0.5],
                [1.0, 0.0],
                fs=1.0,
                maxiter=maxiter,
                grid_density=gd,
            )
            return h, gd
        except Exception as exc:  # scipy raises ValueError on some grid sizes
            last_err = exc
    raise SystemExit(f'Remez design failed for all grid densities: {last_err}')


def response_stats(h: np.ndarray, fp: float, fst: float, worN: int = 1 << 18):
    w, resp = signal.freqz(h, worN=worN)
    x = w / (2.0 * np.pi)
    db = 20.0 * np.log10(np.abs(resp) + 1e-30)
    passband = db[x <= fp]
    stopband = db[x >= fst]
    return float(passband.max() - passband.min()), float(-stopband.max())


def format_float(value: float, digits: int) -> str:
    text = f'{float(value):.{digits}g}'
    if 'e' not in text and 'E' not in text and '.' not in text:
        text += '.0'
    return text + 'f'


def format_coeff_array(coeffs: np.ndarray, digits: int, per_line: int = 8) -> list[str]:
    lines = [f'    static constexpr std::array<float, {coeffs.size}> kCoeffs{{']
    for start in range(0, coeffs.size, per_line):
        chunk = coeffs[start:start + per_line]
        lines.append('        ' + ', '.join(format_float(v, digits) for v in chunk) + ',')
    lines.append('    };')
    return lines


def render_struct(name: str, L: int, M: int, coeffs: np.ndarray, info: str,
                  prototype_name: str | None, prototype_doc: str | None,
                  digits: int) -> str:
    lines = []
    if prototype_name is not None:
        lines.append(f'/// {prototype_doc}')
        lines.append(f'struct {prototype_name} {{')
        lines += format_coeff_array(coeffs, digits)
        lines.append('};')
        lines.append(f'/// {info}')
        lines.append(f'struct {name} : {prototype_name} {{')
        lines.append(f'    static constexpr std::size_t kL = {L};')
        lines.append(f'    static constexpr std::size_t kM = {M};')
        lines.append('};')
    else:
        lines.append(f'/// {info}')
        lines.append(f'struct {name} {{')
        lines.append(f'    static constexpr std::size_t kL = {L};')
        lines.append(f'    static constexpr std::size_t kM = {M};')
        lines += format_coeff_array(coeffs, digits)
        lines.append('};')
    return '\n'.join(lines) + '\n'


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--input-rate', type=int, default=DEFAULT_INPUT_RATE,
                        help='input sample rate in Hz (default 44100)')
    parser.add_argument('--output-rate', type=int, default=DEFAULT_OUTPUT_RATE,
                        help='output sample rate in Hz (default 48000)')
    parser.add_argument('--phase-taps', type=int, default=DEFAULT_PHASE_TAPS,
                        help='prototype taps per phase P, total taps = L * P (default 32)')
    parser.add_argument('--pass', dest='pass_hz', type=float, default=None,
                        help='passband edge in Hz (default 0.4 * min rate)')
    parser.add_argument('--stop', dest='stop_hz', type=float, default=None,
                        help='stopband edge in Hz (default min rate - pass)')
    parser.add_argument('--name', default=None, help='generated C++ struct name')
    parser.add_argument('--prototype-name', default=None,
                        help='emit shared prototype in this struct and derive --name from it')
    parser.add_argument('--prototype-doc', default=None,
                        help='comment placed above --prototype-name')
    parser.add_argument('--grid-density', type=int, default=DEFAULT_GRID_DENSITY,
                        help='preferred Remez grid density (default 20)')
    parser.add_argument('--maxiter', type=int, default=100,
                        help='max Remez iterations (default 100)')
    parser.add_argument('--digits', type=int, default=9,
                        help='significant digits in emitted float literals (default 9)')
    args = parser.parse_args()

    if args.input_rate <= 0 or args.output_rate <= 0:
        raise SystemExit('rates must be positive')
    if args.phase_taps < 1:
        raise SystemExit('--phase-taps must be >= 1')

    L, M = reduced_ratio(args.input_rate, args.output_rate)
    taps = L * args.phase_taps
    fs_min = min(args.input_rate, args.output_rate)
    fs_proto = L * args.input_rate

    pass_hz = args.pass_hz if args.pass_hz is not None else 0.4 * fs_min
    stop_hz = args.stop_hz if args.stop_hz is not None else fs_min - pass_hz
    fp = pass_hz / fs_proto
    fst = stop_hz / fs_proto
    if not (0.0 < fp < fst < 0.5):
        raise SystemExit(
            f'invalid band edges: pass={pass_hz}Hz stop={stop_hz}Hz '
            f'(must satisfy 0 < fp < fst < 0.5 of prototype rate {fs_proto}Hz)'
        )

    name = args.name or f'Remez{args.input_rate}To{args.output_rate}'

    h, grid_density = design_remez(taps, fp, fst, args.maxiter, args.grid_density)
    h = 0.5 * (h + h[::-1])
    h /= np.sum(h)

    h32 = h.astype(np.float32).astype(np.float64)
    ripple_db, stop_db = response_stats(h32, fp, fst)
    info = (
        f'{L}/{M} resampler, {taps} prototype taps ({args.phase_taps} per phase), '
        f'pass < {pass_hz:g} Hz, stop > {stop_hz:g} Hz, '
        f'ripple {ripple_db:.4g} dB, stopband {stop_db:.4g} dB. '
        f'Generated by tools/polyphase_resample_fir_gen.py (Remez, grid {grid_density}).'
    )

    prototype_doc = args.prototype_doc or info
    text = render_struct(name, L, M, h32, info, args.prototype_name, prototype_doc, args.digits)

    print(f'[info] L={L} M={M} taps={taps} pass={pass_hz:g}Hz stop={stop_hz:g}Hz '
          f'ripple={ripple_db:.4g}dB stopband={stop_db:.4g}dB grid={grid_density}')
    print()
    print(text)
    print('Paste the struct into qwqdsp_multirate::polyphase_resample_fir_coeff and use '
          'PolyphaseResamplerFir<T, CoeffName>.')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
