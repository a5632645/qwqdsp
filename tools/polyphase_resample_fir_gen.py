"""Generate compile-time coefficient sets for qwqdsp/multirate/polyphase_resample_fir.hpp.

A rational L/M resampler needs one lowpass prototype running at the high rate
L * fs_in. It is designed for a unity-DC response, with passband edge and
stopband edge given in Hz of that high rate. The class scales the prototype by
L internally, so the emitted coefficients are an ordinary unity-gain FIR.
Built-in quality presets use a Kaiser windowed sinc (needed for the very long
high-attenuation filters; scipy's dense Remez solver is impractical there);
custom single-struct mode still defaults to Remez and also supports Kaiser.

For resampling between fs_lo and fs_hi, both directions share the same
prototype when L * fs_in is equal (e.g. 160 * 44100 == 147 * 48000) and the
passband/stopband edges are chosen symmetrically around min(fs_in, fs_out) / 2.

The default run generates quality tiers (Fast/Medium/High/Best) for the
44.1 kHz <-> 48 kHz presets into
qwqdsp/include/qwqdsp/multirate/polyphase_resample_fir_coeff.hpp.

Usage:
  python tools/polyphase_resample_fir_gen.py
  python tools/polyphase_resample_fir_gen.py \
      --input-rate 44100 --output-rate 48000 --phase-taps 32 \
      --pass 18000 --stop 26100 --name Remez44100To48000

Dependencies: numpy, scipy.
"""
import argparse
from fractions import Fraction
import os

import numpy as np
import scipy.signal as signal

LIB_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFAULT_OUTPUT = os.path.join(LIB_ROOT, 'include', 'qwqdsp', 'multirate', 'polyphase_resample_fir_coeff.hpp')

# (tier, phase taps P, pass_hz, stop_hz, stopband attenuation dB, storage type, double kernel)
# These presets sit near libsoxr's LQ/MQ/HQ/VHQ quality levels.
DEFAULT_TIERS = (
    ('Fast', 61, 16000.0, 22500.0, 135.0, 'float', False),
    ('Medium', 63, 18000.0, 24000.0, 130.0, 'float', False),
    ('High', 98, 19500.0, 24000.0, 151.0, 'double', True),
    ('Best', 110, 19500.0, 24000.0, 169.0, 'double', True),
)
DEFAULT_RATES = ((44100, 48000), (48000, 44100))
DEFAULT_GRID_DENSITY = 20

CONCEPT_TEMPLATE = '''#pragma once
#include <array>
#include <concepts>
#include <cstddef>
#include <tuple>
#include <type_traits>

namespace qwqdsp_multirate::polyphase_resample_fir_coeff {
/**
 * @brief Compile-time coefficient set for PolyphaseResamplerFir.
 *
 * kL and kM are the rational rate conversion factors (output rate = input rate
 * * kL / kM, reduced). kCoeffs is the lowpass prototype at the high rate
 * kL * fs_in with unity DC gain and cutoff at min(1/kL, 1/kM) / 2 cycles per
 * prototype sample. Its length does not need to be a multiple of kL; missing
 * trailing taps are zero padded.
 */
template <class T>
concept CResampleFirCoeff = requires {
    { T::kL } -> std::convertible_to<std::size_t>;
    { T::kM } -> std::convertible_to<std::size_t>;
    typename std::remove_cvref_t<decltype(T::kCoeffs)>;
} && requires {
    requires (std::tuple_size_v<std::remove_cvref_t<decltype(T::kCoeffs)>> >= 1);
    { T::kCoeffs[0] } -> std::convertible_to<double>;
};
'''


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


def design_kaiser(taps: int, pass_hz: float, stop_hz: float, attenuation_db: float,
                  fs_proto: float):
    width = 2.0 * (stop_hz - pass_hz) / fs_proto  # normalized to Nyquist
    needed, beta = signal.kaiserord(attenuation_db, width)
    fc = 0.5 * (pass_hz + stop_hz) / fs_proto
    h = signal.firwin(taps, fc, window=('kaiser', beta), fs=1.0)
    h = 0.5 * (h + h[::-1])
    h /= np.sum(h)
    return h, int(needed), float(beta)


def response_stats(h: np.ndarray, fp: float, fst: float, worN: int = 1 << 18):
    w, resp = signal.freqz(h, worN=worN)
    x = w / (2.0 * np.pi)
    db = 20.0 * np.log10(np.abs(resp) + 1e-30)
    passband = db[x <= fp]
    stopband = db[x >= fst]
    return float(passband.max() - passband.min()), float(-stopband.max())


def format_float(value: float, digits: int, storage: str) -> str:
    text = f'{float(value):.{digits}g}'
    if 'e' not in text and 'E' not in text and '.' not in text:
        text += '.0'
    return text + ('f' if storage == 'float' else '')


def format_coeff_array(coeffs: np.ndarray, digits: int, storage: str,
                       per_line: int = 8) -> list[str]:
    lines = [f'    static constexpr std::array<{storage}, {coeffs.size}> kCoeffs{{']
    for start in range(0, coeffs.size, per_line):
        chunk = coeffs[start:start + per_line]
        lines.append('        ' + ', '.join(format_float(v, digits, storage) for v in chunk) + ',')
    lines.append('    };')
    return lines


def render_prototype(proto_name: str, doc: str, coeffs: np.ndarray, digits: int,
                     storage: str, double_kernel: bool) -> str:
    lines = [
        f'/// {doc}',
        f'struct {proto_name} {{',
        f'    static constexpr bool kUseDoubleKernel = {"true" if double_kernel else "false"};',
    ]
    lines += format_coeff_array(coeffs, digits, storage)
    lines.append('};')
    return '\n'.join(lines) + '\n'


def render_derived(name: str, proto_name: str, L: int, M: int, doc: str) -> str:
    lines = [
        f'/// {doc}',
        f'struct {name} : {proto_name} {{',
        f'    static constexpr std::size_t kL = {L};',
        f'    static constexpr std::size_t kM = {M};',
        '};',
    ]
    return '\n'.join(lines) + '\n'


def design_one(input_rate: int, output_rate: int, phase_taps: int, pass_hz: float,
               stop_hz: float, maxiter: int, grid_density: int, method: str,
               attenuation_db: float, storage: str):
    L, M = reduced_ratio(input_rate, output_rate)
    taps = L * phase_taps
    fs_proto = L * input_rate
    fp = pass_hz / fs_proto
    fst = stop_hz / fs_proto
    if not (0.0 < fp < fst < 0.5):
        raise SystemExit(
            f'invalid band edges: pass={pass_hz}Hz stop={stop_hz}Hz '
            f'(must satisfy 0 < fp < fst < 0.5 of prototype rate {fs_proto}Hz)'
        )
    info = ''
    if method == 'remez':
        h, used = design_remez(taps, fp, fst, maxiter, grid_density)
        info = f'Remez, grid {used}'
    elif method == 'kaiser':
        h, needed, beta = design_kaiser(taps, pass_hz, stop_hz, attenuation_db, fs_proto)
        if taps < needed:
            raise SystemExit(f'phase taps too small: taps={taps} < kaiserord need={needed}')
        info = f'Kaiser beta {beta:.4g}, target {attenuation_db:g} dB'
    else:
        raise SystemExit(f'unknown method: {method}')
    if storage == 'float':
        h = h.astype(np.float32).astype(np.float64)
    ripple_db, stop_db = response_stats(h, fp, fst)
    return {
        'L': L,
        'M': M,
        'taps': taps,
        'phase_taps': phase_taps,
        'pass_hz': pass_hz,
        'stop_hz': stop_hz,
        'ripple_db': ripple_db,
        'stop_db': stop_db,
        'designer': info,
        'coeffs': h,
    }


def make_info(d, name: str) -> str:
    return (
        f'{name}: L/M = {d["L"]}/{d["M"]}, {d["taps"]} prototype taps '
        f'({d["phase_taps"]} per phase), pass < {d["pass_hz"]:g} Hz, '
        f'stop > {d["stop_hz"]:g} Hz, ripple {d["ripple_db"]:.4g} dB, '
        f'stopband {d["stop_db"]:.4g} dB. '
        f'Generated by tools/polyphase_resample_fir_gen.py ({d["designer"]}).'
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--input-rate', type=int, default=None,
                        help='input sample rate in Hz (default: generate built-in presets)')
    parser.add_argument('--output-rate', type=int, default=None,
                        help='output sample rate in Hz')
    parser.add_argument('--phase-taps', type=int, default=32,
                        help='prototype taps per phase P, total taps = L * P (custom mode, default 32)')
    parser.add_argument('--pass', dest='pass_hz', type=float, default=None,
                        help='passband edge in Hz (custom mode, default 0.4 * min rate)')
    parser.add_argument('--stop', dest='stop_hz', type=float, default=None,
                        help='stopband edge in Hz (custom mode, default min rate - pass)')
    parser.add_argument('--name', default=None, help='generated C++ struct name (custom mode)')
    parser.add_argument('--prototype-name', default=None,
                        help='emit shared prototype in this struct and derive --name from it')
    parser.add_argument('--prototype-doc', default=None,
                        help='comment placed above --prototype-name')
    parser.add_argument('--grid-density', type=int, default=DEFAULT_GRID_DENSITY,
                        help='preferred Remez grid density (default 20)')
    parser.add_argument('--maxiter', type=int, default=100,
                        help='max Remez iterations (default 100)')
    parser.add_argument('--method', choices=['remez', 'kaiser'], default='remez',
                        help='design method for custom mode (default remez)')
    parser.add_argument('--attenuation', type=float, default=120.0,
                        help='Kaiser target stopband attenuation dB (default 120)')
    parser.add_argument('--digits', type=int, default=9,
                        help='significant digits in emitted float literals (default 9)')
    parser.add_argument('--out', default=DEFAULT_OUTPUT,
                        help='output header path for built-in presets')
    args = parser.parse_args()

    if (args.input_rate is None) != (args.output_rate is None):
        parser.error('--input-rate and --output-rate must be given together')
    if args.phase_taps < 1:
        raise SystemExit('--phase-taps must be >= 1')

    if args.input_rate is not None:
        input_rate, output_rate = args.input_rate, args.output_rate
        if input_rate <= 0 or output_rate <= 0:
            raise SystemExit('rates must be positive')
        L, M = reduced_ratio(input_rate, output_rate)
        fs_min = min(input_rate, output_rate)
        pass_hz = args.pass_hz if args.pass_hz is not None else 0.4 * fs_min
        stop_hz = args.stop_hz if args.stop_hz is not None else fs_min - pass_hz
        name = args.name or f'Remez{input_rate}To{output_rate}'
        d = design_one(input_rate, output_rate, args.phase_taps, pass_hz, stop_hz,
                       args.maxiter, args.grid_density, args.method, args.attenuation, 'float')
        info = make_info(d, name)
        print(f'[info] {name}: L={L} M={M} taps={d["taps"]} pass={pass_hz:g}Hz '
              f'stop={stop_hz:g}Hz ripple={d["ripple_db"]:.4g}dB '
              f'stopband={d["stop_db"]:.4g}dB ({d["designer"]})')
        print()
        if args.prototype_name:
            proto_doc = args.prototype_doc or info
            text = render_prototype(args.prototype_name, proto_doc, d['coeffs'], args.digits, 'float', False)
            text += render_derived(name, args.prototype_name, L, M, info)
        else:
            lines = [f'/// {info}', f'struct {name} {{',
                     f'    static constexpr std::size_t kL = {L};',
                     f'    static constexpr std::size_t kM = {M};']
            lines += format_coeff_array(d['coeffs'], args.digits, 'float')
            lines.append('};')
            text = '\n'.join(lines) + '\n'
        print(text)
        print('Paste the struct into qwqdsp_multirate::polyphase_resample_fir_coeff and use '
              'PolyphaseResamplerFir<T, CoeffName>.')
        return 0

    # Built-in quality presets for 44.1 kHz <-> 48 kHz.
    structs = []
    for tier, phase_taps, pass_hz, stop_hz, attenuation_db, storage, double_kernel in DEFAULT_TIERS:
        input_rate, output_rate = DEFAULT_RATES[0]
        L, M = reduced_ratio(input_rate, output_rate)
        d = design_one(input_rate, output_rate, phase_taps, pass_hz, stop_hz,
                       args.maxiter, args.grid_density, 'kaiser', attenuation_db, storage)
        digits = 16 if storage == 'double' else 9
        proto_name = f'Prototype44100To48000{tier}'
        proto_doc = (
            f'Shared 44.1 kHz <-> 48 kHz {tier} prototype: L/M = 160/147, '
            f'{d["taps"]} taps ({phase_taps} per phase), pass < {pass_hz:g} Hz, '
            f'stop > {stop_hz:g} Hz, ripple {d["ripple_db"]:.4g} dB, '
            f'stopband {d["stop_db"]:.4g} dB. {d["designer"]}.'
        )
        print(f'[info] {tier}: taps={d["taps"]} pass={pass_hz:g}Hz stop={stop_hz:g}Hz '
              f'ripple={d["ripple_db"]:.4g}dB stopband={d["stop_db"]:.4g}dB '
              f'{storage} coeffs, double kernel={double_kernel}')
        structs.append(render_prototype(proto_name, proto_doc, d['coeffs'], digits,
                                        storage, double_kernel))
        structs.append(render_derived(
            f'Kaiser44100To48000{tier}', proto_name, 160, 147,
            f'160/147 ({tier}) direction using {proto_name}.'))
        # Reverse direction uses the same high-rate prototype: 147 * 48000 == 160 * 44100.
        structs.append(render_derived(
            f'Kaiser48000To44100{tier}', proto_name, 147, 160,
            f'147/160 ({tier}) direction using {proto_name}.'))
    structs.append('''
/// Default High-tier aliases (kept for compatibility).
using Kaiser44100To48000 = Kaiser44100To48000High;
using Kaiser48000To44100 = Kaiser48000To44100High;
using Remez44100To48000 = Kaiser44100To48000High;
using Remez48000To44100 = Kaiser48000To44100High;
using Prototype44100To48000 = Prototype44100To48000High;
using Remez44100To48000Fast = Kaiser44100To48000Fast;
using Remez44100To48000Medium = Kaiser44100To48000Medium;
using Remez44100To48000High = Kaiser44100To48000High;
using Remez44100To48000Best = Kaiser44100To48000Best;
using Remez48000To44100Fast = Kaiser48000To44100Fast;
using Remez48000To44100Medium = Kaiser48000To44100Medium;
using Remez48000To44100High = Kaiser48000To44100High;
using Remez48000To44100Best = Kaiser48000To44100Best;
''')
    text = CONCEPT_TEMPLATE + '\n' + '\n'.join(structs) + (
        '} // namespace qwqdsp_multirate::polyphase_resample_fir_coeff\n')
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, 'w', encoding='utf-8', newline='\n') as f:
        f.write(text)
    print(f'[info] written to {args.out}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
