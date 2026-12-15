"""Generate compile-time halfband FIR presets for qwqdsp/multirate/oversample.hpp.

A standard symmetric lowpass is designed with the Remez exchange algorithm
(scipy.signal.remez) with cutoff 0.25 (of the 2x oversampled rate), then reduced
to its exact halfband structure: the center tap is fixed at 0.5, all other even
taps are zero, and only the first half of the symmetric odd taps is stored.

Transition width is specified as a fraction of the 2x oversampled rate. The
usable passband edge is 0.25 - transition/2 of the 2x rate, i.e. 0.5 - transition
of the input Nyquist band.

Usage:
  python tools/oversample_gen.py
  python tools/oversample_gen.py --taps 65 --transition 0.075 --name RemezN65Tw075

Dependencies: numpy, scipy.
"""
import argparse

import numpy as np
import scipy.signal as signal

DEFAULT_PRESETS = (
    (41, 0.12, 'RemezN41Tw12'),
    (49, 0.10, 'RemezN49Tw10'),
    (65, 0.075, 'RemezN65Tw075'),
    (81, 0.075, 'RemezN81Tw075'),
    (97, 0.05, 'RemezN97Tw05'),
    (97, 0.075, 'RemezN97Tw075'),
)


def design(taps: int, transition: float):
    if taps < 5 or taps % 4 != 1:
        raise SystemExit('taps must be 4*M + 1 with M >= 1')
    if not 0.0 < transition < 0.5:
        raise SystemExit('transition must be in (0, 0.5)')

    fp = 0.25 - transition / 2.0
    fs = 0.25 + transition / 2.0
    h = signal.remez(
        taps,
        [0.0, fp, fs, 0.5],
        [1.0, 0.0],
        weight=[1.0, 1.0],
        fs=1.0,
        maxiter=200,
        grid_density=64,
    )

    m = (taps - 1) // 4
    odd = np.array([
        0.5 * (h[2 * j + 1] + h[taps - 1 - (2 * j + 1)])
        for j in range(m)
    ])

    full = np.zeros(taps)
    full[taps // 2] = 0.5
    for j in range(m):
        full[2 * j + 1] = odd[j]
        full[taps - 1 - (2 * j + 1)] = odd[j]

    w, resp = signal.freqz(full, worN=1 << 18)
    db = 20.0 * np.log10(np.abs(resp) + 1e-15)
    x = w / np.pi
    passband = x <= fp / 0.5
    stopband = x >= fs / 0.5
    ripple_db = float(db[passband].max() - db[passband].min())
    stopband_db = float(-db[stopband].max())
    return odd, ripple_db, stopband_db


def format_struct(name: str, taps: int, transition: float, odd, ripple_db: float, stopband_db: float) -> str:
    lines = [
        f'/// {taps} taps, transition width {transition:g} (of the 2x rate), '
        f'passband ripple {ripple_db:.4g} dB, stopband {stopband_db:.4g} dB.',
        f'struct {name} {{',
        f'    static constexpr std::array<double, {odd.size}> kOddCoeffs{{',
    ]
    for value in odd:
        lines.append(f'        {value:.17g},')
    lines.append('    };')
    lines.append('};')
    return '\n'.join(lines)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--taps', type=int, help='filter length, must be 4*M + 1')
    parser.add_argument('--transition', type=float, help='transition width / 2x sample rate')
    parser.add_argument('--name', help='C++ struct name')
    args = parser.parse_args()

    if args.taps is None:
        presets = DEFAULT_PRESETS
    else:
        if args.transition is None or args.name is None:
            parser.error('--taps, --transition and --name must be given together')
        presets = ((args.taps, args.transition, args.name),)

    for i, (taps, transition, name) in enumerate(presets):
        odd, ripple_db, stopband_db = design(taps, transition)
        if i:
            print()
        print(format_struct(name, taps, transition, odd, ripple_db, stopband_db))


if __name__ == '__main__':
    main()
