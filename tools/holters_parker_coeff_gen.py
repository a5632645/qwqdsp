"""Generate qwqdsp/multirate/resample_coeffs.h.

Designs the analog prototype filters used by the Holters-Parker resampler,
converts them to parallel first-order sections (poles/residues), and writes the
compile-time coefficient structs.

Usage:
  python tools/holters_parker_coeff_gen.py
  python tools/holters_parker_coeff_gen.py --output path/to/resample_coeffs.h

Dependencies: numpy, scipy.
"""
import argparse
import os

import numpy as np
import scipy.signal


LIB_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFAULT_OUTPUT = os.path.join(LIB_ROOT, 'include', 'qwqdsp', 'multirate', 'resample_coeffs.h')


def ResidueParts(b, a):
    residue_coeffs, residue_poles, residue_direct = scipy.signal.residue(b, a)
    if len(residue_direct) > 0:
        raise RuntimeError(f'无法处理滤波器系数,拥有非一阶滤波器残差 {residue_direct}')

    real_indices = np.where(np.abs(residue_poles.imag) < 1e-6)
    real_poles = residue_poles[real_indices]
    complex_indices = np.where(residue_poles.imag >= 1e-6)
    complex_poles = residue_poles[complex_indices]

    real_coeffs_direct = residue_coeffs[real_indices] * 1
    # doubled since we're only using one and taking the real part
    complex_coeffs_direct = residue_coeffs[complex_indices] * 2
    return real_poles, complex_poles, real_coeffs_direct, complex_coeffs_direct


def DesignElliptic(fpass, fstop, rpass, rstop, name):
    order, wn = scipy.signal.ellipord(fpass, fstop, rpass, rstop, True)
    b, a = scipy.signal.ellip(order, rpass, rstop, wn, analog=True)
    w, mag, _ = scipy.signal.bode(scipy.signal.TransferFunction(b, a), n=32768 * 16)

    idx = np.where(mag < -rstop)[0][0]
    fstop = w[idx]

    real_poles, complex_poles, real_coeffs, complex_coeffs = ResidueParts(b, a)
    return (
        fpass,
        fstop,
        order,
        real_coeffs,
        real_poles,
        complex_coeffs,
        complex_poles,
        name,
    )


def DesignChebyshev1(fpass, fstop, rpass, rstop, name):
    order, wn = scipy.signal.cheb1ord(fpass, fstop, rpass, rstop, True)
    # Avoid an even-order Chebyshev-I prototype: its DC gain is not 1.
    if order % 2 == 0:
        order += 1
    b, a = scipy.signal.cheby1(order, rpass, wn, analog=True)
    w, mag, _ = scipy.signal.bode(scipy.signal.TransferFunction(b, a), n=32768 * 16)

    idx = np.where(mag < -rstop)[0][0]
    fstop = w[idx]

    real_poles, complex_poles, real_coeffs, complex_coeffs = ResidueParts(b, a)
    return (
        fpass,
        fstop,
        order,
        real_coeffs,
        real_poles,
        complex_coeffs,
        complex_poles,
        name,
    )


def GenerateHeader():
    presets = [
        DesignElliptic(20000 * np.pi / 25000, np.pi, 0.1, 97.5, 'Fast'),
        DesignElliptic(20000 * np.pi / 21700, np.pi, 0.1, 200, 'Best'),
        DesignChebyshev1(20000 * np.pi / 23000, np.pi, 0.1, 120, 'Median'),
    ]

    output_code = """#pragma once
#include <array>
#include <complex>

namespace qwqdsp_multirate::coeff{"""
    for (
        fpass,
        fstop,
        order,
        real_coeffs,
        real_poles,
        complex_coeffs,
        complex_poles,
        name,
    ) in presets:
        cppCode = """
template<typename Sample>
struct %sCoeffs {
\tusing TSample = Sample;
\tstatic constexpr size_t complexCount = %i;
\tstatic constexpr size_t realCount = %i;
\tstatic constexpr size_t filterOrder = %i;
\tstatic constexpr Sample fpass = Sample(%f);
\tstatic constexpr Sample fstop = Sample(%f);
\tstatic constexpr std::array<std::complex<Sample>, complexCount> complexPoles{{
\t\t%s
\t}};
\tstatic constexpr std::array<Sample, realCount> realPoles{{
\t\t%s
\t}};
\t// Coeffs for direct bandlimited synthesis of a polynomial-segment waveform
\tstatic constexpr std::array<std::complex<Sample>, complexCount> complexCoeffsDirect{{
\t\t%s
\t}};
\tstatic constexpr std::array<Sample, realCount> realCoeffsDirect{{
\t\t%s
\t}};
};
\t""" % (
            name,
            len(complex_poles),
            len(real_poles),
            order,
            fpass,
            fstop,
            ",\n\t\t".join(
                [
                    "{Sample(%s), Sample(%s)}" % (p.real.astype(str), p.imag.astype(str))
                    for p in complex_poles
                ]
            ),
            ",\n\t\t".join(["Sample(%s)" % (p.real.astype(str)) for p in real_poles]),
            ",\n\t\t".join(
                [
                    "{Sample(%s), Sample(%s)}" % (p.real.astype(str), p.imag.astype(str))
                    for p in complex_coeffs
                ]
            ),
            ",\n\t\t".join(["Sample(%s)" % (p.real.astype(str)) for p in real_coeffs]),
        )
        output_code += cppCode

    output_code += '}\n'
    return output_code


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--output', default=DEFAULT_OUTPUT,
                        help='output header path (default: include/qwqdsp/multirate/resample_coeffs.h)')
    args = parser.parse_args()

    output_code = GenerateHeader()
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    with open(args.output, 'w', encoding='utf-8', newline='\n') as file:
        file.write(output_code)


if __name__ == '__main__':
    main()
