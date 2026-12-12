"""Regenerate spring_fdn_coeffs.hpp with NumPy and SciPy."""
from pathlib import Path
import numpy as np
from scipy import signal
from scipy.optimize import least_squares

fs = 48000
omega = np.linspace(0, np.pi, 4097)
z = np.exp(1j * omega)


def prototype(corner, reflection):
    stretch = fs / (2 * corner)
    delay = round(stretch) - 1
    frac = stretch - delay
    w = np.pi * corner / fs
    c = np.sin((1 - frac) * w) / np.sin((1 + frac) * w)
    a = np.zeros(delay + 2)
    a[:2] = [1, c]
    a[-2:] = [reflection * c, reflection]
    return a


def fit(a, counts, initial, wide=False):
    _, target = signal.group_delay((a[::-1], a), w=omega)
    target *= sum(counts) * 2 if not wide else 189
    if not wide:
        target /= len(a) - 1
    else:
        target += 1

    def pairs(x):
        for u, v in x.reshape(-1, 2):
            if wide:
                yield u, v
            else:
                p = u * np.exp(1j * v)
                yield p, p.conjugate()

    def residual(x):
        delay = np.zeros_like(target)
        for count, pair in zip(counts, pairs(x)):
            for p in pair:
                delay += count * (1 - abs(p)**2) / abs(z - p)**2
        return delay - target

    bounds = (-0.99, 0.99) if wide else ([0, 1e-5] * 3, [0.99, np.pi - 1e-5] * 3)
    result = least_squares(residual, initial, bounds=bounds)
    error = max(abs(result.fun))
    print('Peak group delay error (samples)', error)
    if not result.success or error > 0.001:
        raise RuntimeError(result.message)
    for count, (p, q) in zip(counts, pairs(result.x)):
        yield f'    {{{count}, {-(p + q).real:.17g}, {(p*q).real:.17g}}},'


lines = ['#pragma once', '']
for i, (corner, reflection, stages) in enumerate([(4300, .62, 100), (4275, .63, 100), (4980, .69, 318), (0, 0, 189)]):
    lines.append(f'static constexpr Group kBranch{i}[] = {{')
    if corner:
        counts = [stages, stages, stages if i < 2 else stages // 2]
        angles = [.56, 1.65, 2.67] if i < 2 else [.65, 1.93, 3.13]
        lines.extend(fit(prototype(corner, reflection), counts, np.column_stack(([.9]*3, angles)).flatten()))
    else:
        lines.extend(fit(np.array([1., -.34]), [94, 1], [.32, .36, .33, .01], True))
    lines.append('};')
Path(__file__).with_name('spring_fdn_coeffs.hpp').write_text('\n'.join(lines) + '\n')
