import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import windows
from scipy.optimize import brentq

N = 1024
M = 512
a = .5
t = (np.arange(N) - (N - 1) / 2) / N
u = np.arange(N * M // 2 + 1) / M
sign = (-1.)**np.arange(N)
rng = np.random.default_rng(42)
noise = rng.standard_normal((4096, N)) * np.exp(-2j * np.pi * 64 * t)
phases = np.exp(2j * np.pi * np.arange(360) / 360)
grid = np.arange(-1., 1.001, .01)
tones = np.exp(2j * np.pi * np.outer(grid, t))


def Pair(w):
    w = w / w.sum()
    q = sign * np.cumsum(sign * w)
    if abs(q[-1]) > 1e-12:
        raise ValueError('Window must have a Nyquist zero')
    return w, 1j * (2 * q - w) / np.tan(np.pi * a / N)


def Db(x):
    return 10 * np.log10(np.maximum(x, 1e-16))


def Response(w, b):
    h, d = np.fft.ifft([w, b], N * M, axis=1)[:, :len(u)] * (N * M)
    np.testing.assert_allclose(d * np.cos(np.pi * u / N) * np.tan(np.pi * a / N),
                               h * np.sin(np.pi * u / N),
                               atol=2e-12)
    p = abs(h)**2 - abs(d)**2
    assert p[M // 2:].max() < 1e-11
    return p


def Width(w, b):

    def Half(x):
        h, d = np.exp(2j * np.pi * x * t) @ np.array([w, b]).T
        return abs(h)**2 - abs(d)**2 - .5

    return 2 * brentq(Half, 0, a)


def Dip(w, b, dist):
    plus, minus = [
        tones @ (np.exp(2j * np.pi * x * t)[:, None] * np.stack([w, b], axis=1))
        for x in [dist / 2, -dist / 2]
    ]
    h, d = (plus[:, None, :] + minus[:, None, :] * phases[None, :, None]).T
    p = np.maximum(0, abs(h)**2 - abs(d)**2)
    k = round(dist * 50)
    side = np.minimum(p[:, 100 - k], p[:, 100 + k])
    return np.mean(p[:, 100] < .5 * side)


fig, ax = plt.subplots(1, 2, figsize=(11, 4.6), layout='constrained')
print('window  width  outside_dB  noise_dB  B/H_rms  dip_1  dip_1.5  dip_2  tone_survival')
for name, win in [('PaperNC', None), ('Rect', np.ones(N)), ('Hamming', windows.hamming(N)),
                  ('Hann', windows.hann(N, sym=False)), ('SymHann', windows.hann(N)),
                  ('Blackman', windows.blackman(N)), ('BH4', windows.blackmanharris(N)),
                  ('Kaiser8', windows.kaiser(N, 8)), ('Tukey', windows.tukey(N, .5)),
                  ('SmoothHam', np.convolve(windows.hamming(N - 1), [.5, .5]))]:
    if win is None:
        w = np.cos(np.pi * t)
        b = 1j * np.sin(np.pi * t) / w.sum()
        w /= w.sum()
        h0, d0 = np.fft.ifft([w, b], N * M, axis=1)[:, :len(u)] * (N * M)
        p = abs(h0)**2 - abs(d0)**2
    else:
        w, b = Pair(win)
        p = Response(w, b)
    h, d = noise @ w, noise @ b
    ratio = np.linalg.norm(b) / np.linalg.norm(w)
    print(
        name,
        *(f'{x:.5g}' for x in [
            Width(w, b),
            Db(p[M // 2:].max()),
            Db(np.maximum(0,
                          abs(h)**2 - abs(d)**2).mean()), ratio, *[Dip(w, b, x) for x in (1, 1.5, 2)],
            np.mean(abs(h + .1) > abs(d))
        ]))
    if name == 'Hann':
        np.testing.assert_allclose(b,
                                   1j * np.sin(2 * np.pi * np.arange(N) / N) / N * np.tan(np.pi / N) /
                                   np.tan(np.pi * a / N),
                                   atol=1e-11)
    if name in ('Hann', 'Blackman', 'BH4', 'Tukey', 'SmoothHam'):
        ax[0].plot(u[:257], p[:257], label=name)
        ax[1].plot(t, b.imag * N, label=name)
for panel in ax:
    panel.legend()
    panel.grid(alpha=.3)
ax[0].set(xlabel='Offset (bins)', ylabel='Normalized power')
ax[1].set(xlabel='Centered time (frames)', ylabel='Imaginary kernel x N')
fig.savefig('windows.png', dpi=150)
