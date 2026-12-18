import numpy as np
import matplotlib.pyplot as plt

N = 1024
M = 1024
n = np.arange(N)
t = n / N
w = np.sin(np.pi * t)**2
v = 0.5j * np.sin(2 * np.pi * t)
a = 0.5
gain = np.tan(np.pi / N) / np.tan(np.pi * a / N)
u = np.arange(N * M // 2 + 1) / M


def Spectrum(window):
    return np.fft.ifft(window, N * M)[:len(u)] * M


def NC(window, d):
    left = Spectrum(window * np.exp(2j * np.pi * d * t))
    right = Spectrum(window * np.exp(-2j * np.pi * d * t))
    return np.maximum(0, -(left * right.conj()).real)


def Db(p):
    return 10 * np.log10(np.maximum(p, 1e-16))


h = Spectrum(w)
b = Spectrum(v)
np.testing.assert_allclose(b * np.cos(np.pi * u / N),
                           h * np.sin(np.pi * u / N) / np.tan(np.pi / N),
                           atol=2e-13)
curves = {
    'Hann': abs(h)**2,
    'Rect NC': NC(np.ones(N), .5),
    'Hann NC +/-0.5': NC(w, .5),
    'Hann NC +/-1.5': NC(w, 1.5),
    'Hann difference': np.maximum(0,
                                  abs(h)**2 - abs(gain * b)**2)
}
fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), layout='constrained')
for name, p in curves.items():
    p /= p[0]
    i = np.flatnonzero(p <= .5)[0]
    width = 2 * (i - 1 + (p[i - 1] - .5) / (p[i - 1] - p[i])) / M
    print(
        name, 'FWHM %.4f, max beyond 0.5 / 2.5 bins %.2f / %.2f dB' %
        (width, Db(p[M // 2:].max()), Db(p[5 * M // 2:].max())))
    axes[0].plot(u[:6 * M], Db(p[:6 * M]), label=name)
axes[0].set(xlabel='Tone offset (bins)', ylabel='Normalized power (dB)', ylim=(-90, 4), xlim=(0, 6))
axes[0].legend(fontsize=8)


# Relative phase is defined at the window midpoint.
def Power(x):
    return np.maximum(0, abs(x @ w)**2 - abs(gain * (x @ v))**2) / w.sum()**2


x = np.arange(-2, 2.001, .005)
basis = np.exp(-2j * np.pi * x[:, None] * (t - .5))
for phase in [0, 90, 180]:
    signal = np.exp(1j * np.pi * (t - .5)) + np.exp(1j * np.deg2rad(phase) - 1j * np.pi * (t - .5))
    p = Power(basis * signal)
    print(phase, 'midpoint / tone power', p[400], p[500])
    axes[1].plot(x, p, label=f'{phase} deg')
axes[1].set(xlabel='Analysis frequency (bins)',
            ylabel='Power relative to one tone',
            title='Two tones at -0.5 and +0.5 bins')
axes[1].legend()
for ax in axes:
    ax.grid(alpha=.25)
fig.savefig('response.png', dpi=160)

for freq in [2, 64]:
    for phase in [0, np.pi / 2]:
        signal = 2 * np.cos(2 * np.pi * freq * t + phase)
        p = Power(basis * (signal * np.exp(-2j * np.pi * freq * t)))
        print('real', freq, phase, 'outside +/-0.505', Db(p[np.abs(x) > .504].max()))
