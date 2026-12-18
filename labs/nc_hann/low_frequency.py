from pathlib import Path
import numpy as np
from scipy import signal, fft, ndimage
import matplotlib.pyplot as plt

root = Path.cwd()
fs, N, hop = 8000, 600, 24
t = np.arange(N) / N
tau = (t - .5) * N / fs
s = np.sin(np.pi * t)
c = np.cos(np.pi * t)
gain = np.sqrt(s.sum()**2 - c.sum()**2)
methods = {'Rect lab': (s / gain, c / gain), 'Rect moment': (s / gain, c / gain)}
for name, w in [('Hann', s * s), ('Tukey', signal.windows.tukey(N, .5)),
                ('Blackman', signal.windows.blackman(N)), ('Kaiser8', signal.windows.kaiser(N, 8))]:
    w /= w.sum()
    sign = (-1.)**np.arange(N)
    q = sign * np.cumsum(w * sign)
    methods[name] = w, (2 * q - w) / np.tan(np.pi * .5 / N)


def Estimate(name, h, d, m, prev):
    p = np.maximum(abs(h)**2 - abs(d)**2, 0)
    f = np.angle(h * prev.conj()) * fs / (2 * np.pi)
    if name == 'Rect lab':
        dt = -np.angle((h + 1j * d) * (h - 1j * d).conj()) * N / (2 * np.pi * fs)
    else:
        dt = (m * h.conj()).real / np.maximum(abs(h)**2, 1e-24)
    return p, f, dt


def Rms(p, x):
    return np.sqrt(np.sum(p * x * x) / p.sum())


def Bias(name):
    return 0 if name in ('Rect moment', 'Hann') else -.5 / fs


def Test():
    for name, (w, b) in methods.items():
        p, _, dt = Estimate(name, w, b, w * tau, w)
        mask = p > 1e-12
        assert np.max(abs(dt[mask] - tau[mask])) < 1e-10
        print(name, 'impulse active fraction', mask.mean())
    phase = np.exp(2j * np.pi * np.arange(64) / 64)[None, None, :]
    offsets = np.linspace(-.49, .49, 33)[None, :, None] * fs / N
    for lo, hi in [(5, 10), (10, 20), (20, 40), (40, 80), (80, 160)]:
        freq = np.linspace(lo, hi, 101, endpoint=False)[:, None, None]
        delta = np.exp(-2j * np.pi * freq / fs)
        pos = np.exp(-2j * np.pi * offsets * tau)
        neg = np.exp(-2j * np.pi * (2 * freq + offsets) * tau)
        valid = (freq + offsets) > 0
        for name, (w, b) in methods.items():
            a, d, m = [
                v[..., None] * phase for v in np.moveaxis(pos @ np.stack([w, b, w * tau]).T, -1, 0)
            ]
            e, g, j = [
                v[..., None] * phase.conj()
                for v in np.moveaxis(neg @ np.stack([w, b, w * tau]).T, -1, 0)
            ]
            p, f, dt = Estimate(name, a + e, d + g, m + j, a * delta + e * delta.conj())
            p *= valid
            print(
                lo, name, 'IF,ms,CV%,drop%',
                *(round(x, 5) for x in [
                    Rms(p, f - freq), 1000 * Rms(p, dt - Bias(name)), 100 *
                    np.mean(np.std(np.sqrt(p[:, 16]), axis=-1) /
                            np.mean(np.sqrt(p[:, 16]), axis=-1)), 100 * np.mean(p[:, 16] == 0)
                ]))
            if lo >= 20:
                pa, fa, da = Estimate(name, a, d, m, a * delta)
                assert Rms(pa, fa - freq) < 1e-8 and Rms(pa, da - Bias(name)) < 1e-10


def Run(x, name):
    w, b = methods[name]
    starts = np.arange(1, len(x) - N, hop)
    times = (starts + N // 2) / fs
    frames = np.lib.stride_tricks.sliding_window_view(x, N)

    def Spec(kernel, shift=0):
        return np.vstack([
            fft.fft(frames[ix + shift] * kernel, fs)[:, 1:251].copy()
            for ix in np.array_split(starts, 24)
        ])

    h = Spec(w)
    p, f, dt = Estimate(name, h, Spec(b), Spec(w * tau), Spec(w, -1))
    f += np.gradient(f, axis=0) * fs / hop * dt
    return times[:, None] + dt, f, p


def Plot(key, x):
    chirp = key == 'chirp'
    fig, axes = plt.subplots(len(methods),
                             2,
                             figsize=(12, 13),
                             layout='constrained',
                             sharex=True,
                             sharey=True)
    top = 130 if chirp else 200
    for col, y in enumerate((x, signal.hilbert(x) / 2)):
        for row, name in enumerate(methods):
            time, f, p = Run(y, name)
            keep = (time > .15) & (time < 3.85) & (abs(time - np.arange(len(p))[:, None] * hop / fs -
                                                       N / 2 / fs) < .075)
            if chirp:
                err = abs(f - 10 * 2**time)
                for lo in [10, 20, 40]:
                    mask = keep & (time >= np.log2(lo / 10)) & (time < np.log2(lo / 10) + 1)
                    print(key, col, name, lo, 'within1Hz%',
                          round(100 * p[mask & (err <= 1)].sum() / p[mask].sum(), 2))
            img = np.histogram2d(f[keep],
                                 time[keep],
                                 bins=(top * 2, 740),
                                 range=((0, top), (.15, 3.85)),
                                 weights=p[keep])[0]
            img = ndimage.gaussian_filter(img, (.85, 1))
            if col == row == 0:
                ref = img.max()
            ax = axes[row, col]
            ax.imshow(10 * np.log10(img / ref + 1e-12),
                      aspect='auto',
                      origin='lower',
                      extent=(.15, 3.85, 0, top),
                      cmap='magma',
                      vmin=-48,
                      vmax=0)
            if chirp:
                z = np.linspace(.15, 3.85, 300)
                ax.set(xlim=(.15, 2.32), ylim=(0, 50))
                ax.plot(z, 10 * 2**z, color='cyan', ls=':', lw=.65)
            if col == 0:
                ax.set_ylabel(name + '\nHz')
            if row == 0:
                ax.set_title(['Real input', 'Analytic input / 2'][col])
            if row == len(methods) - 1:
                ax.set_xlabel('Time (s)')
    fig.suptitle(key + '   |   NC time + frequency reassignment   /   75 ms   /   48 dB')
    fig.savefig(root / (key + '_tf.png'), dpi=150)
    plt.close(fig)


if __name__ == '__main__':
    Test()
    z = np.arange(4 * fs) / fs
    Plot('chirp', np.cos(2 * np.pi * 10 * (2**z - 1) / np.log(2)))
