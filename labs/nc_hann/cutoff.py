from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import uniform_filter1d
from log_nc import Analyze, Render, Kernels, natural, fs, centers, step, hop, rows

root = Path.cwd()


def Design(height=310, stride=256, cap=.075, scale=1.):
    delta = np.log(1000) / height
    f = 20 * np.exp((np.arange(height) + .5) * delta)
    width = np.r_[np.diff(f)[0], f[2:] - f[:-2], np.diff(f)[-1]]
    free = np.rint(np.rint(2 * f / (width * scale)) * fs / (2 * f))
    n = np.minimum(free, np.maximum(round(cap * fs), np.rint(2 * fs / f))).astype(int)
    u = np.linspace(-.5, .5, 2049)
    sfreq = []
    stime = []
    for size in n:
        b = np.pi / size
        p = (np.sinc(u) / (1 - u * u) * np.sinc(1 / size)**2 / np.sinc((u + 1) / size) / np.sinc(
            (u - 1) / size) * np.cos(u * b) / np.sinc(u / size))**2
        p *= np.maximum(0, 1 - (np.tan(u * b) / np.tan(.5 * b))**2)
        sfreq.append(np.sqrt(np.average(u * u, weights=p)))
        h, d, _ = Kernels(size, 0, True)
        power = np.maximum(abs(h)**2 - abs(d)**2, 0)
        stime.append(np.sqrt(np.average((np.arange(size) - size / 2)**2, weights=power)))
    r = np.array(sfreq) * fs / n / (f * delta)
    c = np.array(stime) / stride
    z = np.clip(2 * np.maximum(r, c) - 1, 0, 1)
    return f, n, r, c, z * z * (3 - 2 * z)


knee = round(np.median(natural[1:-1] * centers[1:-1]) / 3600)
upper = round(np.median(natural[1:-1] * centers[1:-1]) / (4 * hop))
print('knee, N=4hop', knee, upper, 'cents/row', step * 1200 / np.log(2))
modes = {
    'Plain': 0,
    '300': 300,
    '500': 500,
    '1000': 1000,
    '1500': 1500,
    '3000': 3000,
    '300-600': (knee, 2 * knee),
    '300-1055': (knee, upper),
    '528-1055': (upper / 2, upper)
}
modes['Adaptive'] = Design()[-1]


def Images(x):
    data, n = Analyze(x, True, 2, 3200)
    a = Render(data, n, True, False)
    b = Render(data, n, True, True, 3200)
    for name, mode in modes.items():
        if isinstance(mode, np.ndarray):
            yield name, a + (b - a) * mode[:, None]
        elif isinstance(mode, tuple):
            lo, hi = mode
            w = (1 + np.cos(np.pi * np.clip(np.log(centers / lo) / np.log(hi / lo), 0, 1))) / 2
            yield name, a + (b - a) * w[:, None]
        else:
            yield name, Render(data, n, True, True, mode) if mode else a


def Db(a):
    return 20 * np.log10(np.maximum(a, 1e-10))


t = np.arange(5 * fs) / fs


def Tone(rate):
    return np.cos(2 * np.pi * 80 * (2**(rate * t) - 1) / (rate * np.log(2)))


bands = [(120, 300), (300, 500), (500, 1000), (1000, 1500)]


def Check():
    results = []
    base = Tone(1)
    other = 2 * np.pi * 80 * 2**(1 / 12) * (2**t - 1) / np.log(2)
    for phase in np.arange(8) * np.pi / 4:
        line = []
        for name, img in Images(.5 * (base + np.cos(other + phase))):
            f = 80 * 2**(np.arange(img.shape[1]) * hop / fs)
            d = 1200 * np.log2(centers[:, None] / f)
            a = np.argmax(img * (abs(d) <= 30), axis=0)
            b = np.argmax(img * (abs(d - 100) <= 30), axis=0)
            j = np.arange(len(f))
            dip = np.min(np.where((np.arange(rows)[:, None] > a) & (np.arange(rows)[:, None] < b), img,
                                  1e5),
                         axis=0)
            weak = np.minimum(img[a, j], img[b, j])
            ok = (dip <= weak * .707) & (weak > .05)
            line.append([100 * np.mean(ok[(f >= lo) & (f < hi)]) for lo, hi in bands])
        results.append(line)
    for name, a in zip(modes, np.mean(results, axis=0)):
        print(name, np.round(a, 1))


def Level():
    fig, axes = plt.subplots(2, 1, figsize=(10, 6), layout='constrained', sharex=True)
    for name, img in Images(Tone(1)):
        if name not in ['Plain', '300-600', '1000', '300-1055', 'Adaptive']: continue
        f = 80 * 2**(np.arange(img.shape[1]) * hop / fs)
        d = 1200 * np.log2(centers[:, None] / f)
        v = img * (abs(d) < 200)
        mask = (f > 160) & (f < 1700)
        peak = uniform_filter1d(Db(v.max(0)), 19)
        width = uniform_filter1d(np.sqrt((v * d * d).sum(0) / (v.sum(0) + 1e-15)), 19)
        print(name, 'dB difference around 1 kHz',
              round(float(peak[(f > 1040) & (f < 1120)].mean() - peak[(f > 890) & (f < 960)].mean()), 2))
        for ax, y in zip(axes, [peak, width]):
            ax.semilogx(f[mask], y[mask], label=name)
    axes[0].set_ylabel('Peak (dB)')
    axes[0].legend(ncol=5)
    axes[1].set_ylabel('RMS spread (cents)')
    axes[1].set_xlabel('Sweep frequency (Hz)')
    for ax in axes:
        ax.grid(alpha=.3)
        ticks = [180, 250, 300, 400, 500, 600, 800, 1000, 1200, 1600]
        ax.set_xticks(ticks, labels=ticks)
        ax.minorticks_off()
    fig.savefig(root / 'cutoff_level.png', dpi=150)


if __name__ == "__main__":
    Level()
    Check()
