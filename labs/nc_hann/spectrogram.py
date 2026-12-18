"""Six fixed-window spectra with a common Hann peak reference."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.fft import rfft
from scipy.io import wavfile
from scipy.signal import windows

N, hop, pad = 2048, 128, 8


def ReadSignal(path):
    if path is None:
        fs = 48000
        t = np.arange(2 * fs) / fs
        phase = 2 * np.pi * 440 * t
        x = np.cos(phase) + np.cos(phase + 2 * np.pi * fs / N * t)
        x[t >= 1] = 0
        x[5 * fs // 4] = 1
        x[3 * fs // 2] = 1
        return fs, x
    fs, x = wavfile.read(path)
    offset = 128 if x.dtype == np.uint8 else 0
    x = x.astype(float) - offset
    return fs, x.mean(axis=1) if x.ndim == 2 else x


def Pair(w):
    w = w / w.sum()
    sign = (-1.)**np.arange(N)
    q = sign * np.cumsum(sign * w)
    assert abs(q[-1]) < 1e-12
    return w, (2 * q - w) / np.tan(np.pi * .5 / N)


def Plot(x, fs, title, start, end, low, high):
    t = np.arange(N) / N
    hann = windows.hann(N, sym=False)
    rect_gain = np.tan(np.pi / (2 * N))
    methods = {
        'Hann STFT': (hann / hann.sum(), None),
        'Rect NC (paper)': (np.sin(np.pi*t) * rect_gain, np.cos(np.pi*t) * rect_gain),
        'Hann NC': Pair(hann),
        'Tukey NC / 0.5': Pair(windows.tukey(N, .5)),
        'Blackman NC': Pair(windows.blackman(N)),
        'Kaiser NC / 8': Pair(windows.kaiser(N, 8))
    }
    frames = np.lib.stride_tricks.sliding_window_view(np.pad(x, N // 2), N)
    frames = frames[round(start * fs):round(end * fs):hop]
    df = fs / (N * pad)
    idx = slice(round(low / df), round(high / df))
    if not len(frames) or idx.stop <= idx.start:
        raise ValueError("Empty time or frequency selection")

    def Power(w):
        return np.vstack([abs(rfft(frames[i:i+64] * w, N * pad)[:, idx])**2
                          for i in range(0, len(frames), 64)])

    fig, axes = plt.subplots(3, 2, figsize=(14, 10), sharex=True, sharey=True, layout='constrained')
    fig.suptitle(f'{title} | {N} samples ({N/fs*1000:.1f} ms) / {hop} hop / {pad}x FFT')
    for ax, (name, (w, b)) in zip(axes.flat, methods.items()):
        p = Power(w)
        if b is None:
            ref = max(p.max(), np.finfo(float).tiny)
        else:
            p -= Power(b)
        db = 10 * np.log10(np.maximum(p / ref, 1e-10))
        print(name, 'above -65 dB (%)', round(float(100 * np.mean(db > -65)), 1))
        extent = (start-hop/2/fs, start+(len(frames)-.5)*hop/fs, (idx.start-.5)*df, (idx.stop-.5)*df)
        im = ax.imshow(db.T, origin='lower', aspect='auto', extent=extent, vmin=-65, vmax=0,
                       cmap='magma', interpolation='antialiased')
        ax.set_title(name, loc='left')
        ax.set_ylabel('Hz')
        ax.set_xlabel('Time (s)')
        ax.label_outer()
    fig.colorbar(im, ax=axes, label='dB relative to Hann STFT peak', shrink=.8)
    fig.savefig('spectrogram.png', dpi=150)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('audio', nargs='?', type=Path)
    parser.add_argument('--time', nargs=2, type=float, metavar=('START', 'END'))
    parser.add_argument('--band', nargs=2, type=float, metavar=('LOW', 'HIGH'))
    args = parser.parse_args()
    fs, x = ReadSignal(args.audio)
    start, end = args.time or (0, min(4, len(x) / fs))
    low, high = args.band or (0, min(1800, fs / 2))
    if not (0 <= start < end <= len(x)/fs and 0 <= low < high <= fs/2):
        parser.error('Requested interval outside the signal or Nyquist range')
    Plot(x, fs, args.audio.stem if args.audio else 'Two tones and isolated impulses', start, end, low, high)
