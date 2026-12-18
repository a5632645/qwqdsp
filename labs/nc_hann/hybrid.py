"""Independent checks of the sliding moments and the constant-bandwidth bank."""
import numpy as np
from scipy.fft import rfft
from log_nc import centers, fs, hop, step, Kernels, Lengths


def CheckMoments():
    audio = np.random.default_rng(7).standard_normal(8192)
    for f, n in zip(centers[::29], Lengths(2)[::29]):
        w = np.exp(-2j * np.pi * (f / fs + np.arange(-1, 2) / n))
        tail = np.exp(-2j * np.pi * f * n / fs)
        x = np.zeros(3, complex)
        moment = np.zeros(3, complex)
        for i, sample in enumerate(audio):
            drop = tail * audio[i - n] if i >= n else 0
            moment = w * (moment + x) - n * drop
            x = w * x + sample - drop
        hann = np.array([-1, 2, -1]) / n
        g = np.tan(np.pi / n) / np.tan(np.pi / (2 * n))
        result = [hann @ x, g * (x[0] - x[2]) / (1j * n), hann @ (0.5 * x - moment / n)]
        direct = np.array(Kernels(n, f, True)) @ audio[:-n - 1:-1]
        direct[2] /= n
        np.testing.assert_allclose(result, direct, atol=2e-10, rtol=0)
    print("Sliding H, D and M/N match direct sums.")


def CheckHighBand():
    n = 2 * hop
    padding = 4
    q = np.round(1 / np.sinh(step)) / 2
    first = np.searchsorted(centers, q * fs / n)
    edges = 20 * np.exp(np.arange(first, len(centers) + 1) * step)
    edges_fft = np.ceil(edges * n * padding / fs).astype(int)
    assert (np.diff(edges_fft) > 0).all()
    k = np.arange(edges_fft[0], edges_fft[-1])
    print("Nominal and actual crossover (Hz), rows, centers:", q * fs / n, edges[0],
          len(edges) - 1, len(k))
    frames = np.random.default_rng(23).standard_normal((12, n))
    z = rfft(frames, n * padding, axis=1) / n
    h = 2 * z[:, k] - z[:, k - padding] - z[:, k + padding]
    g = np.tan(np.pi / n) / np.tan(np.pi / (2 * n))
    d = g * (z[:, k - padding] - z[:, k + padding]) / 1j
    kernel_h, kernel_d, _ = Kernels(n, 0, True)
    for spectrum, kernel in ((h, kernel_h), (d, kernel_d)):
        ref = rfft(frames * kernel.real, n * padding, axis=1)[:, k]
        np.testing.assert_allclose(spectrum, ref, atol=1e-12, rtol=0)
    for size, stride in [(256, 256), (512, 128), (512, 64)]:
        h, d, _ = Kernels(size, 0, True)
        p = np.maximum(np.abs(h)**2 - np.abs(d)**2, 0)
        peaks = p.reshape(-1, stride).max(axis=0)
        worst = 10 * np.log10(peaks.min() / peaks.max()) if peaks.min() else -np.inf
        print("N, stride, coverage %, worst dB:", size, stride, 100 * np.mean(peaks > 1e-14),
              round(float(worst), 3))
    assert np.all(peaks > 0)
    for pad in (2, 4):
        u = 0.5 / pad
        carrier = np.exp(2j * np.pi * u * np.arange(n) / n) / 2
        power = abs(kernel_h @ carrier)**2 - abs(kernel_d @ carrier)**2
        print("Padding and half-step level (dB):", pad, round(float(10 * np.log10(power)), 3))


if __name__ == "__main__":
    CheckMoments()
    CheckHighBand()
