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



def CheckReassignment():
    from scipy.signal import chirp
    import matplotlib.pyplot as plt

    n = 2 * hop
    first = np.searchsorted(centers, 0.5 * np.round(1 / np.sinh(step)) * fs / n)
    edges = 20 * np.exp(np.arange(first, len(centers) + 1) * step)
    lo, hi = np.ceil(edges[[0, -1]] * 4 * n / fs).astype(int)
    k = np.arange(lo - 2, hi + 2)
    grid = k * fs / (4 * n)
    t = np.arange(fs // 2) / fs
    pulse = np.zeros_like(t)
    pulse[1000:23000:1301] = 1
    signals = [chirp(t, 2300, .5, 19000),
               np.sin(2 * np.pi * 8000 * t) + np.sin(2 * np.pi * 8360 * t), pulse]
    fig, axes = plt.subplots(3, 3, figsize=(11, 6), layout="constrained")
    for j, x in enumerate(signals):
        times = np.arange(0, len(x), n // 8)
        frames = np.lib.stride_tricks.sliding_window_view(np.pad(x, n // 2), n)[:-1:n // 8]
        z = rfft(frames, 4 * n) / n
        delta = z[:, k - 4] - z[:, k + 4]
        h = 2 * z[:, k] - z[:, k - 4] - z[:, k + 4]
        g = np.tan(np.pi / n) / np.tan(np.pi / (2 * n))
        amp = np.sqrt(np.maximum(abs(h)**2 - abs(g * delta)**2, 0))
        inverse = h.conj() / np.maximum(abs(h)**2, 1e-24)
        # Chronological frames have the opposite time sign to sample ages.
        moment = rfft(frames * (-Kernels(n, 0, True)[2].real), 4 * n)[:, k]
        offset = (moment * inverse).real.clip(-n / 2, n / 2)
        target = grid + fs / n * (delta * inverse).real
        for stride in (256, 64):
            count = (len(x) - 1 + stride // 2) // stride + 1
            mid = np.arange(count) * stride
            for i, label in enumerate(["Plain", "Time", "Time + frequency"]):
                hz = target if i == 2 else np.broadcast_to(grid, amp.shape)
                row = np.searchsorted(edges, hz, side="right") - 1
                col = np.floor((times[:, None] + (offset if i else 0) + 1e-4) / stride + .5).astype(int)
                valid = (row >= 0) & (row < len(edges) - 1)
                image = np.zeros((len(edges) - 1, count))
                np.maximum.at(image, (row[valid], np.broadcast_to(col, amp.shape)[valid].clip(0, count - 1)), amp[valid])
                interior = image[:, (mid > n) & (mid < len(x) - n)]
                mask = interior > .1 * interior.max(axis=0)
                if j == 0:
                    print("Sweep mean width:", stride, label, mask.sum(axis=0).mean())
                if j == 1 and i == 2:
                    assert np.all(mask.sum(axis=0) == 2)
                    assert not np.any(mask[1:] & mask[:-1])
                if j == 2 and i:
                    assert np.all((image > 0).sum(axis=1) == np.count_nonzero(pulse))
                if stride != 64:
                    continue
                if i == 0:
                    ref = image.max()
                ax = axes[i, j]
                limits = [(2200, 19500), (7450, 8950), (2200, 19500)][j]
                ax.pcolormesh((np.arange(count + 1) - .5) * stride / fs, edges / 1000,
                              20 * np.log10(np.maximum(image / ref, 1e-9)),
                              cmap="inferno", vmin=-72, vmax=0)
                ax.set_ylim(np.array(limits) / 1000)
                ax.set_xlim(0, .5 if j == 0 else .12)
                if not i:
                    ax.set_title(["Linear sweep", "8.00 + 8.36 kHz", "Impulses"][j])
                if not j:
                    ax.set_ylabel(label + " (kHz)")
                if i == 2:
                    ax.set_xlabel("Time (s)")
    fig.savefig("high_tf.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    CheckMoments()
    CheckHighBand()
    CheckReassignment()
