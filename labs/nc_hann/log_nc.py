import numpy as np

fs, hop, rows = 48000, 256, 310
step = np.log(1000) / rows
centers = 20 * np.exp((np.arange(rows) + .5) * step)
width = np.r_[np.diff(centers)[0], centers[2:] - centers[:-2], np.diff(centers)[-1]]
natural = np.rint(np.rint(2 * centers / width) * fs / (2 * centers)).astype(int)


def Lengths(periods):
    return np.minimum(natural, np.maximum(3600, np.rint(periods * fs / centers))).astype(int)


def Kernels(n, f, hann):
    m = np.arange(n)
    phase = np.exp(-2j * np.pi * f * m / fs)
    a = np.pi * m / n
    if hann:
        h = 4 * np.sin(a)**2 / n
        d = 2 * np.sin(2 * a) / n * np.tan(np.pi / n) / np.tan(np.pi / (2 * n))
    else:
        h = 2 * np.sin(a) * np.tan(np.pi / (2 * n))
        d = 2 * np.cos(a) * np.tan(np.pi / (2 * n))
    return phase * h, phase * d, phase * h * (n / 2 - m)


def Analyze(x, hann, periods=4, limit=1000, stride=hop):
    lengths = Lengths(periods)
    ends = np.arange(0, len(x), stride)
    padded = np.pad(x, (lengths.max() + 1, 0))
    results = []
    for f, n in zip(centers, lengths):
        k = np.stack(Kernels(n, f, hann))
        win = np.lib.stride_tricks.sliding_window_view(padded,
                                                       n + 1)[lengths.max() - n + 1::stride, ::-1]
        reassigned = f < limit
        filters = np.zeros((4 if reassigned else 2, n + 1), complex)
        filters[:min(len(filters), 3), :-1] = k[:len(filters)]
        if reassigned:
            filters[3, 1:] = k[0]
        mat = np.ascontiguousarray(
            filters.view(float).reshape(len(filters), n + 1, 2).transpose(0, 2, 1).reshape(-1, n + 1))
        spec = (mat @ np.ascontiguousarray(win).T).reshape(-1, 2, len(ends))
        z = spec[:, 0] + 1j * spec[:, 1]
        h, d = z[:2]
        amp = np.sqrt(np.maximum(abs(h)**2 - abs(d)**2, 0))
        amp[ends < n] = 0
        offset = np.zeros(len(ends))
        freq = np.full(len(ends), f)
        if reassigned:
            inst = -np.angle(h * z[3].conj()) * fs / (2 * np.pi)
            if hann:
                offset = (z[2] * h.conj()).real / np.maximum(abs(h)**2, 1e-20)
            else:
                offset = n * np.angle((h + 1j * d) * (h - 1j * d).conj()) / (2 * np.pi)
            freq = inst + np.diff(inst, prepend=inst[0]) * offset / stride
        results.append((amp, ends - n / 2, offset, freq))
    return np.array(results).transpose(1, 0, 2), lengths


def Weights(lengths, hann):
    # Unit tone response integrated over the local density of log bins.
    u = np.linspace(-.5, .5, 2049)
    a = np.sinc(u) / (1 - u * u) if hann else np.sqrt(np.maximum(np.sinc(u - .5) *
                                                                 np.sinc(u + .5), 0)) * np.pi / 2
    if hann:
        a *= np.sqrt(1 - 4 * u * u)
    return np.minimum(1, step * centers * lengths / fs / np.trapezoid(a, u))


def Render(data, lengths, hann, tf, limit=1000):
    amp, time, offset, freq = data
    ix = np.arange(rows)[:, None]
    active = (centers[:, None] < limit) & tf
    col = (time + np.where(active, offset, 0)) / hop
    row = np.where(active, np.log(np.maximum(freq, 1) / 20) / step - .5, ix)
    weight = amp * np.where(active, Weights(lengths, hann)[:, None], 1)
    out = np.zeros_like(amp)
    for i in (0, 1):
        for j in (0, 1):
            y = np.floor(row).astype(int) + i
            x = np.floor(col).astype(int) + j
            valid = (y >= 0) & (y < rows) & (x >= 0) & (x < out.shape[1]) & (
                (abs(offset) <= lengths[:, None] / 2) | ~active)
            np.add.at(out, (y[valid], x[valid]),
                      (weight * (1 - abs(row - y)) * (1 - abs(col - x)))[valid])
    return out


def Score(data, lengths, hann, tf):
    amp, time, offset, freq = data
    time = (time + (offset if tf else 0)) / fs
    truth = 20 * 2**time
    freq = freq if tf else centers[:, None]
    weight = amp**2
    vals = []
    for lo in (20, 40, 80, 160):
        mask = (truth >= lo) & (truth < 2 * lo) & (time > .25) & (time < 3.85) & (abs(offset)
                                                                                  < lengths[:, None] / 2)
        cents = 1200 * np.abs(np.log2(np.maximum(freq, 1) / truth))
        vals.append(round(float(100 * weight[mask & (cents <= 30)].sum() / weight[mask].sum()), 2))
    return vals


def Compare():
    t = np.arange(fs * 4) / fs
    x = np.cos(2 * np.pi * 20 * (2**t - 1) / np.log(2))
    for periods in (0, 2, 3, 4):
        for hann in (False, True):
            data, lengths = Analyze(x, hann, periods)
            print(periods, 'Hann' if hann else 'Rect', Score(data, lengths, hann, True))

    n = Lengths(4)
    print('Impulse: frequency, N, detected positions/256, adaptive substeps, covered positions')
    for target in [1000, 2000, 4000, 8000, 16000, 19300]:
        i = np.argmin(abs(centers - target))
        h, d, _ = Kernels(n[i], centers[i], True)
        active = np.flatnonzero(abs(h)**2 > abs(d)**2 + 1e-15)
        stride = hop
        while stride > .25 * n[i]:
            stride //= 2
        print(round(centers[i]), n[i], len(set(active % hop)), hop // stride,
              len(set(active % stride)) * hop // stride)

    print('tone Hz, unweighted sum dB, weighted sum dB')
    for f in (25, 40, 80, 160, 320, 640):
        amps = []
        for fc, size in zip(centers, n):
            h, d, _ = Kernels(size, fc, True)
            v = np.exp(2j * np.pi * f * np.arange(size) / fs) / 2
            amps.append(np.sqrt(max(0, abs(h @ v)**2 - abs(d @ v)**2)))
        print(f, round(20 * np.log10(sum(amps)), 2),
              round(20 * np.log10(np.dot(amps, Weights(n, True))), 2))

    print('fast sweep: 4 octaves/s; percent within 30 cents, 25-80 Hz')
    t = np.arange(2 * fs) / fs
    x = np.cos(2 * np.pi * 20 * (2**(4 * (t - .4)) - 1) / (4 * np.log(2)))
    for periods in (2, 3, 4):
        for hann in (False, True):
            (amp, time, offset, f), lengths = Analyze(x, hann, periods)
            truth = 20 * 2**(4 * ((time + offset) / fs - .4))
            ok = (truth >= 25) & (truth < 80) & (abs(offset) <= lengths[:, None] / 2)
            close = abs(np.log2(np.maximum(f, 1) / truth)) * 1200 <= 30
            print(periods, "Hann" if hann else "Rect",
                  round(100 * (amp[ok & close]**2).sum() / (amp[ok]**2).sum(), 2))


if __name__ == "__main__":
    Compare()
