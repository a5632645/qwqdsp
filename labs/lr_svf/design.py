"""Offline LR modal synthesis. Run with Python 3.10+ and NumPy."""
import argparse
import csv
import math
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent


def orders(counts, length, prefix=""):
    if not length:
        yield prefix
        return
    for key in counts:
        if counts[key]:
            counts[key] -= 1
            yield from orders(counts, length - 1, prefix + key)
            counts[key] += 1


def coefficients(order):
    n = len(order)
    k = np.array([2 * math.cos((2 * (ord(ch) - 65) + 1 - n % 2) *
                               math.pi / (2 * n)) for ch in order])
    a = np.zeros(n)
    a[-1] = 1
    b = np.zeros(n)
    for _ in range(n - 1):
        a, b = np.r_[a[1:], 0.] - k * a + b, -a
    c = np.r_[a[1:], 0.] - k * a + 2 * b
    for v in (a, b, c):
        v[np.abs(v) < 1e-12] = 0
    return k, a, b, c


def check(data):
    k, a, b, c = data
    n = len(k)
    s = 1j * np.r_[0., np.logspace(-3, 3, 301)]
    den = 1 + k[:, None] * s + s*s
    bp = np.cumprod(s / den, axis=0)
    lp = np.vstack((np.ones_like(s), bp[:-1])) / den
    low = a @ lp + b @ bp
    high = (-1)**n * (1 + c @ bp - low)
    sym = (-1)**n * (a @ (s*s*lp) + b @ bp)
    poles = np.exp(1j * np.pi * (n + 1 + 2*np.arange(n)) / (2*n))
    target = 1 / np.prod(s - poles[:, None], axis=0)**2
    err = max(np.max(abs(low-target)), np.max(abs(sym-high)),
              np.max(abs(high-target*abs(s)**(2*n))))
    if err > 1e-8:
        raise ValueError(f"Analytic error {err}")
    return err


def array(values):
    return "{" + ", ".join(format(x, ".17g") for x in values) + "}"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--lr", type=int, nargs="+", default=list(range(2, 13, 2)))
    parser.add_argument("--criterion", choices=["error", "sparse", "range"], default="error")
    parser.add_argument("--measurements", type=Path, default=ROOT / "orders.csv")
    parser.add_argument("--out", type=Path, default=ROOT)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    observed = {}
    if args.criterion == "error":
        with args.measurements.open() as f:
            for row in csv.DictReader(f):
                observed[row["order"]] = max(float(row[key]) for key in
                                              ("sym", "sym_sum", "fold", "fold_sum"))
    header = ["#pragma once", '#include "mix.hpp"', "namespace mix {",
              "template<int N> struct Offline;"]
    with (args.out / "ranking.csv").open("w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["lr", "order", "nz", "bp_peak", "l1", "measured", "analytic"])
        for lr in sorted(set(args.lr)):
            if lr < 2 or lr % 2:
                parser.error("LR order must be positive and even")
            n = lr // 2
            counts = Counter(chr(65 + (i + n % 2)//2) for i in range(n))
            best = None
            for order in orders(counts, n):
                data = coefficients(order)
                k, a, b, c = data
                nz = int(np.count_nonzero(c))
                peak = float(np.max(1 / np.cumprod(k)))
                weight = float(sum(abs(a)) + sum(abs(b)))
                err = observed.get(order)
                if args.criterion == "error" and err is None:
                    parser.error(f"No measured data for {order}. Use --criterion range or sparse.")
                writer.writerow([lr, order, nz, peak, weight, err, check(data)])
                score = {"error": (err, peak, weight), "sparse": (nz, peak, weight),
                         "range": (round(peak, 12), weight, nz)}[args.criterion]
                if best is None or score < best[0]:
                    best = score, order, data
            score, order, data = best
            print(f"LR{lr} {order} {score[0]:.6g}")
            header += [f"template<> struct Offline<{n}> {{",
                       f'    static constexpr char kOrder[] = "{order}";',
                       f"    static constexpr Mix<{n}> kMix{{",
                       ",\n".join("        " + array(v) for v in data),
                       "    };", "};"]
    header.append("} // namespace mix")
    (args.out / "selected.hpp").write_text("\n".join(header)+"\n")


if __name__ == "__main__":
    main()
