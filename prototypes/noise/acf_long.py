"""A long unkicked trace's noise statistics (`generator tube-scan ... --trace E`): its rms,
its autocorrelation at a few lags out to `max_lag`, the 1/e lag (the game's pace), the
integrals of the autocorrelation and of its square (a spread's statistical error over a
window T is about `sqrt(int rho^2 / T)` of itself, an OU noise's `sqrt(tau / 2T)`), and the
spread's scatter between batches `window` long (what one level run sees).

    python acf_long.py TRACE [--start T] [--window T] [--max-lag T]
"""
import argparse
import math

import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("trace")
    ap.add_argument("--start", type=float, default=10.0)
    ap.add_argument("--window", type=float, default=390.0)
    ap.add_argument("--max-lag", type=float, default=60.0)
    a = ap.parse_args()
    with open(a.trace, encoding="utf-8") as f:
        pts = np.array([list(map(float, ln.split()[1:3])) for ln in f
                        if ln.startswith("trace")])
    t, v = pts[:, 0], pts[:, 1]
    dt = t[1] - t[0]
    v = v[t >= a.start]
    d = v - v.mean()
    n = len(d)
    c0 = d @ d / n
    # The autocorrelation by FFT, out to max_lag.
    f = np.fft.rfft(d, 2 * n)
    acf = np.fft.irfft(f * np.conj(f))[:n] / (np.arange(n, 0, -1) * c0)
    lags = int(a.max_lag / dt)
    rho = acf[:lags]
    k = int(np.argmax(rho < 1 / math.e))
    pace = (k - 1 + (rho[k - 1] - 1 / math.e) / (rho[k - 1] - rho[k])) * dt
    i1 = rho.sum() * dt
    i2 = (rho * rho).sum() * dt
    print(f"{a.trace}: T {n * dt:.0f}, rms {math.sqrt(c0):.4f}, pace (1/e) {pace:.3f}")
    marks = [0.5, 1, 2, 3, 5, 8, 12, 20, 30, 45, 60]
    print("  rho: " + ", ".join(f"{m}: {rho[int(m / dt)]:.3f}" for m in marks
                                if int(m / dt) < lags))
    print(f"  integral of rho to {a.max_lag}: {i1:.3f}; of rho^2: {i2:.3f} "
          f"(an OU noise of the pace: {pace:.3f} and {pace / 2:.3f})")
    print(f"  a spread's error over {a.window}: {math.sqrt(i2 / a.window):.3f} "
          f"(OU of the pace: {math.sqrt(pace / 2 / a.window):.3f})")
    b = int(a.window / dt)
    spreads = [d[i:i + b].std() for i in range(0, n - b + 1, b)]
    if len(spreads) > 1:
        s = np.array(spreads)
        print(f"  {len(s)} batches of {a.window}: spread {s.mean():.4f} ± {s.std(ddof=1):.4f} "
              f"({s.std(ddof=1) / s.mean():.3f})")


if __name__ == "__main__":
    main()
