"""The verdict rule (`CurrentVerdict::new`: the fine run ± 1.5 |fine - preview|) on noise
measures, by Monte Carlo on Ornstein-Uhlenbeck noise: two contacts A and B with correlation
times `tau_a`, `tau_b` sampled every `dt` over a window `T`; the preview and the verification
are independent realizations. Prints, per case, the spread ratio's and the pace's relative
scatter in one run, the typical (median) and 90th-percentile error bar, and the probability
that a goal window of relative half-width `w` about the true value is met.

    py -3.14 verdict_mc.py
"""
import numpy as np

RNG = np.random.default_rng(1)
FACTOR = 1.5


def ou(tau, T, dt, n):
    """`n` realizations of unit-variance OU noise, `T/dt` samples each, in equilibrium."""
    steps = int(T / dt)
    a = np.exp(-dt / tau)
    s = np.sqrt(1 - a * a)
    x = np.empty((n, steps))
    x[:, 0] = RNG.standard_normal(n)
    noise = RNG.standard_normal((n, steps))
    for k in range(1, steps):
        x[:, k] = a * x[:, k - 1] + s * noise[:, k]
    return x


def pace(x, dt):
    """The 1/e lag of each row's autocorrelation about its mean (`correlation_time`)."""
    d = x - x.mean(axis=1, keepdims=True)
    c0 = (d * d).mean(axis=1)
    out = np.full(len(x), np.nan)
    prev = np.ones(len(x))
    for k in range(1, x.shape[1] // 4):
        rho = (d[:, :-k] * d[:, k:]).mean(axis=1) / c0
        hit = np.isnan(out) & (rho < 1 / np.e)
        out[hit] = (k - 1 + (prev[hit] - 1 / np.e) / (prev[hit] - rho[hit])) * dt
        prev = rho
        if not np.isnan(out).any():
            break
    return out


def case(tau_a, tau_b, T, dt=0.1, n=400):
    ra = [ou(tau_a, T, dt, n).std(axis=1) for _ in range(2)]
    xb = [ou(tau_b, T, dt, n) for _ in range(2)]
    rb = [x.std(axis=1) for x in xb]
    ratio = [b / a for a, b in zip(ra, rb)]  # true value 1
    pb = [pace(x, dt) / tau_b for x in xb]  # true value 1
    out = []
    for name, (p, f) in (("ratio", ratio), ("pace", pb)):
        err = FACTOR * np.abs(f - p)
        row = [name, f"scatter {np.std(f):.3f}", f"bar median {np.median(err):.3f}",
               f"p90 {np.quantile(err, 0.9):.3f}"]
        for w in (0.2, 0.3, 0.4):
            met = np.mean((f - err >= 1 - w) & (f + err <= 1 + w))
            row.append(f"met(+-{w:.0%}) {met:.2f}")
        out.append("  ".join(row))
    return out


if __name__ == "__main__":
    for tau_a, tau_b, T in ((1, 2.4, 390), (1, 1.5, 390), (0.7, 1.0, 390), (1, 2.4, 800),
                            (1, 1.5, 800)):
        print(f"tau_a {tau_a} tau_b {tau_b} T {T}")
        for line in case(tau_a, tau_b, T):
            print("   ", line)
