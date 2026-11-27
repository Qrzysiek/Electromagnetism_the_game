"""A kicked contact's trace (`generator tube-scan ... --trace E`): the noise before the kick
(its rms, its autocorrelation at a few lags and its 1/e lag), the kick's jump against that
rms, and the response after the kick, sampled, with its 1/e time and a fit of
`ln|V|` over its first two e-folds (the slope's time; a single pole gives the same time).

    python kick.py TRACE AT [START]
"""
import math
import sys


def main():
    path, at = sys.argv[1], float(sys.argv[2])
    start = float(sys.argv[3]) if len(sys.argv) > 3 else 10.0
    with open(path, encoding="utf-8") as f:
        pts = [tuple(map(float, ln.split()[1:3])) for ln in f if ln.startswith("trace")]
    before = [v for t, v in pts if start <= t < at]
    after = [(t - at, v) for t, v in pts if t >= at]
    dt = pts[1][0] - pts[0][0]
    n = len(before)
    m = sum(before) / n
    d = [x - m for x in before]
    c0 = sum(x * x for x in d) / n
    rms = math.sqrt(c0)
    acf = {}
    pace = None
    prev = 1.0
    for k in range(1, n // 4):
        rho = sum(d[i] * d[i + k] for i in range(n - k)) / ((n - k) * c0)
        acf[k] = rho
        if pace is None and rho < 1 / math.e:
            pace = (k - 1 + (prev - 1 / math.e) / (prev - rho)) * dt
        prev = rho
        if pace is not None and k * dt > 4 * pace:
            break
    print(f"before the kick: mean {m:.4f}, rms {rms:.4f}, pace {pace:.3f}")
    print("  acf at lag: " + ", ".join(f"{k * dt:.2f}: {acf[k]:.3f}" for k in sorted(acf)
                                       if abs(k * dt / pace - round(k * dt / pace * 2) / 2) < dt / 2
                                       and k * dt <= 3 * pace))
    peak_i = max(range(len(after)), key=lambda i: abs(after[i][1] - m))
    t_p, v_p = after[peak_i]
    jump = v_p - m
    print(f"kick: peak {v_p:.3f} at {t_p:.3f} after, jump {jump:.3f} = {jump / rms:.1f} rms")
    level = abs(jump) / math.e
    tau = None
    for (ta, va), (tb, vb) in zip(after[peak_i:], after[peak_i + 1:]):
        a, b = abs(va - m), abs(vb - m)
        if b <= level:
            tau = ta + (a - level) / (a - b) * (tb - ta) - t_p
            break
    print(f"  1/e time (from the noise's mean) {tau}")
    # ln|V - m| against t over the first two e-folds: a least-squares slope.
    xs, ys = [], []
    for t, v in after[peak_i:]:
        x = abs(v - m)
        if x < abs(jump) * math.exp(-2):
            break
        xs.append(t - t_p)
        ys.append(math.log(x))
    if len(xs) > 2:
        mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
        s = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
        print(f"  fitted time over two e-folds {-1 / s:.3f}")
    samples = [k * 0.25 for k in range(0, 41)]
    row = []
    for s in samples:
        i = min(range(len(after)), key=lambda j: abs(after[j][0] - t_p - s))
        row.append(f"{s:.2f}:{(after[i][1] - m) / jump:.3f}")
    print("  response / jump: " + " ".join(row))


if __name__ == "__main__":
    main()
