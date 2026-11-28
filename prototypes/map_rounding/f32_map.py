"""The tube map's f32 rounding (crates/game/src/potential.rs `tube_params`, potential.wgsl):
Plasma resonance's carriers (6400 on a plate 16 x 16, charge -0.32 each) merged per 0.5 bin
as `map_frame` does, the background on 0.25 cells, softened by 0.5; the potential summed in
f32 in the shader's order and its electric field by central differences (h = 0.02), against
f64. Sent apart (the carriers, then the background) the running sum climbed to ~1e4: the
potential off by ~0.02 from pixel to pixel and the field in vacuum by ~1 (0.33, -1.02, 0.58
where it is 0.119). Interleaved by cell: ~1e-4 and within a few per cent (2026-11-28).

    py -3.14 prototypes/map_rounding/f32_map.py
"""
import numpy as np
rng = np.random.default_rng(1)
lo, hi, n, q = np.array([8.0, 7.0]), np.array([24.0, 23.0]), 6400, -8.0 * 256 / 6400
x = lo + (hi - lo) * rng.random((n, 2))
# Carriers merged per 0.5 bin at their centroid (potential.rs map_frame), the background on
# 0.25 cells (tube_params), all softened by eps^2 = 0.25.
b = 0.5
keys = np.floor(x / b).astype(int)
cells = {}
for k, p in zip(map(tuple, keys), x):
    c = cells.setdefault(k, [0.0, 0.0, 0.0]); c[0] += q; c[1] += q * p[0]; c[2] += q * p[1]
items = [(c[1] / c[0], c[2] / c[0], c[0]) for c in cells.values()]
for i in range(int(lo[0] / 0.25), int(hi[0] / 0.25)):
    for j in range(int(lo[1] / 0.25), int(hi[1] / 0.25)):
        items.append(((i + 0.5) * 0.25, (j + 0.5) * 0.25, 8.0 * 0.0625))
it = np.array(items)
eps2 = 0.25
def phi(p, dt):
    xs, ys, qs = it[:, 0].astype(dt), it[:, 1].astype(dt), it[:, 2].astype(dt)
    d2 = (dt(p[0]) - xs) ** 2 + (dt(p[1]) - ys) ** 2 + dt(eps2)
    terms = (-qs * np.log(d2)).astype(dt)
    s = dt(0.0)
    for t in terms:          # sequential, as the shader's loop
        s = dt(s + t)
    return s
h = 0.02
for p in [(2.0, 15.0), (4.0, 3.0), (30.0, 28.0), (16.0, 15.0), (12.0, 10.0)]:
    f64 = phi(p, np.float64)
    errs, ex = [], []
    for k in range(6):
        pp = (p[0] + 0.003 * k, p[1])
        f32 = phi(pp, np.float32); g64 = phi(pp, np.float64)
        errs.append(float(f32) - g64)
        e32 = -(float(phi((pp[0] + h, pp[1]), np.float32)) - float(phi((pp[0] - h, pp[1]), np.float32))) / (2 * h)
        e64 = -(phi((pp[0] + h, pp[1]), np.float64) - phi((pp[0] - h, pp[1]), np.float64)) / (2 * h)
        ex.append((e32, e64))
    print(f"p {p}: phi {f64:9.3f}; f32 error over 6 nearby pixels {np.round(errs, 4)}; "
          f"E_x f32 {np.round([e[0] for e in ex], 2)} against f64 {np.round([e[1] for e in ex], 3)}")

# The fix tried: each bin's carriers followed by the background cells under that bin (the
# running sum stays near the bins' small net charges instead of climbing to ~1e4).
order = []
bins = {}
for (k, c) in cells.items():
    bins.setdefault(k, []).append((c[1] / c[0], c[2] / c[0], c[0]))
for i in range(int(lo[0] / 0.25), int(hi[0] / 0.25)):
    for j in range(int(lo[1] / 0.25), int(hi[1] / 0.25)):
        k = (int(np.floor((i + 0.5) * 0.25 / b)), int(np.floor((j + 0.5) * 0.25 / b)))
        bins.setdefault(k, []).append(((i + 0.5) * 0.25, (j + 0.5) * 0.25, 8.0 * 0.0625))
for k in sorted(bins):
    order.extend(bins[k])
it = np.array(order)
print("interleaved by bin:")
for p in [(2.0, 15.0), (4.0, 3.0), (30.0, 28.0), (16.0, 15.0)]:
    errs, ex = [], []
    for k in range(6):
        pp = (p[0] + 0.003 * k, p[1])
        errs.append(float(phi(pp, np.float32)) - phi(pp, np.float64))
        e32 = -(float(phi((pp[0] + h, pp[1]), np.float32)) - float(phi((pp[0] - h, pp[1]), np.float32))) / (2 * h)
        e64 = -(phi((pp[0] + h, pp[1]), np.float64) - phi((pp[0] - h, pp[1]), np.float64)) / (2 * h)
        ex.append((e32, e64))
    print(f"p {p}: f32 error {np.round(errs, 5)}; E_x f32 {np.round([e[0] for e in ex], 3)} against f64 {np.round([e[1] for e in ex], 3)}")
