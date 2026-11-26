"""Companion of docs/levels/charging_a_plate/doc.tex (Level 49, Charging a plate).

Every number of the document, from the level file, independently of the game. The plates are
Deflection plates' boundary-element problem (deflection_plates eq:rectangle, eq:collocation):
constant densities on rectangles, collocated at their centroids, the mirror through z = 0
applied exactly. Here the rectangles are graded towards the edges (eq:nodes) and the mesh is
refined three times (eq:counts); every result is extrapolated to the continuum from the three
(eq:richardson), and a fourth mesh between the last two tests the power law. The same scheme on
a unit cube reproduces its known capacitance (PHYSICS.md test E1's reference).

The circuit: the top plate's coefficient of capacitance C (the Maxwell matrix, eq:maxwell; the
lower plate grounded) and the source through R give V(t) = V_s (1 - e^{-t/RC}) (eq:charging).
The field is V(t) times the unit system's (eq:superposition), exact at c = infinity. The flight:
Newton's equation by the classical Runge-Kutta method at a fixed step (Foundations eq:rk4), the
work of the changing potential as one more state (eq:work-plate), events on the cubic Hermite
interpolant by bisection, the step error against the step 2h. The kick to first order along the
undeflected line (eq:first-order), with the uniform gap as its closed-form limit. The solving
interval of the supply: its edges by the secant method on the path's heights at the detector's
corners. Compared with the game: the reference, the supply off, -60 kV and +120 kV, and the
supply just inside and just outside each edge (placements.json).
"""
import math

import numpy as np


H = 0.1            # the march's step; its error, against 2h, is ~1e-9 (printed), far below the mesh's
BASE = (8, 2, 2)   # panels along a plate's length, across its thickness, up its half-height
REFINE = (1, 2, 4)  # the three meshes: every count times these
CHECK = 3          # a fourth mesh between the last two: tests the power law of eq:richardson
PANEL_PREVIEW = 0.5    # the engine's panel sizes (PHYSICS.md 2.7): preview and verification
PANEL_VERIFY = 0.35
SAFETY = 3.0       # the game's mesh error is allowed three times our scheme's at the same size
CONTACT = 0.02     # the contact shell around a plate (PHYSICS.md 2.6-2.7)
CUBE = 0.66067815  # the unit cube's capacitance (PHYSICS.md test E1: Hwang & Douglas 2004)
CUBE_REFINE = (4, 8, 16)
SAMPLES = 64       # Hermite samples per step for the events
TABLE_EVERY = 5.0
FLOOR = 1e-9       # an exact or face coordinate: ten times the game's verified accuracy


# --------------------------------------------------------------------------- the panels

def nodes(a, b, n, one_sided=False):
    """eq:nodes: Chebyshev-Lobatto points on [a, b], dense at both ends; one-sided (dense at b
    only) for the half-height, whose foot is the mirror plane, not an edge."""
    k = np.arange(n + 1) / n
    if one_sided:
        return a + (b - a) * np.sin(0.5 * np.pi * k)
    return a + (b - a) * 0.5 * (1.0 - np.cos(np.pi * k))


def box_panels(boxes, hz, counts):
    """Upper-half rectangles of each box (x0, x1, y0, y1) from z = 0 to hz. Rows: kind (0: normal
    x, tangents y, z; 1: normal y, tangents x, z; 2: normal z, tangents x, y), the tangent
    ranges u0, u1, v0, v1, the plane's coordinate c, the owner."""
    nx, ny, nz = counts
    rows = []
    for e, (x0, x1, y0, y1) in enumerate(boxes):
        xe, ye, ze = nodes(x0, x1, nx), nodes(y0, y1, ny), nodes(0.0, hz, nz, one_sided=True)
        for x in (x0, x1):
            for i in range(ny):
                for k in range(nz):
                    rows.append((0, ye[i], ye[i + 1], ze[k], ze[k + 1], x, e))
        for y in (y0, y1):
            for i in range(nx):
                for k in range(nz):
                    rows.append((1, xe[i], xe[i + 1], ze[k], ze[k + 1], y, e))
        for i in range(nx):
            for j in range(ny):
                rows.append((2, xe[i], xe[i + 1], ye[j], ye[j + 1], hz, e))
    return np.array(rows, dtype=float)


def corner_terms(u, v, w):
    """deflection_plates eq:primitive at a corner: P, ln(u + r), ln(v + r), the angle
    atan2(uv, |w| r) (a logarithm of a non-positive argument omitted)."""
    r = np.sqrt(u * u + v * v + w * w)
    ur, vr = u + r, v + r
    lu = np.where(ur > 0.0, np.log(np.where(ur > 0.0, ur, 1.0)), 0.0)
    lv = np.where(vr > 0.0, np.log(np.where(vr > 0.0, vr, 1.0)), 0.0)
    aw = np.abs(w)
    den = aw * r
    ang = np.where(den > 0.0, np.arctan2(u * v, np.where(den > 0.0, den, 1.0)), 0.0)
    return u * lv + v * lu - aw * ang, lu, lv, ang


SIGNS = np.array([1.0, -1.0, -1.0, 1.0])[:, None]


def rect_potential(a, b, w, u0, u1, v0, v1):
    """deflection_plates eq:rectangle at unit density: points (a, b, w) against rectangles."""
    U = np.stack([a - u0, a - u0, a - u1, a - u1])
    V = np.stack([b - v0, b - v1, b - v0, b - v1])
    P, _, _, _ = corner_terms(U, V, np.broadcast_to(w, U.shape))
    return (SIGNS.reshape((4,) + (1,) * (U.ndim - 1)) * P).sum(0)


class Plates:
    """The boundary-element solution for boxes standing on the plane, on one mesh."""

    def __init__(self, boxes, hz, counts):
        self.boxes, self.hz, self.counts = boxes, hz, counts
        p = box_panels(boxes, hz, counts)
        self.kind = p[:, 0].astype(int)
        self.u0, self.u1, self.v0, self.v1, self.c = p[:, 1], p[:, 2], p[:, 3], p[:, 4], p[:, 5]
        self.owner = p[:, 6].astype(int)
        self.area = (self.u1 - self.u0) * (self.v1 - self.v0)
        self.n = len(p)
        uc, vc = 0.5 * (self.u0 + self.u1), 0.5 * (self.v0 + self.v1)
        k = self.kind
        self.cx = np.where(k == 0, self.c, uc)
        self.cy = np.where(k == 0, uc, np.where(k == 1, self.c, vc))
        self.cz = np.where(k == 2, self.c, vc)
        G = np.empty((self.n, self.n))
        for i0 in range(0, self.n, 128):
            sl = slice(i0, min(self.n, i0 + 128))
            G[sl] = self.potential_rows(self.cx[sl, None], self.cy[sl, None], self.cz[sl, None])
        # eq:collocation with each electrode at 1 in turn (the unit systems), by LU.
        ne = len(boxes)
        rhs = np.stack([(self.owner == e).astype(float) for e in range(ne)], 1)
        self.unit = np.linalg.solve(G, rhs)
        self.residual = float(np.max(np.abs(G @ self.unit - rhs)))
        # eq:maxwell: the charge on electrode i with electrode j at 1 (both halves).
        self.C = np.array([[2.0 * np.sum((self.area * self.unit[:, j])[self.owner == i])
                            for j in range(ne)] for i in range(ne)])
        self.set_driven(0)

    def potential_rows(self, X, Y, Z):
        """The potential at points of unit density on every panel and its mirror image."""
        k = self.kind[None, :]
        a = np.where(k == 0, Y, X)
        b = np.where(k == 2, Y, Z)
        w = np.where(k == 0, X - self.c, np.where(k == 1, Y - self.c, Z - self.c))
        out = rect_potential(a, b, w, self.u0, self.u1, self.v0, self.v1)
        # The mirror: kinds 0, 1 reflect their v range; kind 2 sits at z = -c.
        bm = np.where(k == 2, b, b)
        wm = np.where(k == 2, Z + self.c, w)
        v0m = np.where(k == 2, self.v0, -self.v1)
        v1m = np.where(k == 2, self.v1, -self.v0)
        out = out + rect_potential(a, bm, wm, self.u0, self.u1, v0m, v1m)
        return out

    def set_driven(self, e):
        """Precompute the in-plane field of electrode e's unit system (the others grounded)."""
        sig = 2.0 * self.unit[:, e]          # the panel and its mirror contribute alike at z = 0
        k = self.kind
        self.w_all = SIGNS * sig
        self.w0 = SIGNS * np.where(k == 0, sig, 0.0)
        self.w1 = SIGNS * np.where(k == 1, sig, 0.0)
        self.w2 = SIGNS * np.where(k == 2, sig, 0.0)
        self.w12 = self.w1 + self.w2
        self.U0 = np.stack([self.u0, self.u0, self.u1, self.u1])
        self.V0 = np.stack([self.v0, self.v1, self.v0, self.v1])
        self.is0, self.is2 = (k == 0), (k == 2)

    def field(self, x, y):
        """phi, E_x, E_y of the driven unit system at (x, y, 0). The tangential fields are
        -sum s ln(v + r) and -sum s ln(u + r), the normal one sum s sgn(w) atan2(uv, |w| r)
        (deflection_plates eq:p-u-simple and the solid angle)."""
        a = np.where(self.is0, y, x)
        b = np.where(self.is2, y, 0.0)
        w = np.where(self.is0, x - self.c, np.where(self.is2, -self.c, y - self.c))
        P, lu, lv, ang = corner_terms(a - self.U0, b - self.V0, np.broadcast_to(w, self.U0.shape))
        sang = np.where(w < 0.0, -ang, ang)
        phi = float((self.w_all * P).sum())
        ex = float((self.w0 * sang).sum() - (self.w12 * lv).sum())
        ey = float(-(self.w0 * lv).sum() + (self.w1 * sang).sum() - (self.w2 * lu).sum())
        return phi, ex, ey


def richardson(q1, q2, q3):
    """eq:richardson: the continuum value from three meshes, each twice as fine, with the
    observed ratio of successive changes; the size of the correction is its uncertainty."""
    d1, d2 = q2 - q1, q3 - q2
    if d2 == 0.0:
        return q3, 0.0, float("nan")
    r = d1 / d2
    corr = d2 / (r - 1.0)
    return q3 + corr, abs(corr), r


# --------------------------------------------------------------------------- the level

class Setup:
    def __init__(self, lvl):
        shot = lvl["shots"][0]
        s = lvl["grid"]["subdivision"]
        ph = lvl["physics"]
        self.q = shot["particle"]["charge"]
        self.m = shot["particle"]["mass"]
        self.T0 = shot["launch"]["kinetic_energy"]
        self.tmax = ph["t_max"]
        self.x0 = [v / s for v in shot["launch"]["node"][:2]]
        d = shot["launch"]["direction"][:2]
        nd = math.hypot(*d)
        self.d = [d[0] / nd, d[1] / nd]
        self.dmin = [v / s for v in shot["detector"]["min"][:2]]
        self.dmax = [v / s for v in shot["detector"]["max"][:2]]
        self.wmin = [-1.0, -1.0]
        self.wmax = [lvl["grid"]["nx"] / s + 1.0, lvl["grid"]["ny"] / s + 1.0]
        self.p0 = math.sqrt(2.0 * self.m * self.T0)           # Newtonian: c is infinite
        self.boxes, self.driven = [], None
        hz = None
        for i, e in enumerate(lvl["electrodes"]):
            cx, cy = e["center"][0] / s, e["center"][1] / s
            hl, ht = 0.5 * e["length"], 0.5 * e["thickness"]
            self.boxes.append((cx - hl, cx + hl, cy - ht, cy + ht))
            hz = 0.5 * e["height"]
            if e.get("drive"):
                self.driven = i
        self.hz = hz
        dr = lvl["electrodes"][self.driven]["drive"]
        self.R = dr["resistance"]
        self.source0 = dr["source"]["value"]
        self.node = lvl["electrodes"][self.driven]["center"]

    def supply(self, placement):
        """The source's level: the supply's value on the driven plate, else the level's own."""
        for el in placement:
            if el["kind"] == "supply" and el["node"][:2] == self.node[:2]:
                return float(el["value"])
        return float(self.source0)


class Circuit:
    """eq:charging: V(t) = V_s (1 - e^{-t/tau}), tau = R C, from V(0) = 0."""

    def __init__(self, vs, tau):
        self.vs, self.tau = vs, tau

    def v(self, t):
        return self.vs * (1.0 - math.exp(-t / self.tau)) if self.tau > 0.0 else self.vs

    def dv(self, t):
        return self.vs / self.tau * math.exp(-t / self.tau) if self.tau > 0.0 else 0.0


def box_dist(p, lo, hi):
    return max(lo[0] - p[0], p[0] - hi[0], lo[1] - p[1], p[1] - hi[1])


def clearance(p, b):
    """The distance from p to the box (x0, x1, y0, y1) in the plane."""
    dx = max(b[0] - p[0], 0.0, p[0] - b[1])
    dy = max(b[2] - p[1], 0.0, p[1] - b[3])
    return math.hypot(dx, dy)


def hermite(s, f, s2, f2, h, u):
    h00, h10 = 2 * u ** 3 - 3 * u ** 2 + 1, u ** 3 - 2 * u ** 2 + u
    h01, h11 = -2 * u ** 3 + 3 * u ** 2, u ** 3 - u ** 2
    return (h00 * s[0] + h10 * h * f[0] + h01 * s2[0] + h11 * h * f2[0],
            h00 * s[1] + h10 * h * f[1] + h01 * s2[1] + h11 * h * f2[1])


def face_of(pe, lo, hi):
    for name, val, k in (("left", lo[0], 0), ("right", hi[0], 0), ("bottom", lo[1], 1), ("top", hi[1], 1)):
        if abs(pe[k] - val) < 1e-9:
            return name
    return ""


class Flight:
    """Newton's equation in E = V(t) E_1(x) (eq:superposition), with the work of the changing
    potential, w = int q V'(t) phi_1 dt, as a fifth state (eq:work-plate)."""

    def __init__(self, st, plates, circuit):
        self.st, self.pl, self.ck = st, plates, circuit
        self.hits = []
        for b in st.boxes:
            self.hits.append((b[0] - CONTACT, b[1] + CONTACT, b[2] - CONTACT, b[3] + CONTACT))

    def rhs(self, s, t):
        st = self.st
        if self.ck.vs == 0.0:
            phi = ex = ey = 0.0
        else:
            phi, ex, ey = self.pl.field(s[0], s[1])
        v = self.ck.v(t)
        self.last_phi = phi
        return (s[2] / st.m, s[3] / st.m, st.q * v * ex, st.q * v * ey, st.q * self.ck.dv(t) * phi)

    def step(self, s, f, t, h):
        k1 = f
        k2 = self.rhs(tuple(a + h / 2 * b for a, b in zip(s, k1)), t + h / 2)
        k3 = self.rhs(tuple(a + h / 2 * b for a, b in zip(s, k2)), t + h / 2)
        k4 = self.rhs(tuple(a + h * b for a, b in zip(s, k3)), t + h)
        return tuple(a + h / 6 * (b1 + 2 * b2 + 2 * b3 + b4) for a, b1, b2, b3, b4 in zip(s, k1, k2, k3, k4))

    def run(self, h, detector=True, until_x=None, table=False):
        """The flight to its first event (obstacles, then the world, then the detector), or,
        with until_x, past x = until_x (the detector ignored), returning the path's heights."""
        st = self.st
        s = (st.x0[0], st.x0[1], st.p0 * st.d[0], st.p0 * st.d[1], 0.0)
        f = self.rhs(s, 0.0)
        t, n = 0.0, 0
        wdev, dmin = 0.0, float("inf")
        path, rows = [(s[0], s[1])], ([(0.0,) + s[:4]] if table else [])
        every = round(TABLE_EVERY / h)
        us = [k / SAMPLES for k in range(1, SAMPLES + 1)]
        preds = [("Collided", 0, lambda p, hb=hb: hb[0] <= p[0] <= hb[1] and hb[2] <= p[1] <= hb[3])
                 for hb in self.hits]
        preds.append(("LeftBounds", 1, lambda p: not (st.wmin[0] <= p[0] <= st.wmax[0]
                                                      and st.wmin[1] <= p[1] <= st.wmax[1])))
        if detector:
            preds.append(("Arrived", 2, lambda p: box_dist(p, st.dmin, st.dmax) <= 0.0))
        crossings = {}
        while True:
            s2 = self.step(s, f, t, h)
            f2 = self.rhs(s2, t + h)
            phi2 = self.last_phi
            pts = [hermite(s, f, s2, f2, h, u) for u in us]
            if until_x is not None:
                for xc in until_x:
                    if xc not in crossings and s[0] < xc <= s2[0]:
                        lo, hi = 0.0, 1.0
                        for _ in range(80):
                            mid = 0.5 * (lo + hi)
                            if hermite(s, f, s2, f2, h, mid)[0] >= xc:
                                hi = mid
                            else:
                                lo = mid
                        crossings[xc] = hermite(s, f, s2, f2, h, hi)[1]
                if len(crossings) == len(until_x):
                    return {"heights": crossings, "dmin": dmin}
            events = []
            for name, rank, pred in preds:
                for k, p in enumerate(pts):
                    if pred(p):
                        events.append((us[k], rank, name, pred))
                        break
            for p in pts[::8]:
                dmin = min(dmin, min(clearance(p, b) for b in st.boxes))
            if events:
                u_hit, _r, outcome, pred = min(events, key=lambda e: (e[0], e[1]))
                lo, hi = u_hit - 1.0 / SAMPLES, u_hit
                for _ in range(80):
                    mid = 0.5 * (lo + hi)
                    if pred(hermite(s, f, s2, f2, h, mid)):
                        hi = mid
                    else:
                        lo = mid
                te = t + hi * h
                se = self.step(s, f, t, te - t)
                pe = hermite(s, f, s2, f2, h, hi)
                face = face_of(pe, st.dmin, st.dmax) if outcome == "Arrived" else (
                    face_of(pe, st.wmin, st.wmax) if outcome == "LeftBounds" else "")
                phie = self.pl.field(pe[0], pe[1])[0] if self.ck.vs != 0.0 else 0.0
                kin = (se[2] ** 2 + se[3] ** 2) / (2.0 * st.m)
                wdev = max(wdev, abs(kin + st.q * self.ck.v(te) * phie - se[4] - st.T0))
                path.append(pe)
                return {"outcome": outcome, "t": te, "x": pe, "p": se[2:4], "face": face, "steps": n + 1,
                        "kin": kin, "work": se[4], "pot": st.q * self.ck.v(te) * phie, "wdev": wdev,
                        "dmin": dmin, "path": path, "rows": rows}
            s, f, t, n = s2, f2, t + h, n + 1
            kin = (s[2] ** 2 + s[3] ** 2) / (2.0 * st.m)
            wdev = max(wdev, abs(kin + st.q * self.ck.v(t) * phi2 - s[4] - st.T0))
            if n % 10 == 0:
                path.append((s[0], s[1]))
            if table and n % every == 0:
                rows.append((t,) + s[:4])
            if t > st.tmax:
                raise RuntimeError("timeout")


def err_of(a, b):
    """The step error of the run at h from its partner at 2h: |difference| / 15."""
    if a["outcome"] != b["outcome"]:
        return float("inf")
    return max(abs(a["t"] - b["t"]), abs(a["x"][0] - b["x"][0]), abs(a["x"][1] - b["x"][1]),
               abs(a["p"][0] - b["p"][0]), abs(a["p"][1] - b["p"][1])) / 15.0


# --------------------------------------------------------------------------- the document

def compute(doc):
    lvl = doc.level
    st = Setup(lvl)
    ref = lvl["reference_solution"]
    doc.check(lvl["physics"]["c"] is None, "Newtonian (c infinite)")
    doc.check(len(ref) == 1 and ref[0]["kind"] == "supply", "the reference is one supply")
    doc.check(st.driven == 0 and len(st.boxes) == 2 and not lvl["elements"], "two plates, the first driven")
    for e in lvl["electrodes"]:
        doc.check(e["angle_deg"] == 0.0 and e["bias"]["kind"] == "grounded", "plates along x, grounded bias")
    dr = lvl["electrodes"][0]["drive"]
    doc.check(dr["source"]["kind"] == "dc" and set(dr) <= {"source", "resistance"},
              "a DC source through a resistance, nothing else in the chain")
    vs_ref = st.supply(ref)

    # The setup.
    (tx0, tx1, ty0, ty1), (bx0, bx1, by0, by1) = st.boxes
    gap = ty0 - by1
    length, thick = tx1 - tx0, ty1 - ty0
    for k_, v in (("q", st.q), ("m", st.m), ("Tzero", st.T0), ("xZero", st.x0[0]), ("yZero", st.x0[1]),
                  ("xDetLo", st.dmin[0]), ("yDetLo", st.dmin[1]), ("xDetHi", st.dmax[0]), ("yDetHi", st.dmax[1]),
                  ("xWorld", st.wmax[0]), ("yWorld", st.wmax[1]), ("xTopA", tx0), ("xTopB", tx1),
                  ("yTopA", ty0), ("yTopB", ty1), ("xBotA", bx0), ("xBotB", bx1), ("yBotA", by0),
                  ("yBotB", by1), ("gap", gap), ("len", length), ("thick", thick), ("hz", st.hz),
                  ("height", 2 * st.hz), ("R", st.R), ("contact", CONTACT), ("H", H), ("tMax", st.tmax)):
        doc.value(k_, v, 6)
    doc.value("Vs", vs_ref, 6, sci=True)
    doc.value("pZero", st.p0, 10)
    doc.value("vZero", st.p0 / st.m, 10)
    sv = [float(v) for v in lvl["limits"]["supply_voltages"]]
    doc.value("vSlider", max(abs(v) for v in sv), 3, sci=True)
    doc.value("vSliderMid", 0.5 * max(abs(v) for v in sv), 4, sci=True)
    doc.value("xSup", st.node[0], 3)
    doc.value("ySup", st.node[1], 3)

    # A unit cube by the same scheme against its known capacitance.
    cube = []
    for n in CUBE_REFINE:
        pc = Plates([(0.0, 1.0, 0.0, 1.0)], 0.5, (n, n, n // 2))
        cube.append(pc.C[0, 0])
    cube_inf, cube_unc, cube_ratio = richardson(*cube)
    doc.value("cubeA", cube[0], 8)
    doc.value("cubeB", cube[1], 8)
    doc.value("cubeC", cube[2], 8)
    doc.value("cubeInf", cube_inf, 8)
    doc.value("cubeRef", CUBE, 8)
    doc.value("cubeRatio", cube_ratio, 3)
    doc.value("cubeErr", abs(cube_inf - CUBE) / CUBE, 1, sci=True)
    doc.value("cubeErrLast", abs(cube[2] - CUBE) / CUBE, 1, sci=True)
    doc.check(abs(cube_inf - CUBE) < 3.0 * cube_unc + 1e-5, "the scheme reproduces the cube")
    for k_, n in zip(("cubeNA", "cubeNB", "cubeNC"), CUBE_REFINE):
        doc.value(k_, n)

    # The plates on the three meshes, the check mesh, and the engine's two panel sizes.
    def counts_for(size):
        return tuple(max(1, math.ceil(L / size - 1e-9)) for L in (length, thick, st.hz))
    meshes = {k: Plates(st.boxes, st.hz, tuple(b * k for b in BASE)) for k in REFINE + (CHECK,)}
    meshes["P"] = Plates(st.boxes, st.hz, counts_for(PANEL_PREVIEW))
    meshes["V"] = Plates(st.boxes, st.hz, counts_for(PANEL_VERIFY))
    fine = meshes[REFINE[-1]]
    for k_, key in (("nA", REFINE[0]), ("nB", REFINE[1]), ("nC", REFINE[2]), ("nD", CHECK), ("nP", "P"), ("nV", "V")):
        doc.value(k_, meshes[key].n)
    for k_, v in zip(("bx", "by", "bz"), BASE):
        doc.value(k_, v)
    for k_, key in (("cP", "P"), ("cV", "V")):
        doc.text(k_, "(" + ", ".join(str(c) for c in meshes[key].counts) + ")")
    doc.value("panelP", PANEL_PREVIEW, 3)
    doc.value("panelV", PANEL_VERIFY, 3)
    doc.value("solveRes", max(meshes[k].residual for k in REFINE), 1, sci=True)

    # The Maxwell matrix and the time constant.
    caa = [meshes[k].C[0, 0] for k in REFINE]
    cab = [meshes[k].C[0, 1] for k in REFINE]
    C, C_unc, C_ratio = richardson(*caa)
    Cab, _, _ = richardson(*cab)
    for M in meshes.values():
        doc.check(abs(M.C[0, 1] - M.C[1, 0]) < 1e-9 * abs(M.C[0, 0]) and
                  abs(M.C[0, 0] - M.C[1, 1]) < 1e-9 * abs(M.C[0, 0]), "C_AB = C_BA and C_AA = C_BB")
    for k_, v in zip(("CA", "CB", "CC"), caa):
        doc.value(k_, v, 8)
    doc.value("CD", meshes[CHECK].C[0, 0], 8)
    doc.value("Cinf", C, 6)
    doc.value("Cunc", C_unc, 1, sci=True)
    doc.value("Cratio", C_ratio, 3)
    doc.value("CP", meshes["P"].C[0, 0], 6)
    doc.value("CV", meshes["V"].C[0, 0], 6)
    doc.value("Cab", Cab, 6)
    tau = st.R * C
    doc.value("tau", tau, 5)
    doc.value("Cpar", length * 2 * st.hz / (4 * math.pi * gap), 4)
    doc.value("Cratiopar", C / (length * 2 * st.hz / (4 * math.pi * gap)), 3)
    doc.value("Iinit", vs_ref / st.R, 4, sci=True)
    doc.value("Qend", C * vs_ref, 4, sci=True)
    # The top plate alone (the lower one removed), and the share of its charge that the
    # grounded lower plate mirrors.
    iso = [Plates(st.boxes[:1], st.hz, tuple(b * k for b in BASE)).C[0, 0] for k in REFINE]
    C_iso, C_iso_unc, _ = richardson(*iso)
    doc.value("Ciso", C_iso, 5)
    doc.value("CisoUnc", C_iso_unc, 1, sci=True)
    doc.value("induced", -Cab / C, 3)
    doc.check(C_iso < C, "grounding the lower plate raises the top plate's capacitance")
    # The crossing of the plates by the undeflected line: t = (x - x0)/v0.
    v0 = st.p0 / st.m
    t_in, t_out = (tx0 - st.x0[0]) / v0, (tx1 - st.x0[0]) / v0
    t_mid = 0.5 * (t_in + t_out)
    doc.value("tIn", t_in, 4)
    doc.value("tOut", t_out, 4)
    doc.value("tMid", t_mid, 4)
    for k_, t in (("fIn", t_in), ("fMid", t_mid), ("fOut", t_out)):
        doc.value(k_, 100 * (1 - math.exp(-t / tau)), 3)
    doc.value("backAction", abs(st.q) / C / abs(vs_ref), 2, sci=True)

    # The unit system's field at the gap's centre against the uniform gap.
    xc, yc = 0.5 * (tx0 + tx1), 0.5 * (ty0 + by1)
    phic, exc, eyc = fine.field(xc, yc)
    doc.value("xc", xc, 4)
    doc.value("yc", yc, 4)
    doc.value("eyUnit", eyc, 6)
    doc.value("eyUniform", -1.0 / gap, 6)
    doc.value("eyRel", abs(eyc - (-1.0 / gap)) / (1.0 / gap), 2, sci=True)
    doc.value("phiUnit", phic, 6)
    doc.value("phiLaunch", fine.field(st.x0[0], st.x0[1])[0], 4)

    # The first-order kick along x = x0 + v0 t, y = y0 (eq:first-order), Simpson on the panels'
    # field (the finest mesh), and its uniform-gap limit in closed form (eq:uniform-kick).
    xs = st.dmin[0]
    t_star = (xs - st.x0[0]) / v0
    nq = 540
    hq = t_star / nq
    ts = [k * hq for k in range(nq + 1)]
    line = [fine.field(st.x0[0] + v0 * t, st.x0[1]) for t in ts]
    phis, eys = [f[0] for f in line], [f[2] for f in line]

    def simpson(vals, step):
        n = len(vals) - 1
        return step / 3 * sum((1 if k in (0, n) else (4 if k % 2 else 2)) * v for k, v in enumerate(vals))

    def first(stride):
        sub = slice(None, None, stride)
        tt, ee, pp = ts[sub], eys[sub], phis[sub]
        hh = hq * stride
        ch = [1 - math.exp(-t / tau) for t in tt]
        return (simpson([(t_star - t) * e for t, e in zip(tt, ee)], hh),
                simpson([(t_star - t) * c * e for t, c, e in zip(tt, ch, ee)], hh),
                simpson([c * e for c, e in zip(ch, ee)], hh),
                simpson([st.q * vs_ref / tau * math.exp(-t / tau) * p for t, p in zip(tt, pp)], hh))
    i_static, i_charge, i_p, w_first = first(1)
    coarse_first = first(2)
    doc.check(abs(coarse_first[1] - i_charge) / 15 < 1e-9 * abs(i_charge), "the first-order Simpson converges")
    y_first = st.x0[1] + st.q * vs_ref / st.m * i_charge
    py_first = st.q * vs_ref * i_p
    frac = i_charge / i_static
    doc.value("tStar", t_star, 6)
    doc.value("nq", nq)
    doc.value("hq", hq, 3)
    doc.value("yFirst", y_first, 6)
    doc.value("pyFirst", py_first, 6)
    doc.value("frac", frac, 4)
    doc.value("fracPct", 100 * frac, 3)
    doc.value("vEff", frac * vs_ref, 4, sci=True)
    doc.value("wFirst", w_first, 4)

    def kick_integral(a, t1, t2, tau_):
        """int_{t1}^{t2} (a - t)(1 - e^{-t/tau}) dt in closed form (eq:uniform-kick), and the
        same integral without the charging factor."""
        lin = a * (t2 - t1) - 0.5 * (t2 * t2 - t1 * t1)
        ex = (-tau_ * ((a - t2) * math.exp(-t2 / tau_) - (a - t1) * math.exp(-t1 / tau_))
              + tau_ * tau_ * (math.exp(-t2 / tau_) - math.exp(-t1 / tau_)))
        return lin - ex, lin
    ku, ku_static = kick_integral(t_star, t_in, t_out, tau)
    fine_ts = [t_in + (t_out - t_in) * k / 400 for k in range(401)]
    ku_num = simpson([(t_star - t) * (1 - math.exp(-t / tau)) for t in fine_ts], (t_out - t_in) / 400)
    doc.check(abs(ku_num - ku) < 1e-10 * ku, "the closed form of the uniform-gap kick")
    y_uniform = st.x0[1] - st.q * vs_ref / (st.m * gap) * ku
    doc.value("yUniform", y_uniform, 5)
    doc.value("fracUniform", ku / ku_static, 4)
    doc.value("fracUniformPct", 100 * ku / ku_static, 3)
    doc.value("fringePct", 100 * (y_first - y_uniform) / (y_first - st.x0[1]), 2)
    # The figure: the charging fraction and the unit field along the line, against t.
    doc.data("charging", [(t, 1 - math.exp(-t / tau)) for t in ts[::6]])
    doc.data("linefield", [(t, -e * gap) for t, e in zip(ts[::6], eys[::6])])

    # The solving interval: the path through the detector's lower right corner (y = y_lo at
    # x = x_hi) and its upper left corner (y = y_hi at x = x_lo), by the secant method on V_s.
    def flight(key, vs, tau_, h=H, **kw):
        M = meshes[key]
        tq = st.R * M.C[0, 0] if tau_ is None else tau_
        return Flight(st, M, Circuit(vs, tq)).run(h, **kw)

    def corner_edge(key, xc_, yc_, v_a, v_b):
        def g(v):
            r = flight(key, v, None, detector=False, until_x=(xc_,))
            return r["heights"][xc_] - yc_, r["dmin"]
        ga, _ = g(v_a)
        gb, dm = g(v_b)
        for _ in range(30):
            v_c = v_b - gb * (v_b - v_a) / (gb - ga)
            v_a, ga = v_b, gb
            v_b = v_c
            gb, dm = g(v_b)
            if abs(gb) < 1e-11:
                break
        return v_b, dm
    lift1 = y_first - st.x0[1]
    edges = {}
    for name, (xc_, yc_) in (("Lo", (st.dmax[0], st.dmin[1])), ("Hi", (st.dmin[0], st.dmax[1]))):
        # first guesses: to first order the lift is proportional to V_s (eq:first-order)
        guess = vs_ref * (yc_ - st.x0[1]) / (lift1 + (xc_ - xs) * py_first / st.p0)
        vals, dms = [], []
        for key in REFINE:
            v, dm = corner_edge(key, xc_, yc_, guess, 1.01 * guess)
            vals.append(v)
            dms.append(dm)
        v_inf, v_unc, _ = richardson(*vals)
        v_V, _ = corner_edge("V", xc_, yc_, v_inf, 1.001 * v_inf)
        edges[name] = (v_inf, v_unc, dms[-1], abs(v_V - v_inf))
        doc.value("edge" + name, v_inf, 6, sci=True)
        doc.value("edge" + name + "Unc", v_unc, 1, sci=True)
        doc.value("edge" + name + "Dmin", dms[-1], 3)
        doc.value("edge" + name + "Shift", abs(v_V - v_inf), 2)
        doc.value("edge" + name + "X", xc_, 3)
        doc.value("edge" + name + "Y", yc_, 3)
    lo_e, hi_e = sorted((edges["Lo"][0], edges["Hi"][0]))
    vmax = max(abs(v) for v in sv)
    width = hi_e - lo_e
    doc.value("width", width, 4, sci=True)
    doc.value("widthPct", 100 * width / (2 * vmax), 3)
    doc.check(lo_e > -vmax and hi_e < 0.0 and not (lo_e <= -0.5 * vmax <= hi_e),
              "the interval avoids 0, the ends and the half's middle")
    doc.check(lo_e <= vs_ref <= hi_e, "the reference inside the interval")

    # The placements of placements.json, by their role.
    roles = {}
    for k in range(1, doc.n_results()):
        vs = st.supply(doc.result(k)["placement"])
        if vs == 0.0:
            role = "Off"
        elif vs > 0.0:
            role = "Rev"
        else:
            nm, e = min(edges.items(), key=lambda kv: abs(vs - kv[1][0]))
            if abs(vs - e[0]) < 0.02 * abs(vs):
                role = nm + ("In" if lo_e <= vs <= hi_e else "Out")
            else:
                role = "Half"
        doc.check(role not in roles.values(), f"one placement per role ({role})")
        roles[k] = role
    supplies = {"Ref": vs_ref}
    supplies.update({roles[k]: st.supply(doc.result(k)["placement"]) for k in roles if roles[k] != "Off"})

    # The flights on every mesh (the reference also on the check mesh and the preview's size),
    # and the same plate charged at once (tau -> 0).
    res = {}
    for tag, vs in supplies.items():
        keys = REFINE + ("V",) + ((CHECK, "P") if tag == "Ref" else ())
        res[tag] = {key: flight(key, vs, None, table=(tag == "Ref" and key == REFINE[-1])) for key in keys}
    static = {key: flight(key, vs_ref, 0.0) for key in REFINE}

    quantities = {"t": lambda r: r["t"], "x": lambda r: r["x"][0], "y": lambda r: r["x"][1],
                  "px": lambda r: r["p"][0], "py": lambda r: r["p"][1], "kin": lambda r: r["kin"]}
    best = {}
    for tag, runs in res.items():
        doc.check(len({r["outcome"] for r in runs.values()}) == 1, f"{tag}: one outcome on every mesh")
        best[tag] = {}
        for qn, get in quantities.items():
            val, unc, ratio = richardson(*(get(runs[k]) for k in REFINE))
            dV = abs(get(runs["V"]) - val)
            dP = abs(get(runs["P"]) - val) if "P" in runs else float("nan")
            best[tag][qn] = (val, unc, ratio, dV, dP)
    rb = best["Ref"]
    r_ref = res["Ref"][REFINE[-1]]
    doc.check(r_ref["outcome"] == "Arrived", "the reference arrives")
    for qn in ("t", "y", "kin"):
        doc.check(2.0 < rb[qn][2] < 8.0, f"the reference's {qn} converges with an order between 1 and 3")
    # The check mesh against the power law fitted to the three meshes.
    yinf, _, ratio = rb["y"][:3]
    pw = math.log(ratio, 2)
    amp = (res["Ref"][REFINE[-1]]["x"][1] - yinf) * REFINE[-1] ** pw
    check_dev = abs(yinf + amp / CHECK ** pw - res["Ref"][CHECK]["x"][1])
    doc.check(check_dev < 0.1 * rb["y"][1], "the check mesh follows the power law")
    r_ref2 = flight(REFINE[-1], vs_ref, None, h=2 * H)
    err_step = err_of(r_ref, r_ref2)
    doc.value("errStep", err_step, 2, sci=True)
    doc.check(err_step < 1e-8, "the step error is far below the mesh's")

    # The reference by hand: the finest mesh's march, then the continuum values.
    doc.table("march", [r"$t$", r"$x$", r"$y$", r"$p_x$", r"$p_y$"],
              r_ref["rows"] + [(r_ref["t"], r_ref["x"][0], r_ref["x"][1], r_ref["p"][0], r_ref["p"][1])],
              digits=[4, 7, 7, 7, 7])
    doc.text("faceRef", r_ref["face"])
    doc.value("stepsRef", r_ref["steps"])
    wdev = max(r["wdev"] for runs in res.values() for r in runs.values())
    doc.value("wDev", wdev, 1, sci=True)
    doc.check(wdev < 1e-9, "the work balance holds")
    doc.value("dminRef", r_ref["dmin"], 4)
    # The image force's bound at the closest approach, against max(|qE|, T0) (PHYSICS.md 2.7).
    doc.value("imageRef", st.q ** 2 / r_ref["dmin"] ** 2 / st.T0, 1, sci=True)
    for qn, nm in (("t", "tRef"), ("y", "yRef"), ("px", "pxRef"), ("py", "pyRef"), ("kin", "kinRef")):
        doc.value(nm, rb[qn][0], 8)
        doc.value(nm + "Unc", rb[qn][1], 1, sci=True)
    for k_, key in (("yA", REFINE[0]), ("yB", REFINE[1]), ("yC", REFINE[2]), ("yD", CHECK),
                    ("yP", "P"), ("yV", "V")):
        doc.value(k_, res["Ref"][key]["x"][1], 8)
    doc.value("checkDev", check_dev, 1, sci=True)
    doc.value("orderY", pw, 3)
    doc.value("orderC", math.log(C_ratio, 2), 3)
    doc.value("dVy", rb["y"][3], 2, sci=True)
    doc.value("dPy", rb["y"][4], 2, sci=True)
    doc.value("xRef", r_ref["x"][0], 6)
    doc.value("kinLoss", st.T0 - rb["kin"][0], 4)
    doc.value("kinLossPct", 100 * (st.T0 - rb["kin"][0]) / st.T0, 3)
    doc.value("workRef", r_ref["work"], 5)
    doc.value("potEnd", r_ref["pot"], 5)
    doc.value("vEnd", 100 * (1 - math.exp(-rb["t"][0] / tau)), 3)
    doc.value("liftRef", rb["y"][0] - st.x0[1], 5)
    doc.value("liftFirst", y_first - st.x0[1], 5)
    doc.value("firstRel", abs(y_first - rb["y"][0]) / (rb["y"][0] - st.x0[1]), 2, sci=True)
    doc.value("angRef", math.degrees(math.atan2(rb["py"][0], rb["px"][0])), 4)
    doc.data("pathref", r_ref["path"])
    for tag in supplies:
        if tag != "Ref":
            doc.data("path" + tag.lower(), res[tag][REFINE[-1]]["path"])
    # The static plate (charged at once): where it crosses the detector's face, and its end.
    sy, _, _ = richardson(*(static[k]["x"][1] for k in REFINE))
    doc.text("staticOut", static[REFINE[-1]]["outcome"])
    doc.value("staticY", sy, 5)
    doc.data("pathstatic", static[REFINE[-1]]["path"])
    sh = [flight(k, vs_ref, 0.0, detector=False, until_x=(xs,))["heights"][xs] for k in REFINE]
    doc.value("staticYDet", richardson(*sh)[0], 4)
    # The off placement: no field at all.
    off = Flight(st, fine, Circuit(0.0, tau)).run(H)
    doc.check(off["outcome"] == "LeftBounds" and off["x"][1] == st.x0[1], "the supply off flies straight out")
    doc.value("offT", off["t"], 8)
    doc.text("offFace", off["face"])
    for tag, vs in supplies.items():
        if tag == "Ref":
            continue
        rr = res[tag][REFINE[-1]]
        doc.text(tag + "Out", rr["outcome"])
        doc.text(tag + "Face", rr["face"])
        for qn in ("t", "x", "y"):
            doc.value(tag + qn.upper(), best[tag][qn][0], 6)
        hd = [flight(k, vs, None, detector=False, until_x=(xs,))["heights"][xs] for k in REFINE]
        doc.value(tag + "YDet", richardson(*hd)[0], 4)
        doc.value(tag + "Vs", vs, 4, sci=True)
        if tag.startswith(("Lo", "Hi")):
            e = edges[tag[:2]]
            margin = abs(vs - e[0])
            # Clear of its edge by more than the game's mesh can move the edge: SAFETY times our
            # scheme's shift at the verification's panel size, plus the edge's own uncertainty.
            doc.check(margin > SAFETY * e[3] + e[1], f"{tag} clear of its edge")
            doc.check((rr["outcome"] == "Arrived") == tag.endswith("In"), f"{tag}: the verdict the interval says")
            doc.value(tag + "Margin", 100 * margin / abs(e[0]), 2)
            doc.value(tag + "Slope", best[tag]["py"][0] / best[tag]["px"][0], 3)
    doc.value("edgeAllow", SAFETY * max(e[3] for e in edges.values()) + max(e[1] for e in edges.values()), fixed=0)

    # ------------------------------------------------------------------ the comparison
    # Tolerances, set before comparing: our continuum value is uncertain by its Richardson
    # correction (unc) and the step error; the game's verified run is a constant-panel mesh at
    # the verification's panel size, whose error we take as SAFETY times our own scheme's at
    # that size (dV); its preview likewise at the preview's size (dP).
    def tol_of(b, which="V"):
        _val, unc, _r, dV, dP = b
        return max(FLOOR, SAFETY * (dV if which == "V" else dP) + unc + 10 * err_step)

    g = doc.flight(0)
    gp = doc.flight(0, run="preview")
    doc.compare("RefOut", "outcome", r_ref["outcome"], g["outcome"])
    doc.compare("RefT", r"$t_\mathrm{e}$", rb["t"][0], g["end"]["t"], tol_of(rb["t"]))
    doc.compare("RefX", r"$x_\mathrm{e}$", rb["x"][0], g["end"]["x"][0], tol_of(rb["x"]))
    doc.compare("RefY", r"$y_\mathrm{e}$", rb["y"][0], g["end"]["x"][1], tol_of(rb["y"]))
    gk = 0.5 * (g["end"]["p"][0] ** 2 + g["end"]["p"][1] ** 2) / st.m
    doc.compare("RefK", r"$T_\mathrm{e}$", rb["kin"][0], gk, tol_of(rb["kin"]))
    doc.compare("RefPT", r"preview: $t_\mathrm{e}$", rb["t"][0], gp["end"]["t"], tol_of(rb["t"], "P"))
    doc.compare("RefPY", r"preview: $y_\mathrm{e}$", rb["y"][0], gp["end"]["x"][1], tol_of(rb["y"], "P"))
    doc.value("tolY", tol_of(rb["y"]), 2, sci=True)
    doc.value("tolPY", tol_of(rb["y"], "P"), 2, sci=True)
    doc.value("tolT", tol_of(rb["t"]), 2, sci=True)
    doc.value("tolK", tol_of(rb["kin"]), 2, sci=True)
    doc.value("dVt", rb["t"][3], 2, sci=True)
    doc.value("dVk", rb["kin"][3], 2, sci=True)
    # The end height's sensitivity to tau: what the comparison resolves of the circuit.
    tq = st.R * fine.C[0, 0]
    hts = [Flight(st, fine, Circuit(vs_ref, f * tq)).run(H, detector=False, until_x=(xs,))["heights"][xs]
           for f in (0.99, 1.01)]
    sens = (hts[1] - hts[0]) / 0.02
    doc.value("sensTau", sens, 3)
    doc.value("tauResolved", 100 * tol_of(rb["y"]) / abs(sens), 1)


    for k, role in roles.items():
        gk_ = doc.flight(k)
        if role == "Off":
            title = "supply off: "
            doc.compare("OffOut", title + "outcome", off["outcome"], gk_["outcome"])
            doc.compare("OffT", title + r"$t_\mathrm{e}$", off["t"], gk_["end"]["t"], FLOOR)
            doc.compare("OffY", title + r"$y_\mathrm{e}$", off["x"][1], gk_["end"]["x"][1], FLOOR)
            continue
        b = best[role]
        title = rf"$\num{{{supplies[role]:.6g}}}$: "
        doc.compare(role + "Out", title + "outcome", res[role][REFINE[-1]]["outcome"], gk_["outcome"])
        doc.compare(role + "Te", title + r"$t_\mathrm{e}$", b["t"][0], gk_["end"]["t"], tol_of(b["t"]))
        if res[role][REFINE[-1]]["outcome"] == "Arrived":    # a world's edge fixes x otherwise
            doc.compare(role + "Xe", title + r"$x_\mathrm{e}$", b["x"][0], gk_["end"]["x"][0], tol_of(b["x"]))
        doc.compare(role + "Ye", title + r"$y_\mathrm{e}$", b["y"][0], gk_["end"]["x"][1], tol_of(b["y"]))

