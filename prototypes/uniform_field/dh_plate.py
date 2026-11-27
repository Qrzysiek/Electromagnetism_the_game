"""The continuum reference for U2 (crates/physics/tests/uniform_field.rs): an isolated
rectangle of the Drude metal in a uniform field E0 along x, its carriers in equilibrium
(Debye-Hueckel, linearized Poisson-Boltzmann): inside the plate laplace(phi) = phi/lambda_D^2,
outside laplace(phi) = 0, phi and its normal derivative continuous at the walls (the hard walls
hold no surface charge: the screening charge is the Debye layer), phi -> -E0 x + 2 p x / r^2
far away (k = 1, z-invariant: a line dipole's potential 2 p cos(theta)/r). The dipole per unit
length p = -(1/(4 pi lambda_D^2)) int_plate x phi dA (the carriers' charge -phi/(4 pi
lambda_D^2) per area). Number conservation holds by symmetry (phi odd in x).

Solved by finite differences on the quadrant x, y >= 0 (phi odd in x: 0 on x = 0; even in y:
reflected at y = 0), out to L with the far field's dipole iterated. The screening term's jump at
the walls makes it first order in h (its differences halve with h: 16.278, 16.197, 16.155 at
h = 0.05, 0.025, 0.0125 for U2's plate), so the extrapolation is 2 p(h/2) - p(h): 16.11. The
domain: L = 20 and 40 agree within 2e-4. Checked against the perfect conductor (lambda_D -> 0:
17.96-18.00 against the BEM's floating box, 18.00).

    py -3.14 prototypes/uniform_field/dh_plate.py half_w half_h lambda_D [L] [h]
"""
import math
import sys

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


def solve(hw, hh, lam, big, h, e0=1.0):
    nx, ny = int(round(big / h)), int(round(big / h))
    xs = (np.arange(nx) + 1) * h          # x = h .. big (x = 0: phi = 0)
    ys = np.arange(ny) * h                # y = 0 .. big - h (y = 0: mirror)
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    inside = (X <= hw + 1e-12) & (Y <= hh + 1e-12)
    kappa2 = np.where(inside, 1.0 / lam ** 2, 0.0) if lam > 0 else None
    n = nx * ny
    idx = np.arange(n).reshape(nx, ny)
    rows, cols, vals = [], [], []

    def add(r, c, v):
        rows.append(r)
        cols.append(c)
        vals.append(v)

    # The 5-point Laplacian minus kappa^2 (inside). Boundaries: x = 0 is phi = 0 (a neighbour
    # dropped), y = 0 mirrored (the neighbour below is the one above), x = big + h and y = big
    # Dirichlet with the far field (moved to the right-hand side).
    diag = -4.0 / h ** 2 - (kappa2.ravel() if kappa2 is not None else 0.0)
    add(idx.ravel(), idx.ravel(), diag)
    # x neighbours
    add(idx[1:, :].ravel(), idx[:-1, :].ravel(), np.full((nx - 1) * ny, 1.0 / h ** 2))
    add(idx[:-1, :].ravel(), idx[1:, :].ravel(), np.full((nx - 1) * ny, 1.0 / h ** 2))
    # y neighbours (mirror at y = 0: the point at y = 0 couples twice to y = h)
    add(idx[:, 1:].ravel(), idx[:, :-1].ravel(), np.full(nx * (ny - 1), 1.0 / h ** 2))
    up = np.full((nx, ny - 1), 1.0 / h ** 2)
    up[:, 0] *= 2.0
    add(idx[:, :-1].ravel(), idx[:, 1:].ravel(), up.ravel())
    A = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(n, n))
    solve_a = spla.factorized(A.tocsc())
    p = 0.0
    for _ in range(4):
        far = lambda x, y: -e0 * x + 2.0 * p * x / (x * x + y * y)  # noqa: E731
        b = np.zeros((nx, ny))
        b[-1, :] -= far(big + h, ys) / h ** 2
        b[:, -1] -= far(xs, big) / h ** 2
        phi = solve_a(b.ravel()).reshape(nx, ny)
        # The carriers' charge per area -phi/(4 pi lambda^2); the dipole over the whole plate
        # (four quadrants: x phi is even in both).
        w = np.where(ys[None, :] == 0.0, 0.5, 1.0)  # the y = 0 row is shared with its mirror
        rho = -phi / (4.0 * math.pi * lam ** 2)
        p = 4.0 * float(np.sum(np.where(inside, X * rho * w, 0.0))) * h * h
    return p


if __name__ == "__main__":
    hw, hh, lam = (float(a) for a in sys.argv[1:4])
    big = float(sys.argv[4]) if len(sys.argv) > 4 else 8.0 * max(hw, hh)
    h = float(sys.argv[5]) if len(sys.argv) > 5 else 0.05
    p1 = solve(hw, hh, lam, big, h)
    p2 = solve(hw, hh, lam, big, 0.5 * h)
    print(f"plate {2 * hw} x {2 * hh}, lambda_D {lam}, L {big}: p/E0 = {p1:.5f} (h {h}), "
          f"{p2:.5f} (h {h / 2}), extrapolated (first order) {2 * p2 - p1:.5f}")
