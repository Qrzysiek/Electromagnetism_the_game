"""The continuum reference for a metal's AC response to a uniform field (step 2 of the uniform
AC field, DEC-52): the AC generalization of dh_plate.py. An isolated prism of the Drude metal
(section: a rectangle or a disc) in E0 e^{i w t} along x, its carriers a charged fluid
(the hydrodynamic Drude model, linearized, quasi-static):

    j = -sigma(w) grad psi,   psi = phi + 4 pi lambda^2 rho,   i w rho + div j = 0,
    laplace(phi) = -4 pi rho (k = 1, z-invariant),

sigma(w) the bulk conductivity of the game's Boltzmann equation (crates/physics/tests/common
`mobility`: random hard-disc cores, collision rate kappa v, speeds redrawn from g(v)),
lambda^2 = beta^2/w_p^2 the pressure's length: beta^2 = v_T^2 (isothermal: the static limit is
Debye-Hueckel, dh_plate.py), 3 v_T^2 (collisionless, Bohm-Gross), or "halevi", the two
interpolated by the momentum's relaxation rate (`Metal.lam2`; U4's reference); the walls
specular and closed (n . grad psi = 0: no carrier crosses), phi and its normal derivative
continuous there (the charge is the volume's, a screening layer), phi -> -E0 x + 2 p x / r^2 far
away. The response chi = p/E0 (p = Im(chi E0 e^{iwt}) for a drive E0 sin wt, as U4 in
crates/physics/tests/uniform_field.rs measures it).

Finite volumes on the quadrant x, y >= 0, cell-centred (phi, rho odd in x, even in y), the
walls on cell faces, the dipole p an unknown of the system (the far field's ghost cells carry
it), the octupole and beyond dropped at the outer boundary (|x|, |y| = L). Checked (2026-11-27):
against the disc's exact solution (`disc_exact`; R 8 of U4's resonant metal, w 0-11), first
order in h as a staircased circle is (5.9e-3 at h 0.05, 2.8e-3 at 0.025 at w 6.5; at most
9.4e-3 and 4.6e-3 over the range), L = 24 and 48 alike; the rectangles' walls lie on faces:
h 0.1 and 0.05 within 0.5 % at every w; U2's plate's static moment 16.105 at h 0.05 against
dh_plate.py's 16.11.

The square plate does not ring at one frequency: its corners spread the dipole's response
over a band of modes (a disc of the same metal peaks sharply at w_p/sqrt 2), so the lumped
one-pole model chi = alpha/(1 + i w alpha/(A sigma)) misses it near resonance (U4's plate
16 x 16: a main peak at w ~ 6.1-6.25, |chi| 149, a dip at ~7.1 and a second hump at ~7.9,
where the lumped model rings at 7 with |chi| 242).

    py -3.14 prototypes/uniform_field/hydro_plate.py check
    py -3.14 prototypes/uniform_field/hydro_plate.py sweep <case> [h] [L]   (case: u4, u5)
"""
import cmath
import math
import sys

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import scipy.special as ss

COS_THETA = -1.0 / 3.0


def mobility(kappa, omega):
    """The Boltzmann equation's mean velocity per unit acceleration, thermal speed 1 (the Rust
    tests' `common::mobility`, the same Simpson rule on [0, 14])."""
    n, top = 28_000, 14.0
    v = np.linspace(0.0, top, n + 1)
    w = np.ones(n + 1)
    w[1:-1:2] = 4.0
    w[2:-1:2] = 2.0
    k = kappa / (kappa * v + 1j * omega) if omega != 0.0 else np.where(v > 0, 1.0 / np.maximum(v, 1e-300), 0.0)
    e = np.exp(-0.5 * v * v)
    p = np.sum(w * v ** 3 * e / (2.0 * math.pi) * k) * (top / n) / 3.0
    q = np.sum(w * v * math.sqrt(2.0 / math.pi) * v * v * e * k) * (top / n) / 3.0
    return complex(p / (1.0 - COS_THETA * q) * (math.pi / kappa))


class Metal:
    """A carrier fluid: background charge density `density` (|q/m| = 1), thermal speed `v_t`,
    mean free path `ell`; `beta2` the pressure's coefficient over v_t^2 (1 isothermal, 3
    adiabatic one-dimensional)."""

    def __init__(self, density, v_t, ell, beta2=1.0):
        self.density, self.v_t, self.ell, self.beta2 = density, v_t, ell, beta2
        self.omega_p = math.sqrt(4.0 * math.pi * density)

    def sigma(self, omega):
        # mu_v(kappa, w) = mu_1(kappa, w/v)/v.
        return mobility(1.0 / self.ell, omega / self.v_t) * self.density / self.v_t

    def lam2(self, omega=0.0):
        """lambda^2 = beta^2/w_p^2; beta2 "halevi": the pressure's coefficient interpolated
        between the isothermal (collisions faster than the drive) and the collisionless
        values, v_t^2 (nu + 3 i w)/(nu + i w) with nu = Re(rho/sigma(w)) the momentum's
        relaxation rate (Halevi, Phys. Rev. B 51, 7497 (1995), for the classical gas: the
        pressure tensor's moment equation relaxing to the bath's n kT)."""
        if self.beta2 == "halevi":
            if omega == 0.0:
                b2 = 1.0
            else:
                nu = (self.density / self.sigma(omega)).real
                b2 = (nu + 3j * omega) / (nu + 1j * omega)
        else:
            b2 = self.beta2
        return b2 * self.v_t ** 2 / self.omega_p ** 2


def solve(mask_fn, metal, omega, h, big):
    """chi = p/E0 of the prism whose quadrant section is `mask_fn(x, y)` (cell centres), on a
    grid of spacing h over [0, big]^2."""
    nx = ny = int(round(big / h))
    xs = (np.arange(nx) + 0.5) * h
    ys = (np.arange(ny) + 0.5) * h
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    inside = mask_fn(X, Y)
    nphi = nx * ny
    idx = np.arange(nphi).reshape(nx, ny)
    rid = -np.ones((nx, ny), dtype=np.int64)
    nrho = int(inside.sum())
    rid[inside] = nphi + np.arange(nrho)
    ip = nphi + nrho                       # the dipole's unknown
    n = ip + 1
    rows, cols, vals = [], [], []
    rhs = np.zeros(n, dtype=complex)
    h2 = 1.0 / (h * h)
    sig = metal.sigma(omega) if omega != 0.0 else None
    lam2 = metal.lam2(omega)
    fp = 4.0 * math.pi

    def add(r, c, v):
        rows.append(np.asarray(r).ravel())
        cols.append(np.asarray(c).ravel())
        vals.append(np.broadcast_to(np.asarray(v, dtype=complex), np.asarray(r).shape).ravel())

    # Poisson: sum of neighbours - 4 phi + 4 pi h^2 rho = 0 (scaled by 1/h^2).
    diag = np.full((nx, ny), -4.0 * h2, dtype=complex)
    diag[0, :] -= h2                      # x = 0: the ghost is -phi
    diag[:, 0] += h2                      # y = 0: the ghost is +phi
    add(idx, idx, diag)
    add(idx[1:, :], idx[:-1, :], h2)
    add(idx[:-1, :], idx[1:, :], h2)
    add(idx[:, 1:], idx[:, :-1], h2)
    add(idx[:, :-1], idx[:, 1:], h2)
    add(idx[inside], rid[inside], fp)
    # Far ghosts: phi = -x + 2 p x / r^2 (E0 = 1) at the ghost centres.
    gx = (nx + 0.5) * h
    r2 = gx * gx + ys * ys
    add(idx[-1, :], np.full(ny, ip), 2.0 * gx / r2 * h2)
    rhs[idx[-1, :]] += gx * h2
    gy = (ny + 0.5) * h
    r2 = xs * xs + gy * gy
    add(idx[:, -1], np.full(nx, ip), 2.0 * xs / r2 * h2)
    rhs[idx[:, -1]] += xs * h2

    # Charge: i w rho - sigma * (Neumann laplacian of psi) = 0; static: psi = 0 (phi odd, the
    # constant 0), i.e. phi + 4 pi lambda^2 rho = 0.
    rr = rid[inside]
    if omega == 0.0:
        add(rr, idx[inside], 1.0)
        add(rr, rr, fp * lam2)
    else:
        add(rr, rr, 1j * omega)
        ii, jj = np.nonzero(inside)
        # psi_c's coefficient from each face: -sigma/h^2 * (psi_nb - psi_c).
        def face(nb_ok, ni, nj):
            c = rid[ii[nb_ok], jj[nb_ok]]
            nb_phi = idx[ni, nj]
            nb_rho = rid[ni, nj]
            me_phi = idx[ii[nb_ok], jj[nb_ok]]
            s = -sig * h2
            add(c, nb_phi, s)
            add(c, nb_rho, s * fp * lam2)
            add(c, me_phi, -s)
            add(c, c, -s * fp * lam2)
        for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            ni, nj = ii + di, jj + dj
            valid = (ni >= 0) & (nj >= 0) & (ni < nx) & (nj < ny)
            ok = np.zeros_like(valid)
            ok[valid] = inside[ni[valid], nj[valid]]
            face(ok, ni[ok], nj[ok])
            if di == -1:
                # x = 0: the ghost is -psi_c, the face's difference -2 psi_c.
                g = ni < 0
                c = rid[ii[g], jj[g]]
                s = -sig * h2
                add(c, idx[ii[g], jj[g]], -2.0 * s)
                add(c, c, -2.0 * s * fp * lam2)
    # The dipole: p - 4 h^2 sum x rho = 0.
    add([ip], [ip], 1.0)
    add(np.full(nrho, ip), rid[inside], -4.0 * h * h * X[inside])
    A = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(n, n))
    sol = spla.spsolve(A, rhs)
    return complex(sol[ip])


def rect(hw, hh):
    return lambda X, Y: (X < hw) & (Y < hh)


def disc(radius):
    return lambda X, Y: X * X + Y * Y < radius * radius


def disc_exact(radius, metal, omega):
    """The hydrodynamic disc (a cylinder along z) in E0 = 1: inside rho = C I1(k r) cos t,
    phi = (a r - 4 pi C I1(k r)/k^2) cos t, outside (-r + 2p/r) cos t; phi, phi' continuous,
    psi' = 0 at r = R. k^2 = (1 + i w/(4 pi sigma))/lambda^2."""
    lam2 = metal.lam2(omega)
    if omega == 0.0:
        k2 = 1.0 / lam2
    else:
        k2 = (1.0 + 1j * omega / (4.0 * math.pi * metal.sigma(omega))) / lam2
    k = cmath.sqrt(k2)
    z = k * radius
    i1, i1p = ss.iv(1, z), ss.ivp(1, z)
    fp = 4.0 * math.pi
    # unknowns a, C, p:
    m = np.array([
        [1.0, fp * (lam2 - 1.0 / k2) * k * i1p, 0.0],           # psi'(R) = 0
        [radius, -fp * i1 / k2, -2.0 / radius],                  # phi(R)
        [1.0, -fp * i1p / k, 2.0 / radius ** 2],                 # phi'(R)
    ], dtype=complex)
    b = np.array([0.0, -radius, -1.0], dtype=complex)
    a, c, p = np.linalg.solve(m, b)
    return complex(p)


def lumped(alpha, area, metal, omega):
    """The lumped Drude model chi = alpha/(1 + i w alpha/(A sigma))."""
    return alpha / (1.0 + 1j * omega * alpha / (area * metal.sigma(omega)))


CASES = {
    # U2's plate of the tests' metal (driven_plate.rs's u4), and the level candidate (u5).
    "u4": dict(hw=6.0, hh=3.0, metal=(1.0, 1.0, 0.5), omegas=[0.5, 1.0, 2.0, 3.0, 5.0]),
    "u5": dict(hw=8.0, hh=8.0, metal=(8.0, 2.0, 4.0),
               omegas=[3.0, 5.0, 6.0, 6.5, 7.0, 7.5, 8.0, 9.0, 11.0]),
}


def check():
    m = Metal(8.0, 2.0, 4.0)
    for radius in (8.0,):
        for omega in (0.0, 5.0, 6.5, 7.0, 9.0):
            ex = disc_exact(radius, m, omega)
            fd = [solve(disc(radius), m, omega, h, 4.0 * radius) for h in (0.1, 0.05)]
            print(f"disc R {radius}, w {omega}: exact {ex:.4f}; FD h 0.1 {fd[0]:.4f}, "
                  f"h 0.05 {fd[1]:.4f}; |FD/exact| - 1: {abs(fd[1] / ex) - 1:+.2e}")


def sweep(case, h, big):
    """chi at the case's frequencies: Halevi's pressure (U4's reference), the isothermal and
    the collisionless brackets, and the lumped model."""
    c = CASES[case]
    shape = rect(c["hw"], c["hh"])
    m = Metal(*c["metal"], beta2="halevi")
    alpha = solve(shape, m, 0.0, h, big).real
    area = 4.0 * c["hw"] * c["hh"]
    print(f"{case}: alpha {alpha:.4f} (h {h}, L {big}); w_p {m.omega_p:.3f}, "
          f"lambda_D {math.sqrt(m.lam2().real):.3f}")
    for omega in c["omegas"]:
        chi = solve(shape, m, omega, h, big)
        b1 = solve(shape, Metal(*c["metal"], beta2=1.0), omega, h, big)
        b3 = solve(shape, Metal(*c["metal"], beta2=3.0), omega, h, big)
        lump = lumped(alpha, area, m, omega)
        print(f"  w {omega}: chi {chi.real:8.3f} {chi.imag:+8.3f}i |{abs(chi):7.3f}| "
              f"(beta^2 1: |{abs(b1):7.3f}|, 3: |{abs(b3):7.3f}|); lumped |{abs(lump):7.3f}|")


if __name__ == "__main__":
    if sys.argv[1] == "check":
        check()
    else:
        sweep(sys.argv[2], float(sys.argv[3]) if len(sys.argv) > 3 else 0.05,
              float(sys.argv[4]) if len(sys.argv) > 4 else 32.0)
