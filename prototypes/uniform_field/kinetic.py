"""The bulk longitudinal response chi_L(k, w) of the game's Drude metal from its Boltzmann
equation (PHYSICS.md 2.11, the Drude metal): carriers in 2D, thermal speed v_t, colliding at
the rate kappa v with random hard-disc cores (a specular bounce: the scattering angle
Theta = pi - 2 asin(u), u uniform on [-1, 1]) and leaving with a speed drawn from
g(v) = sqrt(2/pi) v^2 e^{-v^2/2} (v_t = 1), the lattice a bath. Linearized about the
Maxwellian in a potential phi e^{i(w t + k x)}:

    (i w + kappa v) f + i k v cos(theta) f - (g(v)/v) [P * R](theta) = (q/m) E . v f0 / v_t^2,
    R(theta) = int kappa v f v dv,   E = -i k phi x_hat,

in angular harmonics f = sum_m f_m(v) e^{i m theta} (even in theta: f_{-m} = f_m), the
collision's gain diagonal in m with lambda_m = <cos m Theta> (lambda_1 = -1/3), the speeds on a
Gauss-Legendre rule; the gain's integrals R_m eliminated (a small dense system). The induced
charge rho = -(k^2/(4 pi)) chi_L phi.

Checks (`check`): the static limit 1/(k lambda_D)^2 (Boltzmann's equilibrium in the bath),
the collisionless limit (kappa -> 0) against the plasma dispersion function, and k -> 0
against the local 4 pi sigma(w)/(i w) of hydro_plate.mobility (the Rust tests' mobility).

    py -3.14 prototypes/uniform_field/kinetic.py check
"""
import math
import sys

import numpy as np
import scipy.special as ss

sys.path.insert(0, __import__("os").path.dirname(__file__))
import hydro_plate as hp  # noqa: E402


def lambdas(m_max):
    """<cos m Theta> for the hard disc's specular bounce, m = 0..m_max."""
    s, w = np.polynomial.legendre.leggauss(400)
    s = 0.5 * math.pi * s                    # asin(u) on [-pi/2, pi/2]
    w = 0.5 * math.pi * w * np.cos(s)        # du = cos s ds
    theta = math.pi - 2.0 * s
    return np.array([0.5 * np.sum(w * np.cos(m * theta)) for m in range(m_max + 1)])


class Kinetic:
    """The bulk response of a metal of charge density `density` (|q/m| = 1), thermal speed
    `v_t`, mean free path `ell` (kappa = 1/ell)."""

    def __init__(self, density, v_t, ell, m_max=120, n_v=240, v_max=9.0):
        self.density, self.v_t, self.kappa = density, v_t, 1.0 / ell
        self.m_max = m_max
        x, w = np.polynomial.legendre.leggauss(n_v)
        self.v = 0.5 * v_max * (x + 1.0)
        self.w = 0.5 * v_max * w
        self.lam = lambdas(m_max)
        v = self.v
        self.f0 = np.exp(-0.5 * v * v) / (2.0 * math.pi)
        self.g = math.sqrt(2.0 / math.pi) * v * v * np.exp(-0.5 * v * v)

    def chi(self, k, omega):
        """chi_L(k, w) at the metal's thermal speed: chi_{v_t}(k, w) = chi_1(k, w/v_t)/v_t^2."""
        return self._chi1(k, omega / self.v_t) / self.v_t ** 2

    def _chi1(self, k, omega):
        m1 = self.m_max + 1
        v, kap = self.v, self.kappa
        nv = len(v)
        # T(v): (i w + kappa v) on the diagonal; streaming i k v/2 (f_{m-1} + f_{m+1}), with
        # f_{-1} = f_1 in row 0 (i k v f_1).
        T = np.zeros((nv, m1, m1), dtype=complex)
        idx = np.arange(m1)
        T[:, idx, idx] = (1j * omega + kap * v)[:, None]
        off = (0.5j * k * v)[:, None]
        T[:, idx[:-1], idx[1:]] = off
        T[:, idx[1:], idx[:-1]] = off
        T[:, 0, 1] = 1j * k * v
        # The drive (per unit n0 (q/m) phi, v_t = 1): (q/m) E_x v cos(theta) f0 with
        # E_x = -i k phi: in harmonic 1, -i k v f0 / 2.
        D = np.zeros((nv, m1), dtype=complex)
        D[:, 1] = -0.5j * k * v * self.f0
        Tinv = np.linalg.inv(T)
        a = np.einsum("vij,vj->vi", Tinv, D)                          # T^-1 D
        # R = K f, K_m = sum_j w_j kappa v_j^2 (.)_m; f = T^-1 (D + (g/v) Lambda R).
        wk = self.w * kap * v * v
        rhs = np.einsum("v,vi->i", wk, a)
        G = np.einsum("v,vij->ij", self.w * kap * v * self.g, Tinv) * self.lam[None, :]
        R = np.linalg.solve(np.eye(m1) - G, rhs)
        gain = (self.g / v)[:, None] * (self.lam * R)[None, :]
        f = a + np.einsum("vij,vj->vi", Tinv, gain)
        n1 = 2.0 * math.pi * np.sum(self.w * v * f[:, 0])
        # rho = q n0 n1 (per unit n0 (q/m) phi): chi = -4 pi density n1 / k^2.
        return complex(-4.0 * math.pi * self.density * n1 / (k * k))


def chi_angles(kin, k, omega, n_theta=4096):
    """An independent discretization of the same equation (the check of `Kinetic.chi`): f on a
    grid of n_theta angles, the streaming divided out exactly, f = (D + gain)/(i w + kappa v
    + i k v cos theta), the gain the convolution of R with the bounce's angular law
    P(Theta) = |sin(Theta/2)|/4 (Theta = pi - 2 asin u), by FFT; R eliminated as before, over
    its angular samples."""
    w_, v_t = omega / kin.v_t, kin.v_t
    th = 2.0 * math.pi * np.arange(n_theta) / n_theta
    dth = 2.0 * math.pi / n_theta
    p = 0.25 * np.abs(np.sin(0.5 * th))      # P(Theta), Theta = th (its integral is 1)
    p_hat = np.fft.fft(p) * dth              # convolution weights
    v, wv = kin.v, kin.w
    den = 1j * w_ + kin.kappa * v[:, None] + 1j * k * v[:, None] * np.cos(th)[None, :]
    D = (-1j * k * v[:, None] * np.cos(th)[None, :]) * kin.f0[:, None]
    a = D / den                              # (v, theta)
    # R(theta) = sum_j w_j kappa v_j^2 f(v_j, theta); f = a + (g/v) (P * R) / den.
    # In Fourier space over theta the convolution is diagonal; the division by den is not, so
    # solve for R on the angle grid: R = r0 + M R, M = sum_j w_j kappa v_j g_j diag(1/den_j) C,
    # C the circulant of P. Iterate (the gain's spectral radius is below 1: collisions conserve
    # number, and the streaming and the drive's frequency damp the rest).
    wk = wv * kin.kappa * v * v
    r0 = np.einsum("v,vt->t", wk, a)
    coef = np.einsum("v,vt->t", wv * kin.kappa * v * kin.g, 1.0 / den)
    R = r0.copy()
    for _ in range(2000):
        conv = np.fft.ifft(np.fft.fft(R) * p_hat)
        new = r0 + coef * conv
        if np.max(np.abs(new - R)) < 1e-13 * np.max(np.abs(new)):
            R = new
            break
        R = new
    conv = np.fft.ifft(np.fft.fft(R) * p_hat)
    f = a + (kin.g / v)[:, None] * conv[None, :] / den
    n1 = np.sum(wv * v * np.sum(f, axis=1) * dth)
    return complex(-4.0 * math.pi * kin.density * n1 / (k * k)) / v_t ** 2


def log_cell(u, v):
    """F(u, v) = uv ln(u^2 + v^2) - 3uv + u^2 atan(v/u) + v^2 atan(u/v): d^2F/du dv =
    ln(u^2 + v^2) (PHYSICS.md 2.11, `zinv::rect_integrals`)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        r2 = u * u + v * v
        t1 = np.where(r2 > 0, u * v * np.log(np.where(r2 > 0, r2, 1.0)), 0.0)
        t3 = np.where(u != 0, u * u * np.arctan(v / np.where(u != 0, u, 1.0)), 0.0)
        t4 = np.where(v != 0, v * v * np.arctan(u / np.where(v != 0, v, 1.0)), 0.0)
    return t1 - 3.0 * u * v + t3 + t4


def plate(response, a, b, h, e0=1.0, softening=0.0, tol=1e-10):
    """chi = p/E0 of an isolated a x b plate whose carriers answer the potential as the bulk
    medium unfolded by its specular walls does (Kliewer-Fuchs): the potential inside on cells
    of side h, its even extension's cosine series (DCT-II: the walls on cell faces), each mode
    k = (n pi/a, m pi/b) giving the charge -(k^2/4 pi) chi(|k|) (`response(k)`, vectorized),
    smoothed by the macroparticles' rods of radius `softening` (a disc's form factor
    2 J1(kh)/kh, applied once: a rod's field is felt at a point), and the potential its own
    charge makes in free space (-2 ln r, cell-integrated, by FFT), self-consistent with the
    applied -E0 (x - a/2) (GMRES)."""
    import scipy.fft as sf
    import scipy.sparse.linalg as spla
    nx, ny = int(round(a / h)), int(round(b / h))
    kx = np.pi * np.arange(nx) / a
    ky = np.pi * np.arange(ny) / b
    K = np.hypot(kx[:, None], ky[None, :])
    with np.errstate(invalid="ignore", divide="ignore"):
        chi = response(np.where(K > 0, K, 1.0))
    mult = np.where(K > 0, -(K * K / (4.0 * math.pi)) * chi, 0.0)
    if softening > 0:
        z = K * softening
        mult = mult * np.where(z > 0, 2.0 * ss.j1(z) / np.where(z > 0, z, 1.0), 1.0)
    # The free-space kernel on the doubled grid: the potential at a cell's centre of unit
    # density on the cell offset by (i, j) cells, -[F] over the cell.
    ii = np.arange(-nx + 1, nx)[:, None] * h
    jj = np.arange(-ny + 1, ny)[None, :] * h
    hh = 0.5 * h
    ker = -(log_cell(ii + hh, jj + hh) - log_cell(ii - hh, jj + hh)
            - log_cell(ii + hh, jj - hh) + log_cell(ii - hh, jj - hh))
    shape = (2 * nx - 1 + nx, 2 * ny - 1 + ny)
    ker_hat = sf.fft2(ker, s=shape)

    def coulomb(rho):
        out = sf.ifft2(sf.fft2(rho, s=shape) * ker_hat)
        return out[nx - 1:2 * nx - 1, ny - 1:2 * ny - 1]

    def charge(phi):
        return sf.idctn(sf.dctn(phi, type=2, norm="ortho") * mult, type=2, norm="ortho")

    xs = (np.arange(nx) + 0.5) * h
    applied = np.broadcast_to(-e0 * (xs - 0.5 * a)[:, None], (nx, ny)).astype(complex)

    def op(vec):
        phi = vec.reshape(nx, ny)
        return (phi - coulomb(charge(phi))).ravel()

    A = spla.LinearOperator((nx * ny, nx * ny), matvec=op, dtype=complex)
    phi, info = spla.gmres(A, applied.ravel(), rtol=tol, restart=200, maxiter=50)
    if info != 0:
        raise RuntimeError(f"GMRES did not converge ({info})")
    rho = charge(phi.reshape(nx, ny))
    return complex(np.sum((xs - 0.5 * a)[:, None] * rho) * h * h / e0)


def tabulated(kin, omega, k_max, n_k=160, k_min=0.05, n_theta=4096):
    """chi_L(k, w) on a logarithmic grid of k (`chi_angles`), interpolated in log k (its real
    and imaginary parts); below k_min its value there (the local limit is reached well
    before: chi(k) - chi(0) ~ k^2)."""
    ks = np.geomspace(k_min, k_max, n_k)
    vals = np.array([chi_angles(kin, k, omega, n_theta=n_theta) for k in ks])
    lk = np.log(ks)

    def response(K):
        x = np.log(np.clip(K, k_min, k_max))
        return np.interp(x, lk, vals.real) + 1j * np.interp(x, lk, vals.imag)

    return response


def kinetic_plate(case, omega, h=0.05, softening=0.05, n_v=640, n_k=160):
    """chi of hydro_plate.CASES[case]'s plate from the Boltzmann equation (the mirror method)."""
    c = hp.CASES[case]
    density, v_t, ell = c["metal"]
    kin = Kinetic(density, v_t, ell, n_v=n_v)
    a, b = 2.0 * c["hw"], 2.0 * c["hh"]
    k_max = math.pi * math.sqrt(2.0) / h * 1.01
    return plate(tabulated(kin, omega, k_max, n_k=n_k), a, b, h, softening=softening)


def hydro_chi(metal, k, omega):
    """The hydrodynamic model's bulk response (hydro_plate.py): 4 pi sigma/(i w + 4 pi sigma
    lambda^2 k^2)."""
    s = metal.sigma(omega)
    return 4.0 * math.pi * s / (1j * omega + 4.0 * math.pi * s * metal.lam2(omega) * k * k)


def check():
    kin = Kinetic(8.0, 2.0, 4.0)
    lam_d2 = 4.0 / (4.0 * math.pi * 8.0)
    print("lambda_1", kin.lam[1], "(-1/3)")
    for k in (0.5, 2.0, 5.0):
        c = kin.chi(k, 1e-6)
        print(f"static k {k}: {c:.6f} against 1/(k lambda_D)^2 = {1.0 / (k * k * lam_d2):.6f}")
    # Collisionless: chi = (1/(k lambda_D)^2) (1 + zeta Z(zeta)), zeta = -w/(sqrt 2 k v_t)
    # for e^{i(w t + k x)} (the wave moving to -x); Z(zeta) = i sqrt(pi) w(zeta) (Faddeeva).
    free = Kinetic(8.0, 2.0, 1e7, m_max=200)
    for k, om in ((1.0, 6.0), (3.0, 6.0), (5.0, 9.0)):
        zeta = om / (math.sqrt(2.0) * k * 2.0)
        z = 1j * math.sqrt(math.pi) * ss.wofz(zeta)
        exact = (1.0 + zeta * z) / (k * k * lam_d2)
        print(f"collisionless k {k} w {om}: {free.chi(k, om):.6f} against {exact:.6f} "
              f"(conj {exact.conjugate():.6f})")
    m = hp.Metal(8.0, 2.0, 4.0)
    for om in (1.0, 6.0):
        local = 4.0 * math.pi * m.sigma(om) / (1j * om)
        print(f"k -> 0, w {om}: {kin.chi(1e-4, om):.6f} against 4 pi sigma/(i w) {local:.6f}")


if __name__ == "__main__":
    if sys.argv[1] == "check":
        check()
