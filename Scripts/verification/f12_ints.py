"""F12 integrals built from PySCF range-separated ERIs:  d/dmu [erf(mu r)/r] = (2/sqrt(pi)) exp(-mu^2 r^2).

exact(): the Slater-type geminal SCESS uses (libcint int2e_stg / int2e_yp), f12 = -exp(-gamma r)/gamma, written as a
converged quadrature of Gaussians (independent of libcint's own quadrature):
  exp(-z r)   = (2/sqrt(pi)) int_0^inf exp(-t^2 - z^2 r^2 / (4 t^2)) dt
  exp(-z r)/r = 1/r - (2/sqrt(pi)) int_0^inf (1 - exp(-z^2 / (4 t^2))) exp(-t^2 r^2) dt
all(): the 6-Gaussian fit SCESS used with libint2 (cgtg / cgtg_x_coulomb / delcgtg2), for comparison."""
import numpy as np
from functools import lru_cache
from pyscf import gto

SQPI = np.sqrt(np.pi)
# SCESS's former CalculateSlaterContraction (gamma = 1): exponent, coefficient * (-1/gamma)
STG6G = [(0.2209, 0.3144), (1.004, 0.3037), (3.622, 0.1681),
         (12.16, 0.09811), (45.87, 0.06024), (254.4, 0.03726)]
CGTG = [(a, -c) for a, c in STG6G]


def build_mol(geom, obs, cabs, unit="Angstrom"):
    mo = gto.M(atom=geom, basis=obs, unit=unit, verbose=0)
    mc = gto.M(atom=geom, basis=cabs, unit=unit, verbose=0)
    both = gto.conc_mol(mo, mc)
    both._atm[mo.natm:, gto.CHARGE_OF] = 0  # do not double count nuclei
    return mo, both


class GeminalInts:
    def __init__(self, mol):
        self.mol = mol

        @lru_cache(maxsize=None)
        def E(mu):  # (pq|erf(mu r)/r|rs), chemists'
            with mol.with_range_coulomb(mu):
                return mol.intor("int2e")
        self.E = E

    def dE(self, mu):
        h = 1e-3 * mu
        E = self.E
        return (E(mu - 2 * h) - 8 * E(mu - h) + 8 * E(mu + h) - E(mu + 2 * h)) / (12 * h)

    def d2E(self, mu):
        h = 2e-3 * mu
        E = self.E
        return (-E(mu - 2 * h) + 16 * E(mu - h) - 30 * E(mu) + 16 * E(mu + h) - E(mu + 2 * h)) / (12 * h * h)

    def gauss(self, beta):            # exp(-beta r^2)
        return 0.5 * SQPI * self.dE(np.sqrt(beta))

    def r2gauss(self, beta):          # r^2 exp(-beta r^2)
        mu = np.sqrt(beta)
        return -SQPI / (4 * mu) * self.d2E(mu)

    def gauss_over_r(self, alpha, n=96):  # exp(-alpha r^2)/r = (2/sqrt(pi)) int_0^inf exp(-(alpha+t^2) r^2) dt
        x, w = np.polynomial.legendre.leggauss(n)
        s = 0.5 * (x + 1); w = 0.5 * w
        c = 4.0
        t = c * s / (1 - s); dt = c / (1 - s) ** 2
        out = 0.0
        for ti, wi, di in zip(t, w, dt):
            out = out + (2 / SQPI) * wi * di * self.gauss(alpha + ti * ti)
        return out

    def gauss_once(self, beta):       # exp(-beta r^2), not cached (the exact geminal needs hundreds of them)
        mu = np.sqrt(beta)
        h = 1e-3 * mu
        def E(m):
            with self.mol.with_range_coulomb(m):
                return self.mol.intor("int2e")
        return 0.5 * SQPI * (E(mu - 2 * h) - 8 * E(mu - h) + 8 * E(mu + h) - E(mu + 2 * h)) / (12 * h)

    def slater(self, zeta, h=0.1):    # exp(-zeta r): trapezoid in x = ln t (doubly exponential decay both ways)
        out = 0.0
        for x in np.arange(np.log(1e-6), np.log(7.0) + h / 2, h):
            t = np.exp(x)
            out = out + (2 / SQPI) * h * t * np.exp(-t * t) * self.gauss_once(zeta * zeta / (4 * t * t))
        return out

    def yukawa(self, zeta, h=0.1, lo=1e-9, hi=1e10):    # exp(-zeta r)/r
        out = self.mol.intor("int2e")
        for x in np.arange(np.log(lo), np.log(hi) + h / 2, h):
            t = np.exp(x)
            w = -np.expm1(-zeta * zeta / (4 * t * t))
            out = out - (2 / SQPI) * h * t * w * self.gauss_once(t * t)
        # the nodes below lo, where w = 1 and exp(-t^2 r^2) = 1 (the kernel 1: S_pq S_rs) to O(lo^3)
        S = self.mol.intor("int1e_ovlp")
        return out - (2 / SQPI) * lo * h * np.exp(-h) / (1 - np.exp(-h)) * np.einsum("pq,rs->pqrs", S, S)

    def exact(self, gamma=1.0):
        """(f12, f12^2, f12/r12, |grad_1 f12|^2) for f12 = -exp(-gamma r12)/gamma"""
        s1, s2 = self.slater(gamma), self.slater(2 * gamma)
        return -s1 / gamma, s2 / gamma ** 2, -self.yukawa(gamma) / gamma, s2

    def all(self, cgtg=CGTG):
        f12 = sum(c * self.gauss(a) for a, c in cgtg)
        f12sq = sum(ci * cj * self.gauss(ai + aj) for ai, ci in cgtg for aj, cj in cgtg)
        f12g = sum(c * self.gauss_over_r(a) for a, c in cgtg)
        delsq = sum(4 * ai * aj * ci * cj * self.r2gauss(ai + aj) for ai, ci in cgtg for aj, cj in cgtg)
        return f12, f12sq, f12g, delsq


if __name__ == "__main__":
    # self tests: Gaussian-over-r with alpha->0 must reproduce plain 1/r ERIs
    _, both = build_mol("H 0 0 0; H 0.7122300374 0 0", "sto-3g", "cc-pvdz")
    gi = GeminalInts(both)
    eri = both.intor("int2e")
    print("1/r via quadrature   max err:", np.abs(gi.gauss_over_r(1e-12) - eri).max())
    # exp(-b r^2) * exp(-c r^2) consistency: r^2 e^{-b r^2} = -(d/db) e^{-b r^2}
    b, h = 1.3, 1e-4
    fd = -(gi.gauss(b + h) - gi.gauss(b - h)) / (2 * h)
    print("r^2 gauss vs FD       max err:", np.abs(gi.r2gauss(b) - fd).max())
    # the exact geminal against the 6-Gaussian fit (which it should differ from by ~1e-3 at most) and its own
    # quadrature with a finer step
    ex = gi.exact()
    print("exact vs 6-G fit      max diff:", [f"{np.abs(a - b).max():.1e}" for a, b in zip(ex, gi.all())])
    print("slater step 0.1/0.07  max diff:", np.abs(gi.slater(1.0) - gi.slater(1.0, 0.07)).max())
    print("yukawa step 0.1/0.07  max diff:", np.abs(gi.yukawa(1.0) - gi.yukawa(1.0, 0.07)).max())
