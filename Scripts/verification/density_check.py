"""Reference values for the one-particle density tests (SCESS test density).

RHF densities and dipole moments of water (the built-in geometry) with a
solid harmonic (cc-pVDZ) and a Cartesian (6-31G(d)) basis set: the dipole
moment about the origin and the density at fixed points (bohr).
"""
import numpy as np
from pyscf import gto, scf, dft
from pyscf.dft import numint

ANGSTROM_2_BOHR = 1.8897259886
water = [("H", (0.7569520, -0.586349, 0.0)), ("O", (0.0, 0.0, 0.0)),
         ("H", (-0.7569520, -0.586349, 0.0))]
points = np.array([[0.0, 0.0, 0.0], [0.5, 0.3, 0.1],
                   [0.7569520 * ANGSTROM_2_BOHR, -0.586349 * ANGSTROM_2_BOHR, 0.0],
                   [1.0, -1.0, 0.5], [-2.0, 1.0, 0.3]])

for basis, cart in (("cc-pVDZ", False), ("6-31G(d)", True)):
    mol = gto.M(atom=[(a, tuple(np.array(x) * ANGSTROM_2_BOHR)) for a, x in water],
                unit="bohr", basis=basis, cart=cart, verbose=0)
    mf = scf.RHF(mol).run(conv_tol=1e-13, conv_tol_grad=1e-10)
    dm = mf.make_rdm1()
    print(f"{basis}: E(RHF) = {mf.e_tot:.10f}")
    print(f"  dipole (au) = {np.array2string(mf.dip_moment(unit='au', verbose=0), precision=10)}")
    ao = numint.eval_ao(mol, points)
    rho = numint.eval_rho(mol, ao, dm)
    print("  rho =", ", ".join(f"{r:.12e}" for r in rho))
