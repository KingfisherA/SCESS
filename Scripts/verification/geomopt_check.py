"""PySCF references for SCESS's nuclear gradients and GDIIS geometry optimisation.

The basis sets are read from SCESS's own Basis Set Exchange JSON files (as in spherical_check.py). Prints
  - the RHF gradients of H2O / STO-3G and H2O / cc-pVDZ at the built-in water geometry
  - the UHF gradient of a distorted methyl radical / 6-31G
  - the RHF / STO-3G (H2O), UHF / 6-31G (CH3) and MP2 / STO-3G (H2O) minimum energies and geometries, found by
    minimising the energy with SciPy's BFGS on PySCF's analytic gradients to a gradient of 1e-7 Eh/bohr
The radical is CH3 rather than e.g. OH because SCESS's UHF (from the core Hamiltonian guess) converges to an excited
state of OH / 6-31G, NH2 and BH2; for CH3 it finds PySCF's (stable) ground state.
"""
import numpy as np
from scipy.optimize import minimize
from pyscf import gto, scf, mp

import spherical_check
from spherical_check import load_basis

spherical_check.SYMBOLS[6] = "C"

WATER = [["H", (0.7569520, -0.586349, 0.0)], ["O", (0, 0, 0)], ["H", (-0.7569520, -0.586349, 0.0)]]
METHYL = [["C", (0, 0, 0)], ["H", (1.08, 0, 0.1)], ["H", (-0.55, 0.95, 0)], ["H", (-0.52, -0.92, -0.05)]]


def molecule(atoms, family, name, spin=0):
    basis = {symbol: shells for symbol, shells in load_basis(family, name).items()}
    return gto.M(atom=atoms, basis=basis, unit="Angstrom", verbose=0, cart=False, spin=spin)


def solver(method):
    def run(mol):
        mf = (scf.UHF if mol.spin else scf.RHF)(mol).run(conv_tol=1e-12)
        if method == "MP2":
            corr = mp.MP2(mf).run()
            return corr.e_tot, corr.nuc_grad_method().kernel()
        return mf.e_tot, mf.nuc_grad_method().kernel()
    return run


def optimise(mol, run):
    coords0 = mol.atom_coords().ravel()

    def fun(x):
        energy, gradient = run(mol.set_geom_(x.reshape(-1, 3), unit="Bohr", inplace=False))
        return energy, gradient.ravel()

    res = minimize(fun, coords0, jac=True, method="BFGS", options={"gtol": 1e-7, "maxiter": 500})
    return res.fun, res.x.reshape(-1, 3)


def bond_and_angle(coords):
    """Distance (angstrom) of atoms 0 and 1 and the angle (degrees) 0-1-2"""
    bohr = 0.52917721092
    u, v = coords[0] - coords[1], coords[2] - coords[1]
    angle = np.degrees(np.arccos(u @ v / (np.linalg.norm(u) * np.linalg.norm(v))))
    return np.linalg.norm(u) * bohr, angle


def main():
    np.set_printoptions(precision=10, suppress=True)
    for family, name in [("Pople", "STO-3G"), ("Dunning", "cc-pVDZ")]:
        energy, gradient = solver("RHF")(molecule(WATER, family, name))
        print(f"H2O / {name} RHF: E = {energy:.10f}\n  gradient (Eh/bohr, rows H, O, H) =\n{gradient}")

    energy, gradient = solver("UHF")(molecule(METHYL, "Pople", "6-31G", spin=1))
    print(f"CH3 / 6-31G UHF: E = {energy:.10f}\n  gradient (Eh/bohr, rows C, H, H, H) =\n{gradient}")

    for label, atoms, family, name, spin, method in [
        ("H2O / STO-3G RHF", WATER, "Pople", "STO-3G", 0, "RHF"),
        ("CH3 / 6-31G UHF", METHYL, "Pople", "6-31G", 1, "UHF"),
        ("H2O / STO-3G MP2", WATER, "Pople", "STO-3G", 0, "MP2"),
    ]:
        energy, coords = optimise(molecule(atoms, family, name, spin), solver(method))
        r, angle = bond_and_angle(coords)
        print(f"{label} minimum: E = {energy:.10f}, r(01) = {r:.6f} A, angle(012) = {angle:.4f} deg")


if __name__ == "__main__":
    main()
