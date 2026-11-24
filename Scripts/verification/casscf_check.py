"""PySCF references for SCESS's CASCI and CASSCF (src/Quantum/MCSCF).

Uses SCESS's own basis set files (spherical) with the geometries given in bohr through SCESS's Angstrom-to-bohr factor,
so both codes see identical nuclei. Prints:
  H2O / 6-31G   RHF, CASCI(4,4), CASCI(4,4) first excited singlet, CASSCF(4,4)
  N2 / cc-pVDZ  at 2.0 Angstrom: RHF and CASSCF(6,6)
  O2 / cc-pVDZ  triplet at 1.2075 Angstrom: ROHF (= SCESS CASSCF(2,2)) and CASSCF(8,6) with <S^2>
  O2 / STO-3G   triplet FCI (M_s = 1), orbital invariant
"""
import os
import sys

import numpy as np
from pyscf import ao2mo, fci, gto, mcscf, scf

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spherical_check  # noqa: E402

ANGSTROM_2_BOHR = 1.8897259886
spherical_check.SYMBOLS[7] = "N"
WATER = [[s, tuple(x * ANGSTROM_2_BOHR for x in r)] for s, r in spherical_check.WATER]


def molecule(atoms, family, name, spin=0):
    return gto.M(atom=atoms, basis=spherical_check.load_basis(family, name), unit="Bohr", verbose=0, cart=False,
                 spin=spin)


def diatomic(symbol, angstrom):
    return [[symbol, (0.0, 0.0, 0.0)], [symbol, (0.0, 0.0, angstrom * ANGSTROM_2_BOHR)]]


def tight(mc):
    mc.conv_tol = 1e-12
    mc.conv_tol_grad = 1e-7
    mc.max_cycle_macro = 200
    mc.fcisolver.conv_tol = 1e-13
    return mc


def main():
    mol = molecule(WATER, "Pople", "6-31G")
    rhf = scf.RHF(mol).run(conv_tol=1e-12)
    casci = mcscf.CASCI(rhf, 4, 4)
    casci.fcisolver.conv_tol = 1e-13
    casci.kernel()
    excited = mcscf.CASCI(rhf, 4, 4)
    excited.fcisolver.nroots = 2
    excited.fcisolver.conv_tol = 1e-13
    fci.addons.fix_spin_(excited.fcisolver, ss=0)
    excited.kernel()
    casscf = tight(mcscf.CASSCF(rhf, 4, 4)).run()
    print("H2O / 6-31G")
    print(f"  E(RHF)              = {rhf.e_tot:.10f}")
    print(f"  E(CASCI(4,4))       = {casci.e_tot:.10f}")
    print(f"  E(CASCI(4,4) root1) = {excited.e_tot[1]:.10f}")
    print(f"  E(CASSCF(4,4))      = {casscf.e_tot:.10f}")
    sys.stdout.flush()

    mol = molecule(diatomic("N", 2.0), "Dunning", "cc-pVDZ")
    rhf = scf.RHF(mol).run(conv_tol=1e-12)
    casscf = tight(mcscf.CASSCF(rhf, 6, 6)).run()
    print("N2 / cc-pVDZ, 2.0 Angstrom")
    print(f"  E(RHF)              = {rhf.e_tot:.10f}")
    print(f"  E(CASSCF(6,6))      = {casscf.e_tot:.10f}")
    occupations = np.linalg.eigvalsh(casscf.fcisolver.make_rdm1(casscf.ci, 6, casscf.nelecas))[::-1]
    print(f"  natural occupations = {np.array2string(occupations, precision=6)}")
    sys.stdout.flush()

    mol = molecule(diatomic("O", 1.2075), "Dunning", "cc-pVDZ", spin=2)
    rohf = scf.ROHF(mol).run(conv_tol=1e-12)
    casscf = tight(mcscf.CASSCF(rohf, 6, 8)).run()
    ss, multiplicity = casscf.fcisolver.spin_square(casscf.ci, 6, casscf.nelecas)
    print("O2 / cc-pVDZ triplet, 1.2075 Angstrom")
    print(f"  E(ROHF)             = {rohf.e_tot:.10f}")
    print(f"  E(CASSCF(8,6))      = {casscf.e_tot:.10f}")
    print(f"  <S^2>               = {ss:.8f}")
    sys.stdout.flush()

    mol = molecule(diatomic("O", 1.2075), "Pople", "STO-3G", spin=2)
    rohf = scf.ROHF(mol).run(conv_tol=1e-12)
    c = rohf.mo_coeff
    n = c.shape[1]
    h1 = c.T @ mol.intor("int1e_kin") @ c + c.T @ mol.intor("int1e_nuc") @ c
    eri = ao2mo.restore(1, ao2mo.full(mol, c), n)
    solver = fci.direct_spin1.FCI()
    solver.conv_tol = 1e-13
    e_fci, vector = solver.kernel(h1, eri, n, (9, 7), ecore=mol.energy_nuc())
    print("O2 / STO-3G triplet")
    print(f"  E(ROHF)             = {rohf.e_tot:.10f}")
    print(f"  E(FCI, M_s = 1)     = {e_fci:.10f}")
    print(f"  <S^2>               = {solver.spin_square(vector, n, (9, 7))[0]:.8f}")


if __name__ == "__main__":
    main()
