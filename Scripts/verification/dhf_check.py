"""PySCF references for SCESS's four component Dirac-Hartree-Fock (Dirac-Coulomb, restricted kinetic balance).

The basis sets are read from SCESS's own Basis Set Exchange JSON files (as in spherical_check.py) and the geometries
are given in bohr with SCESS's Angstrom to bohr factor, so both codes see identical molecules. PySCF's scf.DHF uses
libcint 6.1.3, the version Scripts/Build_libcint.sh builds for SCESS.

Prints the DHF energies used by the DHF regression tests in Tests.cpp, the Frobenius norms of the raw libcint spinor
integrals of H2O / cc-pVDZ (to check SCESS's integrals one at a time), and the main isotope mass numbers used by the
Gaussian nuclear model. Slow without OpenMP in PySCF (most of the time is Kr / cc-pVDZ, whose general contractions
make long shells).
"""
import sys

import numpy
import scipy.linalg
from pyscf import gto, scf, lib
from pyscf.data import elements
from pyscf.scf import hf

import spherical_check
from spherical_check import load_basis

for z, symbol in {1: "H", 8: "O", 35: "Br", 36: "Kr", 54: "Xe"}.items():
    spherical_check.SYMBOLS[z] = symbol

# PySCF drops overlap eigenvalues below an absolute 1e-6. The small component overlap is 1/4c^2 of sigma.p chi, so for
# diffuse functions (Li / cc-pVDZ: 1.6e-7) genuine small component functions are dropped, which shifts PySCF's
# positional choice of the positive energy spinors and wrecks the SCF. SCESS orthogonalises each component with a
# relative threshold instead.
hf.overlap_zero_eigenvalue_threshold = 1e-14

# SCESS's speed of light (HF::SPEED_OF_LIGHT) and Angstrom to bohr factor (Molecule.h)
lib.param.LIGHT_SPEED = 137.03599967994
ANGSTROM_2_BOHR = 1.8897259886

WATER = [["H", (0.7569520, -0.586349, 0.0)], ["O", (0, 0, 0)], ["H", (-0.7569520, -0.586349, 0.0)]]
HBR = [["Br", (0, 0, 0)], ["H", (0, 0, 1.414)]]

# Some LAPACK builds fail in zheevr (scipy's default driver) on the HBr four component overlap with "Internal
# Error"; the divide and conquer driver gives the same eigenvalues
_eigh = scipy.linalg.eigh


def _eigh_with_fallback(a, b=None, *args, **kwargs):
    try:
        return _eigh(a, b, *args, **kwargs)
    except numpy.linalg.LinAlgError:
        if b is not None or "driver" in kwargs:
            raise
        return _eigh(a, *args, driver="evd", **kwargs)


scipy.linalg.eigh = _eigh_with_fallback


def molecule(atoms, family, name, spin=0, nucmod=None):
    bohr = [[s, tuple(x * ANGSTROM_2_BOHR for x in r)] for s, r in atoms]
    mol = gto.M(atom=bohr, basis=load_basis(family, name), unit="Bohr", spin=spin, verbose=0,
                nucmod=nucmod or {})
    return mol


def dhf(mol, with_ssss=True):
    mf = scf.DHF(mol)
    mf.with_ssss = with_ssss
    if not with_ssss:
        # SCESS leaves (SS|SS) out without PySCF's default Visscher point charge correction
        mf.ssss_approx = None
    mf.conv_tol = 1e-12
    mf.max_cycle = 200
    mf.kernel()
    assert mf.converged
    return mf.e_tot


def integral_norms(mol):
    norms = {}
    for name in ["int1e_ovlp_spinor", "int1e_spsp_spinor", "int1e_nuc_spinor", "int1e_spnucsp_spinor",
                 "int2e_spinor", "int2e_spsp1_spinor", "int2e_spsp1spsp2_spinor"]:
        norms[name] = numpy.linalg.norm(mol.intor(name))
    return norms


def main():
    water = molecule(WATER, "Dunning", "cc-pVDZ")
    print("H2O / cc-pVDZ spinor integral Frobenius norms (raw libcint, no factors of c)")
    for name, norm in integral_norms(water).items():
        print(f"  {name:26s} = {norm:.12f}")
    sys.stdout.flush()

    print("\nDHF energies (point nucleus unless stated)")
    cases = [
        ("H / cc-pVDZ", molecule([["H", (0, 0, 0)]], "Dunning", "cc-pVDZ", spin=1), True),
        ("H2O / cc-pVDZ", water, True),
        ("H2O / cc-pVDZ without (SS|SS)", water, False),
        ("HBr / STO-3G", molecule(HBR, "Pople", "STO-3G"), True),
        ("Kr / cc-pVDZ", molecule([["Kr", (0, 0, 0)]], "Dunning", "cc-pVDZ"), True),
        ("Kr / cc-pVDZ Gaussian nucleus", molecule([["Kr", (0, 0, 0)]], "Dunning", "cc-pVDZ", nucmod="G"), True),
        # x2c-SVPall is contracted, so with kinetic balance the small component is contracted too and the energy
        # lies below the Dirac-Hartree-Fock limit of Xe (about -7446.9): both codes agree, it is a property of the
        # basis set
        ("Xe / x2c-SVPall without (SS|SS)", molecule([["Xe", (0, 0, 0)]], "Karlsruhe", "x2c-SVPall"), False),
    ]
    for label, mol, with_ssss in cases:
        print(f"  E(DHF) {label:32s} = {dhf(mol, with_ssss):.10f}")
        sys.stdout.flush()

    print("\nMain isotope mass numbers, Z = 0..86 (IntegralsLibCint.cpp MAIN_ISOTOPE_MASS)")
    print("  " + ", ".join(str(a) for a in elements.ISOTOPE_MAIN[:87]))


if __name__ == "__main__":
    main()
