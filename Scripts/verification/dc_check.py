"""PySCF references for SCESS's Dirac-Coulomb correlated methods: DC-MP2, DC-CCSD and DC-CCSD(T).

PySCF has no correlated methods on a four component DHF reference, but its general (spin-orbital) CCSD and (T)
(gccsd, gccsd_t) work with complex integrals. This script transforms the DHF spinor integrals to the positive energy
spinors in NumPy (the same no-pair approximation as SCESS), checks them by rebuilding E(DHF) from them, and hands
them to PySCF's GCCSD and gccsd_t. Uses the settings of dhf_check.py (SCESS's basis set files, speed of light and
geometries).
"""
import sys

import numpy
from pyscf import lib, scf
from pyscf.cc import gccsd, gccsd_t

import dhf_check as d

d.spherical_check.SYMBOLS[18] = "Ar"
d.spherical_check.SYMBOLS[3] = "Li"


def run_dhf(mol, with_ssss=True):
    mf = scf.DHF(mol)
    mf.with_ssss = with_ssss
    if not with_ssss:
        mf.ssss_approx = None
    mf.conv_tol = 1e-12
    mf.max_cycle = 200
    mf.kernel()
    assert mf.converged
    return mf


def transform(eri, c1, c2, c3, c4):
    """(pq|rs) = sum conj(c1_mu p) c2_nu q conj(c3_ka r) c4_la s (mu nu|ka la)"""
    t = numpy.einsum("mnkl,mp->pnkl", eri, c1.conj(), optimize=True)
    t = numpy.einsum("pnkl,nq->pqkl", t, c2, optimize=True)
    t = numpy.einsum("pqkl,kr->pqrl", t, c3.conj(), optimize=True)
    return numpy.einsum("pqrl,ls->pqrs", t, c4, optimize=True)


def spinor_eris(mf, frozen=0, vcut=numpy.inf):
    mol = mf.mol
    c = lib.param.LIGHT_SPEED
    n2c = mol.nao_2c()
    e, C = mf.mo_energy, mf.mo_coeff
    positive = numpy.where(e > -c ** 2)[0]
    nelec = mol.nelectron
    occ = positive[frozen:nelec]
    vir = positive[nelec:]
    vir = vir[e[vir] <= vcut]
    act = numpy.concatenate([occ, vir])
    nocc = len(occ)

    Ca = C[:, act]
    CL, CS = Ca[:n2c], Ca[n2c:]
    chem = transform(mol.intor("int2e_spinor"), CL, CL, CL, CL)
    x = transform(mol.intor("int2e_spsp1_spinor") * (0.5 / c) ** 2, CS, CS, CL, CL)
    chem += x + x.transpose(2, 3, 0, 1)
    if mf.with_ssss:
        chem += transform(mol.intor("int2e_spsp1spsp2_spinor") * (0.5 / c) ** 4, CS, CS, CS, CS)
    phys = chem.transpose(0, 2, 1, 3) - chem.transpose(0, 2, 3, 1)

    o, v = slice(0, nocc), slice(nocc, None)
    eris = gccsd._PhysicistsERIs()
    eris.mol = mol
    eris.nocc = nocc
    eris.fock = Ca.conj().T @ mf.get_fock() @ Ca
    eris.mo_energy = e[act]
    eris.e_hf = mf.e_tot
    eris.oooo = phys[o, o, o, o]
    eris.ooov = phys[o, o, o, v]
    eris.oovv = phys[o, o, v, v]
    eris.ovov = phys[o, v, o, v]
    eris.ovvo = phys[o, v, v, o]
    eris.ovvv = phys[o, v, v, v]
    eris.vvvv = phys[v, v, v, v]

    frozen_idx = [i for i in range(len(e)) if i not in set(act)]
    if frozen == 0 and vcut == numpy.inf:
        # The DHF energy from the spinor integrals: sum_i f_ii - 1/2 sum_ij <ij||ij> + Vnn
        e_ref = (numpy.trace(eris.fock[o, o]) - 0.5 * numpy.einsum("ijij", eris.oooo)).real + mol.energy_nuc()
        print(f"    |E(DHF) from the spinor integrals - E(DHF)| = {abs(e_ref - mf.e_tot):.2e}")
    return eris, frozen_idx


def correlate(mf, frozen=0, vcut=numpy.inf):
    eris, frozen_idx = spinor_eris(mf, frozen, vcut)
    mycc = gccsd.GCCSD(mf, frozen=frozen_idx)
    mycc.conv_tol = 1e-11
    mycc.conv_tol_normt = 1e-8
    mycc.max_cycle = 200
    emp2 = mycc.init_amps(eris)[0]
    mycc.kernel(eris=eris)
    assert mycc.converged
    et = gccsd_t.kernel(mycc, eris, mycc.t1, mycc.t2)
    return emp2, mycc.e_corr, et.real, eris.nocc, len(eris.mo_energy) - eris.nocc


def main(only=None):
    cases = [
        ("H2O / cc-pVDZ", d.molecule(d.WATER, "Dunning", "cc-pVDZ"), True, 0, numpy.inf),
        ("H2O / cc-pVDZ without (SS|SS), 2 frozen, vcut 2", d.molecule(d.WATER, "Dunning", "cc-pVDZ"), False, 2, 2.0),
        ("Ar / x2c-SVPall, 10 frozen", d.molecule([["Ar", (0, 0, 0)]], "Karlsruhe", "x2c-SVPall"), True, 10,
         numpy.inf),
        # Open shell (2s^1): Kramers-unrestricted DHF, the relativistic analogue of UHF
        ("Li / cc-pVDZ (open shell)", d.molecule([["Li", (0, 0, 0)]], "Dunning", "cc-pVDZ", spin=1), True, 0,
         numpy.inf),
    ]
    for label, mol, with_ssss, frozen, vcut in cases:
        if only and not label.startswith(only):
            continue
        print(label)
        mf = run_dhf(mol, with_ssss)
        emp2, eccsd, et, nocc, nvir = correlate(mf, frozen, vcut)
        print(f"    {nocc} occupied, {nvir} virtual spinors")
        print(f"    E(DHF)                 = {mf.e_tot:.10f}")
        print(f"    E(DC-MP2 correlation)  = {emp2:.10f}")
        print(f"    E(DC-CCSD correlation) = {eccsd:.10f}")
        print(f"    E(DC-(T))              = {et:.10f}")
        sys.stdout.flush()


if __name__ == "__main__":
    # An optional argument runs only the cases whose label starts with it, e.g. "Li"
    main(sys.argv[1] if len(sys.argv) > 1 else None)
