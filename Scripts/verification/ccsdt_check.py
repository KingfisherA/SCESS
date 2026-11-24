"""PySCF references for SCESS's closed-shell CCSDT, CCSDT(Q) and CCSDTQ.

Uses PySCF's rccsdt_highm, rccsdt_q and rccsdtq_highm (the implementations SCESS's RCCSDT.cpp, RCCSDT_Q.cpp and
RCCSDTQ.cpp are ported from) with SCESS's own basis set files at the built-in water geometry. Prints the correlation
energies of CCSD, (T), CCSDT, [Q], (Q) and CCSDTQ and the FCI total energy.
"""
import os
import sys

from pyscf import scf, cc, fci
from pyscf.cc import rccsdt_highm, rccsdt_q, rccsdtq_highm

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from spherical_check import water  # noqa: E402


def tight(mycc):
    mycc.conv_tol = 1e-12
    mycc.conv_tol_normt = 1e-10
    mycc.max_cycle = 200
    mycc.verbose = 0
    return mycc


def run(label, family, name, quadruples=True, full_ci=True):
    mol = water(family, name)
    mf = scf.RHF(mol).run(conv_tol=1e-12)
    ccsd = tight(cc.CCSD(mf)).run()
    e_t = ccsd.ccsd_t()
    ccsdt = tight(rccsdt_highm.RCCSDT(mf))
    ccsdt.kernel()
    bracket, paren = rccsdt_q.kernel(ccsdt)
    print(f"--- {label} ---")
    print(f"E(RHF)                = {mf.e_tot:.10f}")
    print(f"E(CCSD correlation)   = {ccsd.e_corr:.10f}")
    print(f"E(T)                  = {e_t:.10f}")
    print(f"E(CCSDT correlation)  = {ccsdt.e_corr:.10f}")
    print(f"E[Q]                  = {bracket:.10f}")
    print(f"E(Q)                  = {paren:.10f}")
    if quadruples:
        ccsdtq = tight(rccsdtq_highm.RCCSDTQ(mf))
        ccsdtq.kernel()
        print(f"E(CCSDTQ correlation) = {ccsdtq.e_corr:.10f}")
    if full_ci:
        print(f"E(FCI)                = {fci.FCI(mf).kernel()[0]:.10f}")


if __name__ == "__main__":
    run("H2O / STO-3G", "Pople", "STO-3G")
    run("H2O / 6-31G", "Pople", "6-31G")
    run("H2O / cc-pVDZ", "Dunning", "cc-pVDZ", quadruples=False, full_ci=False)
