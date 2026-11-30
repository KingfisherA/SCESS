"""Reference values for the excited state tests (SCESS test excited).

The built-in water molecule (bohr geometry as Molecule::GenerateWaterMolecule).
CIS: PySCF TDA on RHF, singlets and triplets, excitation energies (Eh) and
oscillator strengths.
"""
import sys
import numpy as np
from pyscf import gto, scf, tdscf

ANGSTROM_2_BOHR = 1.8897259886
WATER = [("H", (0.7569520, -0.586349, 0.0)), ("O", (0.0, 0.0, 0.0)),
         ("H", (-0.7569520, -0.586349, 0.0))]


def water(basis, cart=False):
    return gto.M(atom=[(a, tuple(np.array(x) * ANGSTROM_2_BOHR)) for a, x in WATER],
                 unit="bohr", basis=basis, cart=cart, verbose=0)


def rhf(mol):
    return scf.RHF(mol).run(conv_tol=1e-13, conv_tol_grad=1e-10)


def fmt(values):
    return ", ".join(f"{v:.12f}" for v in values)


def cis(basis, nstates=8):
    mf = rhf(water(basis))
    print(f"--- CIS H2O / {basis}: E(RHF) = {mf.e_tot:.12f}")
    for singlet in (True, False):
        td = tdscf.TDA(mf)
        td.singlet = singlet
        td.nstates = nstates
        td.conv_tol = 1e-12
        td.kernel()
        name = "singlets" if singlet else "triplets"
        print(f"  {name} omega: {fmt(td.e)}")
        if singlet:
            print(f"  {name} f:     {fmt(td.oscillator_strength(gauge='length'))}")


if __name__ == "__main__":
    for basis in ("sto-3g", "6-31G", "cc-pVDZ"):
        cis(basis)


# --- FCI: singlets (M_s = 0, spin fixed to 0) and triplets (M_s = 1) ---
from pyscf import fci, mp

LIH = [("H", (0.0, 0.0, 0.0)), ("Li", (1.60, 0.0, 0.0))]


def lih(basis):
    return gto.M(atom=[(a, tuple(np.array(x) * ANGSTROM_2_BOHR)) for a, x in LIH],
                 unit="bohr", basis=basis, verbose=0)


def fci_states(name, mol, nsinglets=4, ntriplets=4):
    mf = rhf(mol)
    nmo = mf.mo_coeff.shape[1]
    nocc = mol.nelectron // 2
    h1 = mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff
    from pyscf import ao2mo
    eri = ao2mo.kernel(mol, mf.mo_coeff)
    s = fci.direct_spin1.FCI()
    s.conv_tol = 1e-13
    s.max_cycle = 500
    s = fci.addons.fix_spin_(s, ss=0, shift=1.0)
    e, c = s.kernel(h1, eri, nmo, (nocc, nocc), nroots=nsinglets + 1)
    e = np.array(e) + mol.energy_nuc()
    print(f"--- FCI {name}: E0 = {e[0]:.12f}")
    print(f"  singlet omega: {fmt(e[1:] - e[0])}")
    # Transition dipoles and natural occupations of the ground state and S1
    dip = mol.intor("int1e_r")
    dipmo = np.einsum("xpq,pi,qj->xij", dip, mf.mo_coeff, mf.mo_coeff)
    f = []
    for k in range(1, nsinglets + 1):
        t = s.trans_rdm1(c[0], c[k], nmo, (nocc, nocc))
        mu = -np.einsum("xpq,pq->x", dipmo, t)
        f.append(2 / 3 * (e[k] - e[0]) * mu @ mu)
    print(f"  singlet f:     {fmt(f)}")
    for k in (0, 1):
        dm = s.make_rdm1(c[k], nmo, (nocc, nocc))
        occ = np.sort(np.linalg.eigvalsh(dm))[::-1]
        print(f"  natural occupations of state {k}: {fmt(occ)}")
    t = fci.direct_spin1.FCI()
    t.conv_tol = 1e-13
    t.max_cycle = 500
    t = fci.addons.fix_spin_(t, ss=2, shift=1.0)
    et, ct = t.kernel(h1, eri, nmo, (nocc + 1, nocc - 1), nroots=ntriplets)
    print(f"  triplet omega: {fmt(np.array(et) + mol.energy_nuc() - e[0])}")


def mp2_density(name, mol):
    mf = rhf(mol)
    pt = mp.MP2(mf).run()
    dm = pt.make_rdm1()
    occ = np.sort(np.linalg.eigvalsh(dm))[::-1]
    dm_ao = mf.mo_coeff @ dm @ mf.mo_coeff.T
    print(f"--- MP2 {name}: E(MP2) = {pt.e_corr:.12f}")
    print(f"  natural occupations: {fmt(occ[:10])}")
    print(f"  dipole (au): {np.array2string(mf.dip_moment(dm=dm_ao, unit='au', verbose=0), precision=10)}")


if __name__ == "__main__":
    fci_states("H2O / sto-3g", water("sto-3g"))
    fci_states("LiH / 6-31G", lih("6-31G"))
    mp2_density("H2O / cc-pVDZ", water("cc-pVDZ"))


# --- CISD singlets (RCISD, several roots) ---
from pyscf import ci as pyscf_ci


def cisd_states(name, mol, nroots=5):
    mf = rhf(mol)
    myci = pyscf_ci.CISD(mf)
    myci.nroots = nroots
    myci.conv_tol = 1e-12
    myci.max_cycle = 500
    e, c = myci.kernel()
    e = np.array(e) + mf.e_tot
    print(f"--- CISD {name}: E0 = {e[0]:.12f}")
    print(f"  singlet omega: {fmt(e[1:] - e[0])}")
    dm = myci.make_rdm1(c[0])
    print(f"  ground natural occupations: {fmt(np.sort(np.linalg.eigvalsh(dm))[::-1][:8])}")


if __name__ == "__main__":
    cisd_states("H2O / sto-3g", water("sto-3g"))
    cisd_states("H2O / 6-31G", water("6-31G"))


# --- CASCI roots on RHF orbitals (singlets) ---
from pyscf import mcscf


def casci_states(name, mol, ncas, nelecas, nroots=4):
    mf = rhf(mol)
    mc = mcscf.CASCI(mf, ncas, nelecas)
    mc.fcisolver.nroots = nroots + 1
    mc.fcisolver.conv_tol = 1e-13
    mc.fix_spin_(ss=0, shift=0.5)
    e = mc.kernel()[0]
    e = np.array(e)
    print(f"--- CASCI({nelecas},{ncas}) {name}: E0 = {e[0]:.12f}")
    print(f"  omega: {fmt(e[1:] - e[0])}")
    ncore = mc.ncore
    ca = mc.mo_coeff[:, ncore:ncore + ncas]
    dip = np.einsum("xpq,pi,qj->xij", mol.intor("int1e_r"), ca, ca)
    f = []
    for k in range(1, nroots + 1):
        t = mc.fcisolver.trans_rdm1(mc.ci[0], mc.ci[k], ncas, nelecas)
        mu = -np.einsum("xpq,pq->x", dip, t)
        f.append(2 / 3 * (e[k] - e[0]) * mu @ mu)
    print(f"  f: {fmt(f)}")
    dm = mc.fcisolver.make_rdm1(mc.ci[1], ncas, nelecas)
    print(f"  S1 active natural occupations: {fmt(np.sort(np.linalg.eigvalsh(dm))[::-1])}")


if __name__ == "__main__":
    casci_states("H2O / 6-31G", water("6-31G"), 4, 4)


# --- CCSD unrelaxed density (Lambda) and EOM-EE-CCSD singlets and triplets ---
from pyscf import cc as pyscf_cc


def ccsd_states(name, mol, nroots=4):
    mf = rhf(mol)
    mycc = pyscf_cc.CCSD(mf)
    mycc.conv_tol = 1e-12
    mycc.conv_tol_normt = 1e-10
    mycc.kernel()
    mycc.solve_lambda()
    dm = mycc.make_rdm1()
    occ = np.sort(np.linalg.eigvalsh(dm))[::-1]
    dm_ao = mf.mo_coeff @ dm @ mf.mo_coeff.T
    print(f"--- CCSD {name}: E = {mycc.e_tot:.12f}")
    print(f"  natural occupations: {fmt(occ[:8])}")
    print(f"  dipole (au): {np.array2string(mf.dip_moment(dm=dm_ao, unit='au', verbose=0), precision=10)}")
    es, _ = mycc.eomee_ccsd_singlet(nroots=nroots + 4, koopmans=False)
    et, _ = mycc.eomee_ccsd_triplet(nroots=nroots + 4, koopmans=False)
    print(f"  EOM singlet omega: {fmt(np.sort(es)[:nroots])}")
    print(f"  EOM triplet omega: {fmt(np.sort(et)[:nroots])}")


if __name__ == "__main__":
    ccsd_states("H2O / sto-3g", water("sto-3g"))
    ccsd_states("H2O / 6-31G", water("6-31G"))
