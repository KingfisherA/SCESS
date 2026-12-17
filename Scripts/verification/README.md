# Verification scripts

Independent checks backing the findings in [CODE_REVIEW.md](../../CODE_REVIEW.md). The Python scripts port SCESS algorithms to NumPy and compare them against PySCF. The C++ files are minimal programs that compile against the real SCESS and Dahlia headers.

Requirements: Python 3 with `numpy` and `pyscf` (tested with PySCF 2.14), and a C++20 compiler.

Run everything from this directory, because `mp2f12_port.py` and `gamma_scan.py` import `f12_ints.py` from it.

| Script | Checks | Review section |
|---|---|---|
| `basis_check.py` | Effect of the basis-loader contraction merge on H₂O/STO-3G RHF | §3.1 |
| `cc_check.py` | CCSD (`Wmbej` factor) and CCSD(T) (permutations, E[4] bra) vs PySCF | §5 |
| `ci_check.py` | FCI Slater–Condon rules and phase algorithm vs PySCF (LiH) | §6 |
| `notation_check.py` | Chemists'/physicists' mismatch in CCSD-QMC[MP2-F12] (H₂) | §7.3 |
| `cabs_check2.py` | CABS canonicalisation and CABS singles (H₂O; edit `geom` for H₂) | §8.1 |
| `f12_ints.py` | F12 integrals from PySCF range-separated ERIs: the exact Slater-type geminal (as libcint evaluates it) and the former 6-Gaussian fit; run it directly for self-tests | §8 |
| `mp2f12_port.py` | MP2-F12 port, Fock trace bug, independent B, optimised energies | §8 |
| `ccsdf12b_check.py` | CCSD-F12b: PySCF RCCSD with the geminal couplings added to its amplitude update and energy | — |
| `geomopt_check.py` | Reference SCF gradients and RHF/UHF/MP2 minima (PySCF gradients minimised with SciPy) for the gradient and GDIIS tests in `Tests.cpp`; needs `scipy` | — |
| `uff_check.py` | UFF force field references from RDKit: energies at embedded geometries and at RDKit's minima for `RunForceFieldTests` in `Tests.cpp` (`SCESS test uff`); needs `rdkit` instead of PySCF, about a second | — |
| `density_check.py` | RHF dipole moments and densities at fixed points (spherical and Cartesian bases) for `SCESS test density` | — |
| `excited_check.py` | Excited states and densities for `SCESS test excited`: CIS (TDA) singlets/triplets and oscillator strengths, FCI and CISD roots (fixed spin), CASCI roots, MP2 and CCSD (Lambda) natural occupations and dipoles, EOM-EE-CCSD singlets/triplets | — |
| `dhf_check.py` | Dirac-Hartree-Fock energies (PySCF `scf.DHF`, same libcint version) and H₂O spinor integral norms for the DHF tests in `Tests.cpp`. Slow: PySCF here runs on one core | — |
| `dc_check.py` | DC-MP2, DC-CCSD and DC-CCSD(T) references: the DHF spinor integrals transformed in NumPy and solved with PySCF's `GCCSD` and `gccsd_t` (H₂O, Ar, open-shell Li). An argument runs only the matching cases, e.g. `Li` | — |
| `casscf_check.py` | CASCI and CASSCF references (PySCF `mcscf`, and `fci.direct_spin1` for an open-shell full CI): H₂O/6-31G CAS(4,4) with an excited singlet, stretched N₂/cc-pVDZ CASSCF(6,6), triplet O₂/cc-pVDZ ROHF and CASSCF(8,6), and triplet O₂/STO-3G full CI, for `RunMCSCFTests` in `Tests.cpp` (`SCESS test cas`); about 15 seconds | — |
| `sty_tables.py` | Extracts the hydrogen-like self-energy matrix elements F_ik(Z) of Shabaev, Tupitsyn and Yerokhin, PRA 88, 012513 (2013), Tables I–V, from the arXiv PDF (1305.6333) and writes `src/Quantum/HF/QED/QEDSTYData.cpp`; checks every row and the smoothness in Z. Standard library only | — |
| `gamma_scan.py` | Geminal-exponent scan against the MRCC value in `Tests.cpp` | §8.2 |
| `einsum_trace.cpp` | `Einsum` with a repeated index sums over both positions instead of taking the trace | §8.2 |
| `selfjoin.cpp` | `DH::Thread::MarkAsFinished()` self-join aborts the process | §2.2 |

## Usage

```sh
python3 basis_check.py
python3 cc_check.py
python3 ci_check.py
python3 notation_check.py
python3 cabs_check2.py
python3 f12_ints.py                 # self-tests, ~20 s
python3 mp2f12_port.py H2           # ~5 s
python3 mp2f12_port.py H2O          # ~4 min
python3 gamma_scan.py               # ~2 min
python3 ccsdf12b_check.py H2        # ~5 s; also H2O (a few minutes)
python3 geomopt_check.py            # ~2 s
python3 uff_check.py                # ~1 s, needs rdkit
python3 dhf_check.py                # about an hour (Kr / cc-pVDZ dominates)
python3 dc_check.py                 # a few minutes
python3 sty_tables.py 1305.6333v1.pdf ../../src/Quantum/HF/QED/QEDSTYData.cpp

c++ -std=c++20 -I../../src -I../../Libraries/Eigen einsum_trace.cpp -o einsum_trace && ./einsum_trace
c++ -std=c++20 -I../../../Dahlia/src -DDH_API= selfjoin.cpp -o selfjoin && ./selfjoin
```

Both bugs are now fixed. `Einsum` rejects repeated indices within one operand (traces) at compile time, so `einsum_trace.cpp` is expected to fail to compile with the `static_assert` "Repeated indices (traces) are not supported by Einsum". `selfjoin` exits cleanly.

The deterministic results are also checked by the regression tests, `SCESS test` (run from `bin/<platform>/<config>`).
