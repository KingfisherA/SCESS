#pragma once
#include <Eigen/Core>
#include <unsupported/Eigen/CXX11/Tensor>
//
#include "Quantum/HF/HF.h"
#include "Quantum/Integrals/Integrals.h"

//
//
namespace DH {
class Thread;
}

namespace SCESS::HF {
struct HF_Wfn;
}

namespace SCESS::Integrals {
struct MolInts;
}

namespace SCESS::CC {
//
using HFWfn = HF::HF_Wfn;
//
//
struct CCSD_Wfn {
public:
  double E_CCSD = 0.0;
  double E_T = 0.0;
  Eigen::Tensor<double, 2> t1;
  Eigen::Tensor<double, 4> t2;
  Eigen::Tensor<double, 4> mints;
};
//
//
using T1Tensor = Eigen::Tensor<double, 2>;
using T2Tensor = Eigen::Tensor<double, 4>;
using FTensor = Eigen::Tensor<double, 2>;
using WTensor = Eigen::Tensor<double, 4>;
using TEITensor = Eigen::Tensor<double, 4>;
using TauTensor = Eigen::Tensor<double, 4>;
using FockTensor = Eigen::Tensor<double, 2>;
//
//-- Spin-orbital CCSD and CCSD(T) --
//
// Reference implementations in spin orbitals, kept to test the closed-shell
// solvers below (RCCSD_DIIS and RCCSD_T), which the drivers use. They hold
// (2n)^4 integrals and, for (T), several o^3 v^3 spin-orbital tensors.
//
/**
 * An implementation to solve the coupled cluster equations
 * to single and double excitations for a closed shell molecule starting from a
 * RHF determinant
 * @param rhfResult The RHF determinant
 */
CCSD_Wfn CCSD(const HFWfn &rhfResult, const Integrals::MolInts &mints,
              const DH::Thread *thread = nullptr,
              std::stringstream *console = nullptr);
//
/**
 * An implementation to solve the coupled cluster equations
 * to single and double excitations for a closed shell molecule starting from a
 * RHF determinant with DIIS acceleration.
 * @param rhfWfn The RHF determinant
 */
CCSD_Wfn CCSD_DIIS(const HFWfn &rhfWfn, const Integrals::MolInts &mints,
                   const DH::Thread *thread = nullptr,
                   std::stringstream *console = nullptr);
//
CCSD_Wfn CCSD_T(const HFWfn &rhfWfn, const Integrals::MolInts &mints,
                const DH::Thread *thread = nullptr,
                std::stringstream *console = nullptr);
//
double CalculateTriplesCorrection(const CCSD_Wfn &ccsd, const FockTensor &F,
                                  const TEITensor &eri, Eigen::Index nOcc,
                                  Eigen::Index nVirt,
                                  const DH::Thread *thread = nullptr);
//
FockTensor TransformFockToMO(const HFWfn &rhfWfn);
void CreateDenominatorTensors(const FockTensor &F, const Eigen::Index nOcc,
                              const Eigen::Index nVirt,
                              Eigen::Tensor<double, 2> &Dia,
                              Eigen::Tensor<double, 4> &Dijab);
T2Tensor CreateInitialT2Tensor(const Eigen::Index nOcc,
                               const Eigen::Index nVirt, const TEITensor &moTEI,
                               const Eigen::Tensor<double, 4> &Dijab);
void IterateCCSD(const TEITensor &moTEI, const FockTensor &F,
                 const Eigen::Index nOcc, const Eigen::Index nVirt,
                 const Eigen::Tensor<double, 2> &Dia,
                 const Eigen::Tensor<double, 4> &Dijab, T1Tensor &t1,
                 T2Tensor &t2, const DH::Thread *thread = nullptr);
//
double CalculateEnergyCCSD(const FockTensor &F, const Eigen::Index nOcc,
                           const Eigen::Index nVirt, const TEITensor &moTEI,
                           const T1Tensor &t1, const T2Tensor &t2);
//
//
//-- Closed-shell (spin-adapted, spatial orbital) CCSD --
//
// The amplitudes are those of the spatial orbitals, t1 indexed (i, a) and t2
// indexed (i, j, a, b) with t_ij^ab = t_ji^ba (the opposite-spin amplitudes of
// the spin-orbital formulation). The integrals and amplitudes are 16 times
// smaller than in the spin-orbital CCSD above.
struct RCCSD_Wfn {
  double E_CCSD = 0.0;
  // Energy of the coupling between the conventional doubles and the explicitly
  // correlated geminals (CCSD-F12 methods only, already included in E_CCSD)
  double E_F12_Coupling = 0.0;
  // Perturbative triples correction (RCCSD_T only)
  double E_T = 0.0;
  bool converged = false;
  T1Tensor t1;
  T2Tensor t2;
};
//
// Couples explicitly correlated geminals into the closed-shell CCSD equations.
// Both are indexed (i, j, a, b) over the occupied and virtual spatial orbitals:
//   residual: added to the driving <ij|ab> term of the doubles residual
//   energy:   the energy contribution sum_ijab (2 e_ij^ab - e_ij^ba) t_ij^ab
struct RCCSD_F12Coupling {
  Eigen::Tensor<double, 4> residual;
  Eigen::Tensor<double, 4> energy;
};
//
// The molecular orbital integrals of the closed-shell CCSD and (T) equations.
// Only the blocks with an occupied index are kept as four-index tensors (in
// chemists' notation and named as in PySCF, e.g. ovov(k, c, l, d) = (kc|ld));
// the all-virtual <ab|cd>, the largest, is packed by its pair symmetries into
//   vvvvPlus(ab, cd)  = <ab|cd> + <ab|dc>  for a >= b, c >= d
//   vvvvMinus(ab, cd) = <ab|cd> - <ab|dc>  for a > b, c > d
// with the pair indices ab = a (a + 1) / 2 + b and a (a - 1) / 2 + b. These
// take half the memory of <ab|cd> and the particle-particle ladder made from
// them a quarter of the floating point operations.
struct RCCSD_Integrals {
  Eigen::Index nOcc = 0, nVirt = 0;
  Eigen::Tensor<double, 4> ovov, oovv, ovvo, ovvv, ovoo;
  // <kl|ij> indexed (k, l, i, j) and <ij|ab> indexed (i, j, a, b)
  Eigen::Tensor<double, 4> oooo_phys, oovv_phys;
  // 2 <ij|ab> - <ij|ba> and 2 (kc|ld) - (kd|lc)
  Eigen::Tensor<double, 4> L_oovv_phys, L_ovov;
  Eigen::MatrixXd vvvvPlus, vvvvMinus;
};
//
// The integrals from <pq|rs> over the spatial molecular orbitals (physicists'
// notation), ordered occupied then virtual
RCCSD_Integrals MakeRCCSDIntegrals(const TEITensor &eri, Eigen::Index nOcc);
//
// The integrals straight from the AO integrals (mu nu|lam sig) and the MO
// coefficients C (occupied orbitals first), without forming the MO integrals
// over all orbitals: only the blocks with an occupied index and the packed
// all-virtual integrals are held
RCCSD_Integrals MakeRCCSDIntegrals(const TEITensor &aoERI,
                                   const Eigen::MatrixXd &C,
                                   Eigen::Index nOcc);
//
/**
 * Solves the closed-shell CCSD equations (Hirata et al., J. Chem. Phys. 120,
 * 2581 (2004), as in PySCF's rccsd) with DIIS acceleration in canonical
 * orbitals.
 * @param orbitalEnergies Canonical orbital energies of the orbitals of ints
 * @param f12 Optional coupling of the doubles to F12 geminals
 */
RCCSD_Wfn SolveRCCSD_DIIS(const RCCSD_Integrals &ints,
                          const Eigen::VectorXd &orbitalEnergies,
                          const RCCSD_F12Coupling *f12 = nullptr,
                          const DH::Thread *thread = nullptr,
                          std::stringstream *console = nullptr);
//
/**
 * SolveRCCSD_DIIS from <pq|rs> over the spatial molecular orbitals
 * (physicists' notation), ordered occupied then virtual
 * @param nOcc Number of doubly occupied orbitals
 */
RCCSD_Wfn SolveRCCSD_DIIS(const TEITensor &eri,
                          const Eigen::VectorXd &orbitalEnergies,
                          Eigen::Index nOcc,
                          const RCCSD_F12Coupling *f12 = nullptr,
                          const DH::Thread *thread = nullptr,
                          std::stringstream *console = nullptr);
//
// Closed-shell CCSD with DIIS from a RHF determinant using SolveRCCSD_DIIS
RCCSD_Wfn RCCSD_DIIS(const HFWfn &rhfWfn, const Integrals::MolInts &mints,
                     const DH::Thread *thread = nullptr,
                     std::stringstream *console = nullptr);
//
/**
 * Closed-shell (T) correction (as in PySCF's ccsd_t_slow) from converged
 * closed-shell CCSD amplitudes, evaluated over the unique virtual triples
 * a >= b >= c on every hardware thread with o^3 work arrays. Only the ovvv,
 * ovoo and ovov blocks of ints are used.
 */
double RCCSD_TriplesCorrection(const RCCSD_Integrals &ints,
                               const Eigen::VectorXd &orbitalEnergies,
                               const T1Tensor &t1, const T2Tensor &t2,
                               const DH::Thread *thread = nullptr);
//
// Closed-shell CCSD(T) from a RHF determinant; E_T holds the triples
// correction
RCCSD_Wfn RCCSD_T(const HFWfn &rhfWfn, const Integrals::MolInts &mints,
                  const DH::Thread *thread = nullptr,
                  std::stringstream *console = nullptr);
//
//
//-- Closed-shell (spin-adapted, spatial orbital) CCSDT, CCSDT(Q) and CCSDTQ --
//
// Ports of PySCF's rccsdt_highm, rccsdt_q and rccsdtq_highm (Matthews and
// Stanton, J. Chem. Phys. 142, 064108 (2015)): the T1-dressed equations with
// the full (non-orthogonally spin-adapted) T3 indexed (i, j, k, a, b, c) and T4
// indexed (i, j, k, l, a, b, c, d). The T1 dressing transforms every block of
// the integrals, so all nmo^4 of them are held.
using T3Tensor = Eigen::Tensor<double, 6>;
using T4Tensor = Eigen::Tensor<double, 8>;
//
struct RCCSDT_Integrals {
  Eigen::Index nOcc = 0, nVirt = 0;
  // (pq|rs) over every molecular orbital, chemists' notation, occupied first
  TEITensor chem;
  // The Fock matrix over the molecular orbitals
  Eigen::MatrixXd fock;
};
//
// The integrals from a RHF determinant
RCCSDT_Integrals MakeRCCSDTIntegrals(const HFWfn &rhfWfn,
                                     const Integrals::MolInts &mints);
//
struct RCCSDT_Wfn {
  // CCSDT (or CCSDTQ) correlation energy
  double E_CC = 0.0;
  // The [Q] and (Q) corrections (CCSDT(Q) only)
  double E_Q_Bracket = 0.0;
  double E_Q = 0.0;
  bool converged = false;
  T1Tensor t1;
  T2Tensor t2;
  T3Tensor t3;
  // CCSDTQ only
  T4Tensor t4;
};
//
// Solves the closed-shell CCSDT equations with DIIS in canonical orbitals
RCCSDT_Wfn SolveRCCSDT_DIIS(const RCCSDT_Integrals &ints,
                            const Eigen::VectorXd &orbitalEnergies,
                            const DH::Thread *thread = nullptr,
                            std::stringstream *console = nullptr);
//
// Closed-shell CCSDT from a RHF determinant
RCCSDT_Wfn RCCSDT(const HFWfn &rhfWfn, const Integrals::MolInts &mints,
                  const DH::Thread *thread = nullptr,
                  std::stringstream *console = nullptr);
//
// Solves the closed-shell CCSDTQ equations (rccsdtq_highm, with the full T4)
// with DIIS on t1, t2 and t3 in canonical orbitals
RCCSDT_Wfn SolveRCCSDTQ_DIIS(const RCCSDT_Integrals &ints,
                             const Eigen::VectorXd &orbitalEnergies,
                             const DH::Thread *thread = nullptr,
                             std::stringstream *console = nullptr);
//
// Closed-shell CCSDTQ from a RHF determinant
RCCSDT_Wfn RCCSDTQ(const HFWfn &rhfWfn, const Integrals::MolInts &mints,
                   const DH::Thread *thread = nullptr,
                   std::stringstream *console = nullptr);
//
struct QuadruplesCorrection {
  // [Q] = <0|T2^+ (V T4)_C|0> and (Q) = [Q] + <0|T3^+ (V T4)_C|0>
  double bracket = 0.0;
  double paren = 0.0;
};
//
/**
 * The [Q] and (Q) corrections (Bomble et al., J. Chem. Phys. 123, 054101
 * (2005), as in PySCF's rccsdt_q) from converged CCSDT T2 and T3, evaluated
 * over the unique occupied quadruples i <= j <= k <= l with v^4 work arrays
 */
QuadruplesCorrection RCCSDT_QuadruplesCorrection(
    const RCCSDT_Integrals &ints, const Eigen::VectorXd &orbitalEnergies,
    const T2Tensor &t2, const T3Tensor &t3,
    const DH::Thread *thread = nullptr);
//
// Closed-shell CCSDT(Q) from a RHF determinant; E_Q_Bracket and E_Q hold the
// corrections
RCCSDT_Wfn RCCSDT_Q(const HFWfn &rhfWfn, const Integrals::MolInts &mints,
                    const DH::Thread *thread = nullptr,
                    std::stringstream *console = nullptr);
} // namespace SCESS::CC
