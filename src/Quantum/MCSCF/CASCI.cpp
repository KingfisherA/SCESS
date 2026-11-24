#include <Quantum/Q_PCH.h>
#include <algorithm>
#include <iomanip>
#include <numeric>

#include "MCSCF.h"
#include "MCSCFDetail.h"
#include "Quantum/CI/StringCI.h"
#include "Quantum/Integrals/Integrals.h"
#include "Quantum/Integrals/IntegralTransforms.h"
#include "Dahlia/Tools/Threading.h"


//
//
namespace SCESS::MCSCF {
    //
    using namespace Eigen;
    //
    namespace Detail {
        //
        //Spaces up to this many determinants are diagonalised in full
        constexpr Index DENSE_LIMIT = 1000;
        //Larger spaces keep their active orbitals (not natural orbitals) in the final wavefunction, which saves a
        //second CI
        constexpr double NATURAL_ORBITAL_LIMIT = 2e5;
        //
        int NumRoots(const OrbitalPartition &partition, const CASOptions &options, bool tracking) {
            const int n = options.stateWeights.empty()
                              ? options.root + 1 + (tracking && options.root > 0 ? 1 : 0)
                              : (int) options.stateWeights.size();
            return (int) std::min<double>(n, partition.nDeterminants);
        }
        //
        CISolution SolveCI(const ActiveHamiltonian &ham, const OrbitalPartition &partition, const CASOptions &options,
                           int nRoots, const MatrixXd *guess, const VectorXd *previousTarget,
                           const DH::Thread *thread) {
            const auto n = (uint32_t) partition.nActive;
            const double targetS2 = partition.TargetSpinSquared();
            const CI::SpinOrbitalIntegrals ints{ham.h, ham.aaaa};
            const CI::FCISigma sigma(ints, n, (uint32_t) partition.nAlphaActive, (uint32_t) partition.nBetaActive,
                                     options.spinShift, targetS2);
            const Index nDet = sigma.Size();
            nRoots = (int) std::min<Index>(std::max(nRoots, 1), nDet);

            CISolution ci;
            VectorXd eigenvalues;
            if (nDet <= DENSE_LIMIT) {
                const MatrixXd H = sigma(MatrixXd::Identity(nDet, nDet));
                const SelfAdjointEigenSolver<MatrixXd> solver(0.5 * (H + H.transpose()));
                eigenvalues = solver.eigenvalues().head(nRoots);
                ci.vectors = solver.eigenvectors().leftCols(nRoots);
                ci.converged = true;
            } else {
                const VectorXd diagonal = sigma.Diagonal();
                MatrixXd start;
                if (guess && guess->rows() == nDet && guess->cols() >= nRoots)
                    start = guess->leftCols(nRoots);
                else {
                    //Unit vectors on the lowest diagonal elements
                    std::vector<Index> order(nDet);
                    std::iota(order.begin(), order.end(), 0);
                    std::partial_sort(order.begin(), order.begin() + nRoots, order.end(),
                                      [&](Index a, Index b) { return diagonal(a) < diagonal(b); });
                    start = MatrixXd::Zero(nDet, nRoots);
                    for (int k = 0; k < nRoots; k++)
                        start(order[k], k) = 1.0;
                }
                const CI::DavidsonResult davidson = CI::Davidson(sigma, diagonal, start,
                                                                 options.ciResidualTolerance, 1000, thread);
                if (thread && thread->ShouldStop())
                    return {};
                eigenvalues = davidson.eigenvalues;
                ci.vectors = davidson.eigenvectors;
                ci.converged = davidson.converged;
            }

            //The energies without the spin penalty: <H> = <H + shift (S^2 - target)> - shift (<S^2> - target)
            ci.energies.resize(nRoots);
            ci.spinSquared.resize(nRoots);
            for (int k = 0; k < nRoots; k++) {
                ci.vectors.col(k).normalize();
                ci.spinSquared(k) = ci.vectors.col(k).dot(sigma.SpinSquaredProduct(ci.vectors.col(k)));
                ci.energies(k) = ham.E_core + eigenvalues(k) - options.spinShift * (ci.spinSquared(k) - targetS2);
            }

            //The target root, tracked by overlap with the previous one
            ci.target = std::min(options.root, nRoots - 1);
            if (options.stateWeights.empty() && previousTarget && previousTarget->size() == nDet && options.root > 0) {
                double best = -1.0;
                for (int k = std::max(0, options.root - 1); k <= std::min(nRoots - 1, options.root + 1); k++) {
                    const double overlap = std::abs(ci.vectors.col(k).dot(*previousTarget));
                    if (overlap > best) {
                        best = overlap;
                        ci.target = k;
                    }
                }
            }

            //RDMs of the target or the weighted average of the states
            std::vector<std::pair<int, double> > states;
            if (options.stateWeights.empty())
                states.emplace_back(ci.target, 1.0);
            else {
                const double total = std::accumulate(options.stateWeights.begin(), options.stateWeights.end(), 0.0);
                for (int k = 0; k < (int) options.stateWeights.size() && k < nRoots; k++)
                    states.emplace_back(k, options.stateWeights[k] / total);
            }
            ci.gamma = MatrixXd::Zero(n, n);
            ci.Gamma.resize(n, n, n, n);
            ci.Gamma.setZero();
            for (const auto &[k, weight]: states) {
                const VectorXd v = ci.vectors.col(k);
                const CI::StringRDMs rdms = CI::ComputeRDMs(sigma.Alpha(), sigma.Beta(), v, v, true);
                ci.gamma += weight * rdms.Gamma1();
                ci.Gamma += weight * rdms.Gamma;
                ci.targetSpinSquared += weight * rdms.spinSquared;
            }
            //The energy from the RDMs (E_core + sum h gamma + 1/2 sum (tu|vw) Gamma)
            double activeEnergy = ci.gamma.cwiseProduct(ham.h).sum();
            if (n > 0) {
                const Tensor<double, 0> twoBody = (ham.aaaa * ci.Gamma).sum();
                activeEnergy += 0.5 * twoBody();
            }
            ci.energy = ham.E_core + activeEnergy;

            //The largest determinants of the target
            const VectorXd target = ci.vectors.col(ci.target);
            std::vector<Index> order(nDet);
            std::iota(order.begin(), order.end(), 0);
            const Index nLeading = std::min<Index>(8, nDet);
            std::partial_sort(order.begin(), order.begin() + nLeading, order.end(),
                              [&](Index a, Index b) { return std::abs(target(a)) > std::abs(target(b)); });
            const Index nBeta = sigma.NumBetaStrings();
            for (Index k = 0; k < nLeading; k++) {
                const double c = target(order[k]);
                if (std::abs(c) < 0.05 && k > 0)
                    break;
                const CI::OrbBitStr alpha = sigma.Alpha().strings[order[k] / nBeta];
                const CI::OrbBitStr beta = sigma.Beta().strings[order[k] % nBeta];
                std::string occupation;
                for (uint32_t p = 0; p < n; p++) {
                    const bool a = alpha >> p & 1ULL, b = beta >> p & 1ULL;
                    occupation += a && b ? '2' : a ? 'a' : b ? 'b' : '0';
                }
                ci.leadingDeterminants.emplace_back(c, occupation);
            }
            return ci;
        }
        //
        MatrixXd InactiveActiveFock(const Integrals::MolInts &mints, const MatrixXd &C,
                                    const OrbitalPartition &partition, const ActiveHamiltonian &ham,
                                    const MatrixXd &gamma, MatrixXd *FI_MO) {
            using namespace Integrals::Transforms;
            const Index nI = partition.nInactive, nA = partition.nActive;
            MatrixXd F_AO = ham.FI_AO;
            if (nA > 0) {
                const MatrixXd Ca = C.middleCols(nI, nA);
                const MatrixXd Da = Ca * gamma * Ca.transpose();
                F_AO += CoulombMatrix(mints.eri, Da) - 0.5 * ExchangeMatrix(mints.eri, Da);
            }
            if (FI_MO)
                *FI_MO = C.transpose() * ham.FI_AO * C;
            return C.transpose() * F_AO * C;
        }
        //
        MatrixXd Canonicalise(const Integrals::MolInts &mints, const MatrixXd &C, const OrbitalPartition &partition,
                              const ActiveHamiltonian &ham, const MatrixXd &gamma, VectorXd &energies,
                              VectorXd &occupations) {
            const Index nI = partition.nInactive, nA = partition.nActive, nV = partition.nVirtual;
            const Index nMO = C.cols();
            const MatrixXd FIA = InactiveActiveFock(mints, C, partition, ham, gamma);

            MatrixXd U = MatrixXd::Identity(nMO, nMO);
            energies.resize(nMO);
            occupations = VectorXd::Zero(nMO);
            occupations.head(nI).setConstant(2.0);
            auto Diagonalise = [&](Index first, Index size) {
                if (size == 0)
                    return;
                const SelfAdjointEigenSolver<MatrixXd> solver(FIA.block(first, first, size, size));
                U.block(first, first, size, size) = solver.eigenvectors();
                energies.segment(first, size) = solver.eigenvalues();
            };
            Diagonalise(0, nI);
            Diagonalise(nI + nA, nV);
            if (nA > 0) {
                if (partition.nDeterminants <= NATURAL_ORBITAL_LIMIT) {
                    //Natural orbitals, the most occupied first
                    const SelfAdjointEigenSolver<MatrixXd> solver(gamma);
                    const MatrixXd Ua = solver.eigenvectors().rowwise().reverse();
                    U.block(nI, nI, nA, nA) = Ua;
                    occupations.segment(nI, nA) = solver.eigenvalues().reverse();
                    energies.segment(nI, nA) = (Ua.transpose() * FIA.block(nI, nI, nA, nA) * Ua).diagonal();
                } else {
                    occupations.segment(nI, nA) = gamma.diagonal();
                    energies.segment(nI, nA) = FIA.block(nI, nI, nA, nA).diagonal();
                }
            }
            return C * U;
        }
        //
        void Store(const CISolution &ci, CAS_Wfn &wfn) {
            wfn.energy = ci.energy;
            wfn.rootEnergies = ci.energies;
            wfn.rootSpinSquared = ci.spinSquared;
            wfn.targetRoot = ci.target;
            wfn.ciVectors = ci.vectors;
            wfn.gamma = ci.gamma;
            wfn.Gamma = ci.Gamma;
            wfn.spinSquared = ci.targetSpinSquared;
            wfn.leadingDeterminants = ci.leadingDeterminants;
        }
        //
        void PrintSummary(const CAS_Wfn &wfn, std::stringstream &console) {
            const Index nI = wfn.partition.nInactive, nA = wfn.partition.nActive;
            console << std::fixed << std::setprecision(10);
            console << "\n   Root      E (hartrees)        <S^2>\n";
            for (Index k = 0; k < wfn.rootEnergies.size(); k++)
                console << "   " << std::setw(4) << k << (k == wfn.targetRoot ? " * " : "   ") << std::setw(18) <<
                        wfn.rootEnergies(k) << "   " << std::setprecision(6) << std::setw(10) <<
                        wfn.rootSpinSquared(k) << std::setprecision(10) << "\n";
            console << "\n   Leading determinants of root " << wfn.targetRoot << " (active orbitals " << nI + 1 << "-" <<
                    nI + nA << "; 2 = doubly occupied, a/b = alpha/beta, 0 = empty):\n";
            for (const auto &[c, occupation]: wfn.leadingDeterminants)
                console << "      " << std::setprecision(6) << std::setw(10) << c << "   " << occupation << "\n";
            console << "\n   Natural occupations of the active orbitals:";
            for (Index t = 0; t < nA; t++)
                console << (t % 8 == 0 ? "\n      " : " ") << std::setprecision(6) << wfn.occupations(nI + t);
            console << std::defaultfloat << std::setprecision(6) << "\n";
        }
        //
        //
    }
    //
    //
    CAS_Wfn CASCI(const Integrals::MolInts &mints, const MatrixXd &C, const OrbitalPartition &partition, double Vnn,
                  const CASOptions &options, const DH::Thread *thread, std::stringstream *console) {
        using namespace Detail;
        if (console)
            *console << "\n--- " << MethodName(false, partition.nActiveElectrons(), (int) partition.nActive) <<
                    " ---\n   Inactive orbitals: " << partition.nInactive << ", active orbitals: " <<
                    partition.nActive << " (" << partition.nAlphaActive << " alpha and " << partition.nBetaActive <<
                    " beta electrons), virtual orbitals: " << partition.nVirtual << "\n   Determinants: " <<
                    (long long) partition.nDeterminants << "\n";

        CAS_Wfn wfn;
        wfn.partition = partition;
        ActiveHamiltonian ham = BuildActiveHamiltonian(mints, C, partition, Vnn, false);
        const int nRoots = NumRoots(partition, options, false);
        CISolution ci = SolveCI(ham, partition, options, nRoots, nullptr, nullptr, thread);
        if (thread && thread->ShouldStop())
            return {};

        //The final orbitals; the energy is invariant to them but the CI vectors are re-solved for natural orbitals
        wfn.C = Canonicalise(mints, C, partition, ham, ci.gamma, wfn.orbitalEnergies, wfn.occupations);
        if (partition.nActive > 0 && partition.nDeterminants <= NATURAL_ORBITAL_LIMIT) {
            ham = BuildActiveHamiltonian(mints, wfn.C, partition, Vnn, false);
            const double energy = ci.energy;
            ci = SolveCI(ham, partition, options, nRoots, nullptr, nullptr, thread);
            if (console && std::abs(ci.energy - energy) > 1e-7)
                *console << "!!! The CASCI energy changed by " << ci.energy - energy << " in the natural orbitals !!!\n";
        }
        Store(ci, wfn);
        wfn.E_core = ham.E_core;
        wfn.converged = ci.converged;

        if (console) {
            PrintSummary(wfn, *console);
            if (!wfn.converged)
                *console << "!!! The CASCI diagonalisation failed to converge !!!\n";
            *console << std::setprecision(10) << "\n   E(" << MethodName(false, partition.nActiveElectrons(),
                                                                    (int) partition.nActive) << ") = " << wfn.energy <<
                    " hartrees, <S^2> = " << std::setprecision(6) << wfn.spinSquared << "\n";
        }
        return wfn;
    }
    //
    //
}
