#include <Quantum/Q_PCH.h>
#include <algorithm>
#include <deque>
#include <iomanip>
#include <numeric>
#include <random>

#include "MCSCF.h"
#include "MCSCFDetail.h"
#include "Quantum/Integrals/Integrals.h"
#include "Quantum/Molecule.h"
#include "Tensor/TensorOperations.h"
#include "Tensor/TensorEinsum.h"
#include "Dahlia/Tools/Threading.h"
#include "Utilities/Progress.h"
#include "Quantum/CI/CI.h"


//
//
namespace SCESS::MCSCF {
    //
    using namespace Eigen;
    //
    namespace {
        //
        struct OrbitalTerms {
            //dE/dkappa over RotationPairs
            VectorXd gradient;
            //Approximate diagonal of the orbital Hessian, as is and floored for preconditioning
            VectorXd approximateDiagonal, hessianDiagonal;
        };
        //
        //The orbital gradient from the generalised Fock matrix (Helgaker, Jorgensen & Olsen, section 10.8)
        //  F_iq = 2 (FI + FA)_qi,  F_tq = sum_u gamma_tu FI_qu + sum_uvw Gamma_tuvw (qu|vw),  F_aq = 0
        //and dE/dkappa_pq = 2 (F_qp - F_pq) for the orbitals C exp(kappa), with the diagonal Hessian of Chaban,
        //Schmidt & Gordon, Theor. Chem. Acc. 97, 88 (1997)
        OrbitalTerms ComputeOrbitalTerms(const Integrals::MolInts &mints, const MatrixXd &C,
                                         const OrbitalPartition &partition, const ActiveHamiltonian &ham,
                                         const MatrixXd &gamma, const TEITensor &Gamma) {
            const Index nI = partition.nInactive, nA = partition.nActive, nMO = C.cols();
            MatrixXd FI;
            const MatrixXd FIA = Detail::InactiveActiveFock(mints, C, partition, ham, gamma, &FI);

            MatrixXd F = MatrixXd::Zero(nMO, nMO);
            F.topRows(nI) = 2.0 * FIA.leftCols(nI).transpose();
            if (nA > 0) {
                enum { q, t, u, v, w };
                const MatrixXd twoBody = TensorToMatrix(
                    Einsum<Indices<q, u, v, w>, Indices<t, u, v, w>, Indices<q, t> >(ham.paaa, Gamma));
                F.middleRows(nI, nA) = (FI.middleCols(nI, nA) * gamma.transpose() + twoBody).transpose();
            }

            const auto pairs = RotationPairs(partition);
            OrbitalTerms terms;
            terms.gradient.resize((Index) pairs.size());
            terms.hessianDiagonal.resize((Index) pairs.size());
            terms.approximateDiagonal.resize((Index) pairs.size());
            for (size_t k = 0; k < pairs.size(); k++) {
                const auto [p, q] = pairs[k];
                terms.gradient((Index) k) = 2.0 * (F(q, p) - F(p, q));
                double h;
                if (p >= nI + nA && q < nI)
                    //virtual-inactive
                    h = 4.0 * FIA(p, p) - 4.0 * FIA(q, q);
                else if (p >= nI + nA) {
                    //virtual-active
                    const Index t = q - nI;
                    h = 2.0 * gamma(t, t) * FIA(p, p) - 2.0 * F(q, q);
                } else {
                    //active-inactive
                    const Index t = p - nI;
                    h = 4.0 * FIA(p, p) - 4.0 * FIA(q, q) + 2.0 * gamma(t, t) * FIA(q, q) - 2.0 * F(p, p);
                }
                terms.approximateDiagonal((Index) k) = h;
                terms.hessianDiagonal((Index) k) = std::max(h, 0.05);
            }
            return terms;
        }
        //
        //-H g by the two-loop recursion of L-BFGS, the inverse diagonal Hessian as the initial Hessian
        VectorXd LBFGSDirection(const VectorXd &g, const VectorXd &diagonal,
                                const std::deque<std::pair<VectorXd, VectorXd> > &history) {
            VectorXd r = g;
            std::vector<double> alpha(history.size());
            for (Index k = (Index) history.size() - 1; k >= 0; k--) {
                const auto &[s, y] = history[k];
                alpha[k] = s.dot(r) / y.dot(s);
                r -= alpha[k] * y;
            }
            r = r.cwiseQuotient(diagonal);
            for (size_t k = 0; k < history.size(); k++) {
                const auto &[s, y] = history[k];
                const double beta = y.dot(r) / y.dot(s);
                r += (alpha[k] - beta) * s;
            }
            return -r;
        }
        //
        //A direction of negative curvature of the orbital Hessian of E(kappa) = min_c E(kappa, c) (the CI relaxed),
        //if there is one: the lowest Ritz pair of a Krylov space of Hessian products from finite differences of the
        //analytic gradient (one-sided, as the gradient vanishes at the converged point). The space starts from a
        //random vector, which has components along the rotations that break the symmetry of the orbitals (along which
        //the gradient vanishes identically), and the rotations of lowest approximate curvature. It stops at the
        //first negative Ritz value below -threshold, as any such direction leads down from a saddle point.
        struct HessianEigenpair {
            double eigenvalue = 0.0;
            VectorXd direction;
        };
        //
        HessianEigenpair NegativeCurvature(const Integrals::MolInts &mints, const MatrixXd &C,
                                           const OrbitalPartition &partition, double Vnn, const CASOptions &options,
                                           int nRoots, const Detail::CISolution &ci, const VectorXd &gradient,
                                           const VectorXd &approximateDiagonal, double threshold,
                                           const DH::Thread *thread) {
            const Index n = approximateDiagonal.size();
            const VectorXd target = ci.vectors.col(ci.target);
            constexpr double h = 5e-4;
            auto Product = [&](const VectorXd &u) {
                const MatrixXd rotated = RotateOrbitals(C, mints.S, partition, h * u);
                const ActiveHamiltonian ham = BuildActiveHamiltonian(mints, rotated, partition, Vnn, true);
                const Detail::CISolution relaxed = Detail::SolveCI(ham, partition, options, nRoots, &ci.vectors,
                                                                   &target, thread);
                const VectorXd g = ComputeOrbitalTerms(mints, rotated, partition, ham, relaxed.gamma,
                                                       relaxed.Gamma).gradient;
                return VectorXd((g - gradient) / h);
            };

            const Index maxSubspace = std::min<Index>(n, 20);
            MatrixXd V(n, 0), HV(n, 0);
            auto Add = [&](VectorXd v) {
                for (int pass = 0; pass < 2; pass++)
                    v -= V * (V.transpose() * v);
                const double norm = v.norm();
                if (norm < 1e-8 || V.cols() >= maxSubspace || (thread && thread->ShouldStop()))
                    return;
                v /= norm;
                V.conservativeResize(n, V.cols() + 1);
                V.col(V.cols() - 1) = v;
                HV.conservativeResize(n, HV.cols() + 1);
                HV.col(HV.cols() - 1) = Product(v);
            };

            std::mt19937 generator(1234);
            std::uniform_real_distribution<double> uniform(-1.0, 1.0);
            VectorXd random(n);
            for (Index k = 0; k < n; k++)
                random(k) = uniform(generator);
            Add(random);
            std::vector<Index> order(n);
            std::iota(order.begin(), order.end(), 0);
            const Index nLowest = std::min<Index>(3, n);
            std::partial_sort(order.begin(), order.begin() + nLowest, order.end(),
                              [&](Index a, Index b) { return approximateDiagonal(a) < approximateDiagonal(b); });
            for (Index k = 0; k < nLowest; k++)
                Add(VectorXd::Unit(n, order[k]));

            HessianEigenpair lowest;
            while (V.cols() > 0) {
                if (thread && thread->ShouldStop())
                    return {};
                const MatrixXd subspace = V.transpose() * HV;
                const SelfAdjointEigenSolver<MatrixXd> solver(0.5 * (subspace + subspace.transpose()));
                lowest.eigenvalue = solver.eigenvalues()(0);
                lowest.direction = V * solver.eigenvectors().col(0);
                const VectorXd residual = HV * solver.eigenvectors().col(0) - lowest.eigenvalue * lowest.direction;
                if (lowest.eigenvalue < -threshold || residual.norm() < 1e-4 || V.cols() >= maxSubspace)
                    break;
                const Index size = V.cols();
                Add(residual);
                if (V.cols() == size)
                    break;
            }
            return lowest;
        }
        //
        //
    }
    //
    VectorXd OrbitalGradient(const Integrals::MolInts &mints, const MatrixXd &C, const OrbitalPartition &partition,
                             double Vnn, const CASOptions &options, double *energy) {
        const ActiveHamiltonian ham = BuildActiveHamiltonian(mints, C, partition, Vnn, true);
        const Detail::CISolution ci = Detail::SolveCI(ham, partition, options,
                                                      Detail::NumRoots(partition, options, false), nullptr, nullptr,
                                                      nullptr);
        if (energy)
            *energy = ci.energy;
        return ComputeOrbitalTerms(mints, C, partition, ham, ci.gamma, ci.Gamma).gradient;
    }
    //
    //
    CAS_Wfn CASSCF(const Integrals::MolInts &mints, const MatrixXd &startC, const OrbitalPartition &partition,
                   double Vnn, const CASOptions &options, const DH::Thread *thread, std::stringstream *console) {
        using namespace Detail;
        const std::string name = MethodName(true, partition.nActiveElectrons(), (int) partition.nActive);
        const auto nPairs = (Index) RotationPairs(partition).size();
        if (console)
            *console << "\n--- " << name << " ---\n   Inactive orbitals: " << partition.nInactive <<
                    ", active orbitals: " << partition.nActive << " (" << partition.nAlphaActive << " alpha and " <<
                    partition.nBetaActive << " beta electrons), virtual orbitals: " << partition.nVirtual <<
                    "\n   Determinants: " << (long long) partition.nDeterminants << ", orbital rotations: " <<
                    nPairs << "\n\n   Iter        E(CASSCF)          dE          |g|        |step|    trust\n";

        CAS_Wfn wfn;
        wfn.partition = partition;
        const int nRoots = NumRoots(partition, options, true);

        MatrixXd C = startC;
        double trust = options.maxStep;
        std::deque<std::pair<VectorXd, VectorXd> > history;

        //The last accepted point
        MatrixXd previousC;
        CISolution previousCI;
        VectorXd previousGradient, previousStep;
        double previousEnergy = 0.0;
        bool havePrevious = false, stepWasClipped = false;

        ActiveHamiltonian ham;
        CISolution ci;
        bool converged = false;
        int iteration = 0, escapes = 0;
        constexpr int MAX_ESCAPES = 5;
        for (; iteration <= options.maxMacroIterations; iteration++) {
            if (thread && thread->ShouldStop())
                return {};

            //The CI over the current orbitals, warm started from the last accepted CI (the progress reports of its
            //Davidson iterations are muted in favour of the macro-iterations)
            ham = BuildActiveHamiltonian(mints, C, partition, Vnn, true);
            {
                Progress::ScopedSink mute{Progress::Sink{}};
                const VectorXd previousTarget = havePrevious ? VectorXd(previousCI.vectors.col(previousCI.target))
                                                             : VectorXd();
                ci = SolveCI(ham, partition, options, nRoots, havePrevious ? &previousCI.vectors : nullptr,
                             havePrevious ? &previousTarget : nullptr, thread);
            }
            if (thread && thread->ShouldStop())
                return {};
            if (iteration == 0)
                wfn.E_startCASCI = ci.energy;
            if (havePrevious && ci.target != previousCI.target && console)
                *console << "   (the target state moved from root " << previousCI.target << " to root " <<
                        ci.target << ")\n";

            OrbitalTerms terms = ComputeOrbitalTerms(mints, C, partition, ham, ci.gamma, ci.Gamma);

            //Reject a step which raised the energy: return to the last point with a smaller trust radius
            if (havePrevious && ci.energy > previousEnergy + 1e-10 * std::max(1.0, std::abs(previousEnergy))) {
                if (console)
                    *console << "   " << std::setw(4) << iteration << "   step rejected (dE = " << std::scientific <<
                            std::setprecision(2) << ci.energy - previousEnergy << std::defaultfloat <<
                            "), halving the trust radius\n";
                trust *= 0.5;
                history.clear();
                C = previousC;
                ci = previousCI;
                ham = BuildActiveHamiltonian(mints, C, partition, Vnn, true);
                terms = ComputeOrbitalTerms(mints, C, partition, ham, ci.gamma, ci.Gamma);
                if (trust < 1e-7)
                    break;
            } else if (havePrevious) {
                //Accepted: the curvature pair of the step
                const VectorXd y = terms.gradient - previousGradient;
                if (y.dot(previousStep) > 1e-12 * y.norm() * previousStep.norm()) {
                    history.emplace_back(previousStep, y);
                    if ((int) history.size() > options.lbfgsMemory)
                        history.pop_front();
                }
                if (stepWasClipped)
                    trust = std::min(1.5 * trust, 1.0);
            }

            const double gradientNorm = terms.gradient.norm();
            const double dE = havePrevious ? ci.energy - previousEnergy : 0.0;
            Progress::Report(Progress::ENERGY_PLOT, "E(CASSCF)", (double) iteration, ci.energy);
            if (nPairs > 0)
                Progress::Report(Progress::CONVERGENCE_PLOT, "|orbital gradient|", (double) iteration, gradientNorm);

            const bool energyConverged = !havePrevious || std::abs(dE) < options.energyTolerance;
            if (gradientNorm < options.gradientTolerance && energyConverged && ci.converged) {
                if (console)
                    *console << "   " << std::setw(4) << iteration << std::fixed << std::setprecision(10) <<
                            std::setw(20) << ci.energy << std::scientific << std::setprecision(2) << std::setw(12) <<
                            dE << std::setw(12) << gradientNorm << std::defaultfloat << "\n";
                wfn.gradientNorm = gradientNorm;

                //A saddle point (stationary only by the symmetry of the orbitals) continues down the direction of
                //negative curvature
                if (options.stabilityCheck && nPairs > 0 && escapes < MAX_ESCAPES &&
                    iteration < options.maxMacroIterations) {
                    Progress::ScopedSink mute{Progress::Sink{}};
                    constexpr double threshold = 1e-3;
                    const HessianEigenpair lowest = NegativeCurvature(
                        mints, C, partition, Vnn, options, nRoots, ci, terms.gradient, terms.approximateDiagonal,
                        threshold, thread);
                    if (thread && thread->ShouldStop())
                        return {};
                    if (console)
                        *console << "   Stability: lowest orbital Hessian eigenvalue found " << std::scientific <<
                                std::setprecision(3) << lowest.eigenvalue << std::defaultfloat <<
                                (lowest.eigenvalue < -threshold ? " (a saddle point)" : " (a minimum)") << "\n";
                    if (lowest.eigenvalue < -threshold) {
                        MatrixXd lower;
                        double lowerEnergy = ci.energy;
                        for (const double sign: {1.0, -1.0}) {
                            for (double length = 0.5; length > 0.01 && lower.size() == 0; length *= 0.5) {
                                const MatrixXd trial = RotateOrbitals(C, mints.S, partition,
                                                                      sign * length * lowest.direction);
                                const ActiveHamiltonian trialHam = BuildActiveHamiltonian(
                                    mints, trial, partition, Vnn, false);
                                const double energy = SolveCI(trialHam, partition, options, nRoots, nullptr,
                                                              nullptr, thread).energy;
                                if (energy < ci.energy - 1e-7) {
                                    lower = trial;
                                    lowerEnergy = energy;
                                }
                            }
                            if (lower.size() > 0)
                                break;
                        }
                        if (lower.size() > 0) {
                            if (console)
                                *console << "   Saddle point: following the negative curvature (E = " << std::fixed <<
                                        std::setprecision(10) << lowerEnergy << std::defaultfloat << ")\n";
                            escapes++;
                            C = lower;
                            history.clear();
                            trust = options.maxStep;
                            havePrevious = false;
                            continue;
                        }
                    }
                }
                converged = true;
                break;
            }
            if (iteration == options.maxMacroIterations) {
                wfn.gradientNorm = gradientNorm;
                break;
            }

            //The L-BFGS step in the trust region (a descent direction, or the diagonal Newton step)
            VectorXd step = LBFGSDirection(terms.gradient, terms.hessianDiagonal, history);
            if (step.dot(terms.gradient) >= 0.0) {
                history.clear();
                step = -terms.gradient.cwiseQuotient(terms.hessianDiagonal);
            }
            stepWasClipped = step.norm() > trust;
            if (stepWasClipped)
                step *= trust / step.norm();

            if (console)
                *console << "   " << std::setw(4) << iteration << std::fixed << std::setprecision(10) <<
                        std::setw(20) << ci.energy << std::scientific << std::setprecision(2) << std::setw(12) << dE <<
                        std::setw(12) << gradientNorm << std::setw(12) << step.norm() << std::setw(10) << trust <<
                        std::defaultfloat << "\n";

            previousC = C;
            previousCI = ci;
            previousGradient = terms.gradient;
            previousStep = step;
            previousEnergy = ci.energy;
            havePrevious = true;
            wfn.gradientNorm = gradientNorm;
            C = RotateOrbitals(C, mints.S, partition, step);
        }
        wfn.iterations = iteration;

        //Final orbitals: canonical inactive and virtual, natural active orbitals, with the CI re-solved over them
        const double energy = ci.energy;
        const int target = ci.target;
        wfn.C = Canonicalise(mints, C, partition, ham, ci.gamma, wfn.orbitalEnergies, wfn.occupations);
        if (partition.nActive > 0 && partition.nDeterminants <= 2e5) {
            ham = BuildActiveHamiltonian(mints, wfn.C, partition, Vnn, false);
            CASOptions finalOptions = options;
            finalOptions.root = target;
            Progress::ScopedSink mute{Progress::Sink{}};
            ci = SolveCI(ham, partition, finalOptions, std::max(nRoots, target + 1), nullptr, nullptr, thread);
            if (console && std::abs(ci.energy - energy) > 1e-7)
                *console << "!!! The CASSCF energy changed by " << ci.energy - energy <<
                        " in the natural orbitals !!!\n";
        }
        Store(ci, wfn);
        wfn.E_core = ham.E_core;
        wfn.converged = converged && ci.converged;

        if (console) {
            if (wfn.converged)
                *console << "\n   " << name << " converged in " << wfn.iterations << " macro-iterations\n";
            else
                *console << "\n!!! " << name << " failed to converge in " << wfn.iterations <<
                        " macro-iterations (|g| = " << wfn.gradientNorm << ") !!!\n";
            PrintSummary(wfn, *console);
            *console << std::setprecision(10) << "\n   E(CASCI, starting orbitals) = " << wfn.E_startCASCI <<
                    " hartrees\n   E(" << name << ") = " << wfn.energy << " hartrees, <S^2> = " <<
                    std::setprecision(6) << wfn.spinSquared << "\n";
        }
        return wfn;
    }
    //
    CAS_Wfn RunCAS(bool scf, const Integrals::MolInts &mints, const Molecule &molecule, const StartingOrbitals &start,
                   const CASOptions &options, const DH::Thread *thread, std::stringstream *console) {
        const OrbitalPartition partition = SelectActiveSpace(molecule.GetNoAlphaElectrons(),
                                                             molecule.GetNoBetaElectrons(), start.C.cols(), options);
        const MatrixXd C = OrderColumns(start, partition, options, console);
        const double Vnn = molecule.CalculateVnn();
        return scf
                   ? CASSCF(mints, C, partition, Vnn, options, thread, console)
                   : CASCI(mints, C, partition, Vnn, options, thread, console);
    }
    //
    //
}
