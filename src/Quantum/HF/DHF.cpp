#include<Quantum/Q_PCH.h>
//
#include <cfloat>
#include <chrono>
#include <cstdlib>
#include <libint2.hpp>
#include <fmt/format.h>
//
#include "DHF.h"
#include "DIIS.h"
#include "Quantum/Basis/BasisSet.h"
#include "Quantum/Molecule.h"
#include "Tensor/TensorEinsum.h"
#include "Dahlia/Tools/Threading.h"
#include "Utilities/Profiler.h"
#include "Utilities/Progress.h"

//
//
namespace SCESS::HF {
    //
    //
    using namespace Eigen;
    using namespace Integrals::LibCint;
    //
    //
    namespace {
        enum {
            I, J, K, L
        };
        //
        using CTensor2 = Eigen::Tensor<Complex, 2>;
        //
        //The two electron interactions included, in the order they are switched on (as PySCF does): converging with
        //the cheaper (LL|LL) and (SS|LL) first gives a good guess for the full calculation
        enum class CoulombLevel {
            LLLL,
            SSLL,
            SSSS
        };

        const char *LevelName(CoulombLevel level) {
            switch (level) {
                case CoulombLevel::LLLL: return "(LL|LL)";
                case CoulombLevel::SSLL: return "(LL|LL)+(SS|LL)";
                default: return "(LL|LL)+(SS|LL)+(SS|SS)";
            }
        }
        //
        CTensor2 ToTensor(const MatrixXcd &M) {
            CTensor2 t(M.rows(), M.cols());
            Map<MatrixXcd>(t.data(), M.rows(), M.cols()) = M;
            return t;
        }

        MatrixXcd ToMatrix(const CTensor2 &t) {
            return Map<const MatrixXcd>(t.data(), t.dimension(0), t.dimension(1));
        }
        //
        //G = J - K for the four component density D, with J_ij = sum_kl (ij|kl) D_lk and K_il = sum_jk (ij|kl) D_jk.
        //Only same-component pairs interact under the Coulomb operator: (LL|LL), (SS|LL), (LL|SS) and (SS|SS).
        MatrixXcd TwoElectronPotential(const DiracInts &ints, const MatrixXcd &D, CoulombLevel level) {
            SCESS_PROFILE_SCOPE("DHF/J and K");
            const Index n = ints.n2c;
            const CTensor2 dLL = ToTensor(D.topLeftCorner(n, n));

            MatrixXcd G = MatrixXcd::Zero(2 * n, 2 * n);
            G.topLeftCorner(n, n) =
                    ToMatrix(Einsum<Indices<I, J, K, L>, Indices<L, K>, Indices<I, J> >(ints.LLLL, dLL)) -
                    ToMatrix(Einsum<Indices<I, J, K, L>, Indices<J, K>, Indices<I, L> >(ints.LLLL, dLL));

            if (level == CoulombLevel::LLLL)
                return G;

            //(SS|LL): the first pair is small component, the second large
            const CTensor2 dSS = ToTensor(D.bottomRightCorner(n, n));
            const CTensor2 dSL = ToTensor(D.bottomLeftCorner(n, n));
            //J_LL from the small component density, through (LL|SS)_ijkl = (SS|LL)_klij
            G.topLeftCorner(n, n) += ToMatrix(
                Einsum<Indices<K, L, I, J>, Indices<L, K>, Indices<I, J> >(ints.SSLL, dSS));
            G.bottomRightCorner(n, n) += ToMatrix(
                Einsum<Indices<I, J, K, L>, Indices<L, K>, Indices<I, J> >(ints.SSLL, dLL));
            //Exchange between the components: K_SL from (S S|L L) and D_SL, and K_LS = K_SL^dagger
            const MatrixXcd K_SL = ToMatrix(
                Einsum<Indices<I, J, K, L>, Indices<J, K>, Indices<I, L> >(ints.SSLL, dSL));
            G.bottomLeftCorner(n, n) -= K_SL;
            G.topRightCorner(n, n) -= K_SL.adjoint();

            if (level == CoulombLevel::SSSS)
                G.bottomRightCorner(n, n) +=
                        ToMatrix(Einsum<Indices<I, J, K, L>, Indices<L, K>, Indices<I, J> >(ints.SSSS, dSS)) -
                        ToMatrix(Einsum<Indices<I, J, K, L>, Indices<J, K>, Indices<I, L> >(ints.SSSS, dSS));
            return G;
        }
        //
        //Canonical orthogonalisation of one (Hermitian, positive definite) block of the overlap, dropping the
        //eigenvectors with eigenvalues below relThreshold times the largest. The threshold is relative because the
        //small component overlap is about 1/4c^2 of the large one.
        MatrixXcd CanonicalOrthogonaliser(const MatrixXcd &S, double relThreshold, Index &dropped) {
            SelfAdjointEigenSolver<MatrixXcd> eig(S);
            const VectorXd &s = eig.eigenvalues();
            const double limit = relThreshold * s.maxCoeff();
            std::vector<Index> kept;
            for (Index i = 0; i < s.size(); i++)
                if (s(i) > limit)
                    kept.push_back(i);
            dropped = s.size() - (Index) kept.size();

            MatrixXcd X(S.rows(), (Index) kept.size());
            for (Index c = 0; c < (Index) kept.size(); c++)
                X.col(c) = eig.eigenvectors().col(kept[c]) / std::sqrt(s(kept[c]));
            return X;
        }
    }
    //
    //
    double DiracIntegralBytes(size_t n2c, bool includeSSSS) {
        return (includeSSSS ? 3.0 : 2.0) * std::pow((double) n2c, 4) * sizeof(Complex);
    }

    double DiracIntegralMemoryLimit() {
        double gb = 16.0;
        if (const char *value = std::getenv("SCESS_DHF_MAX_GB"))
            if (const double v = std::atof(value); v > 0.0)
                gb = v;
        return gb * 1e9;
    }
    //
    //
    DiracInts EvaluateDiracIntegrals(const CintBasis &basis, bool includeSSSS, const DH::Thread *thread,
                                     std::stringstream *console) {
        const Index n = basis.n2c;
        const double c = SPEED_OF_LIGHT;

        const double bytes = DiracIntegralBytes((size_t) n, includeSSSS);
        if (console)
            *console << fmt::format("Using {} spinor functions per component ({} in total); the two electron "
                                    "integrals need {:.2f} GB\n", n, 2 * n, bytes / 1e9);
        if (bytes > DiracIntegralMemoryLimit())
            throw std::runtime_error(fmt::format(
                "The DHF two electron integrals need {:.1f} GB, more than the limit of {:.1f} GB (set "
                "SCESS_DHF_MAX_GB to raise it)", bytes / 1e9, DiracIntegralMemoryLimit() / 1e9));

        DiracInts ints;
        ints.n2c = n;
        {
            SCESS_PROFILE_SCOPE("Integrals/DHF one electron");
            const MatrixXcd S_LL = SpinorOneElectron(basis, OneElectron::Overlap);
            const MatrixXcd spsp = SpinorOneElectron(basis, OneElectron::SpSp);
            const MatrixXcd V = SpinorOneElectron(basis, OneElectron::Nuclear);
            const MatrixXcd W = SpinorOneElectron(basis, OneElectron::SpNucSp);
            const MatrixXcd T = 0.5 * spsp;

            ints.S = MatrixXcd::Zero(2 * n, 2 * n);
            ints.S.topLeftCorner(n, n) = S_LL;
            ints.S.bottomRightCorner(n, n) = spsp / (4.0 * c * c);

            ints.H.resize(2 * n, 2 * n);
            ints.H.topLeftCorner(n, n) = V;
            ints.H.topRightCorner(n, n) = T;
            ints.H.bottomLeftCorner(n, n) = T;
            ints.H.bottomRightCorner(n, n) = W / (4.0 * c * c) - T;
        }
        if (thread && thread->ShouldStop())
            return {};

        ints.LLLL = SpinorTwoElectron(basis, TwoElectron::LLLL, 1.0, thread);
        if (thread && thread->ShouldStop())
            return {};
        ints.SSLL = SpinorTwoElectron(basis, TwoElectron::SSLL, 1.0 / (4.0 * c * c), thread);
        if (thread && thread->ShouldStop())
            return {};
        if (includeSSSS)
            ints.SSSS = SpinorTwoElectron(basis, TwoElectron::SSSS, 1.0 / (16.0 * c * c * c * c), thread);
        if (thread && thread->ShouldStop())
            return {};
        return ints;
    }
    //
    //
    DHF_Wfn DHF(const Molecule &molecule, const BasisSet &basisSet, const DHFOptions &options,
                const DH::Thread *thread, std::stringstream *console, DiracInts *intsOut) {
        using namespace std::chrono;

        if (console) {
            *console << "\n---Dirac-Hartree-Fock (Dirac-Coulomb)---\n";
            const bool cartesian = std::any_of(basisSet.GetShells().begin(), basisSet.GetShells().end(),
                                               [](const libint2::Shell &s) { return !s.contr[0].pure; });
            if (cartesian)
                *console << "Note: the basis set has Cartesian shells, but the spinor functions are built from "
                        "pure (spherical) angular functions\n";
            *console << fmt::format("Speed of light c = {} a.u., {} nucleus, (SS|SS) {}\n", SPEED_OF_LIGHT,
                                    options.nuclearModel == NuclearModel::Gaussian ? "Gaussian" : "point",
                                    options.includeSSSS ? "included" : "left out");
            *console << "\nBeginning integral evaluation...\n";
        }

        auto basis = std::make_shared<const CintBasis>(BuildCintBasis(basisSet, molecule, options.nuclearModel));
        const auto start = high_resolution_clock::now();
        DiracInts ints = EvaluateDiracIntegrals(*basis, options.includeSSSS, thread, console);
        if (thread && thread->ShouldStop())
            return {};
        if (console)
            *console << "Integral evaluation completed in " <<
                    duration_cast<milliseconds>(high_resolution_clock::now() - start).count() << " milliseconds\n";

        //Kramers-unrestricted DHF fills the lowest spinors, so a multiplicity cannot be imposed
        if (molecule.HasMultiplicity())
            throw std::runtime_error("Dirac-Hartree-Fock does not support a set multiplicity (it fills the lowest "
                                     "spinors)");
        DHF_Wfn wfn = DHF(ints, std::move(basis), molecule.GetNoElectrons(), molecule.CalculateVnn(), options,
                          thread, console);
        if (intsOut) {
            if (wfn.qed.relaxed)
                ints.H += wfn.qed.H;
            *intsOut = std::move(ints);
        }
        return wfn;
    }
    //
    //
    DHF_Wfn DHF(const DiracInts &ints, std::shared_ptr<const CintBasis> basis, size_t nElectrons, double Vnn,
                const DHFOptions &options, const DH::Thread *thread, std::stringstream *console) {
        const Index n2c = ints.n2c, n4c = 2 * n2c;
        const double c2 = SPEED_OF_LIGHT * SPEED_OF_LIGHT;
        const MatrixXcd &S = ints.S;

        //The overlap is block diagonal, so each component is orthogonalised on its own
        Index droppedL = 0, droppedS = 0;
        const MatrixXcd X_L = CanonicalOrthogonaliser(S.topLeftCorner(n2c, n2c), 1e-9, droppedL);
        const MatrixXcd X_S = CanonicalOrthogonaliser(S.bottomRightCorner(n2c, n2c), 1e-9, droppedS);
        MatrixXcd X = MatrixXcd::Zero(n4c, X_L.cols() + X_S.cols());
        X.topLeftCorner(n2c, X_L.cols()) = X_L;
        X.bottomRightCorner(n2c, X_S.cols()) = X_S;
        if (console && droppedL + droppedS > 0)
            *console << fmt::format("Removed {} large and {} small component linear dependencies\n", droppedL,
                                    droppedS);
        //Each small component function gives one negative energy solution
        const Index expectedNegative = X_S.cols();
        if ((Index) nElectrons > X_L.cols())
            throw std::runtime_error("The basis set has fewer positive energy spinors than electrons");

        MatrixXcd F, C, D = MatrixXcd::Zero(n4c, n4c);
        VectorXd energies;
        Index nNegative = 0;
        bool collapseWarned = false;

        //Diagonalises a Fock matrix in the orthonormal basis and occupies the lowest positive energy spinors
        auto DiagonaliseFock = [&](const MatrixXcd &fock) {
            const MatrixXcd F_Prime = X.adjoint() * fock * X;
            SelfAdjointEigenSolver<MatrixXcd> eig((F_Prime + F_Prime.adjoint()) * 0.5);
            energies = eig.eigenvalues();
            C = X * eig.eigenvectors();

            //The negative energy states lie below -2c^2; everything above -c^2 is electronic
            nNegative = (Index) (energies.array() < -c2).count();
            if (nNegative != expectedNegative && !collapseWarned && console) {
                *console << fmt::format("Warning: {} negative energy solutions where {} were expected (variational "
                                        "collapse?)\n", nNegative, expectedNegative);
                collapseWarned = true;
            }
            if (nNegative + (Index) nElectrons > energies.size())
                throw std::runtime_error("Too few positive energy spinors for the electrons (variational collapse)");
            const auto occupied = C.middleCols(nNegative, (Index) nElectrons);
            D = occupied * occupied.adjoint();
        };

        std::vector<CoulombLevel> levels = {CoulombLevel::LLLL, CoulombLevel::SSLL};
        if (options.includeSSSS)
            levels.push_back(CoulombLevel::SSSS);

        double E = 0.0, E1 = 0.0, E2 = 0.0, lastEnergy = DBL_MAX, rms = 1.0;
        Index iteration = 0;
        bool stopped = false;

        //The SCF with core Hamiltonian h from the current density, through the stages of the two electron
        //interaction (all but the last only roughly converged). Returns whether the last stage converged.
        auto RunSCF = [&](const MatrixXcd &h, const std::vector<CoulombLevel> &stages) {
            bool converged = false;
            for (size_t stage = 0; stage < stages.size(); stage++) {
                const CoulombLevel level = stages[stage];
                const bool last = stage + 1 == stages.size();
                //The early stages only need to be roughly converged (PySCF's dhf.kernel)
                const double energyLimit = last ? options.convergeLimit : (stage == 0 ? 1e-2 : 1e-3);
                const double commutatorLimit = last ? std::sqrt(options.convergeLimit) : 1e-1;
                if (console)
                    *console << fmt::format("Two electron interaction: {}\n", LevelName(level));

                BasicFockDIIS<MatrixXcd> diis(8);
                bool stageConverged = false;
                for (size_t stageIter = 1; stageIter <= options.maxIterations; stageIter++) {
                    if (thread && thread->ShouldStop()) {
                        stopped = true;
                        return false;
                    }
                    iteration++;

                    F = h + TwoElectronPotential(ints, D, level);
                    F = (F + F.adjoint()) * 0.5;

                    lastEnergy = E;
                    E1 = (h * D).trace().real();
                    E2 = 0.5 * ((F - h) * D).trace().real();
                    E = E1 + E2 + Vnn;

                    MatrixXcd error = X.adjoint() * (F * D * S - S * D * F) * X;
                    rms = std::sqrt(error.cwiseAbs2().mean());
                    //The very first iteration is of the zero density (the core Hamiltonian guess)
                    const bool guess = iteration == 1;

                    if (console)
                        *console << fmt::format("   DHF({}): E = {:.12f}      dE = {:.3e}\n", iteration, E, rms);
                    if (!guess) {
                        Progress::Report(Progress::ENERGY_PLOT, "E(DHF)", (double) iteration, E);
                        Progress::Report(Progress::CONVERGENCE_PLOT, "|dE|", (double) iteration,
                                         std::abs(E - lastEnergy));
                    }
                    Progress::Report(Progress::CONVERGENCE_PLOT, "RMS(FDS - SDF)", (double) iteration, rms);

                    if (stageIter > 1 && rms < commutatorLimit && std::abs(E - lastEnergy) < energyLimit) {
                        stageConverged = true;
                        break;
                    }

                    MatrixXcd F_Extrapolated = F;
                    if (!guess) {
                        diis.Add({F}, {error});
                        if (diis.Size() >= 2)
                            F_Extrapolated = diis.Extrapolate()[0];
                    }
                    DiagonaliseFock(F_Extrapolated);
                }
                if (last)
                    converged = stageConverged;
            }
            return converged;
        };

        //Canonical spinors of the (non-extrapolated) Fock matrix of the final density, and the energy and Fock
        //matrix of the density of the returned spinors (as PySCF reports them), so that F, D and E belong together:
        //the correlated methods build their Fock matrix and integrals from C
        auto Finalise = [&](const MatrixXcd &h) {
            DiagonaliseFock(F);
            if (thread && thread->ShouldStop()) {
                stopped = true;
                return;
            }
            F = h + TwoElectronPotential(ints, D, levels.back());
            F = (F + F.adjoint()) * 0.5;
            E1 = (h * D).trace().real();
            E2 = 0.5 * ((F - h) * D).trace().real();
            E = E1 + E2 + Vnn;
        };

        auto PrintSummary = [&](bool converged, const char *name) {
            if (!console)
                return;
            if (converged) {
                *console << fmt::format("---- {} procedure converged! ----\n{} converged after {} iterations.\n",
                                        name, name, iteration);
                const Index homo = nNegative + (Index) nElectrons - 1;
                *console << fmt::format("  E1 (one electron)  = {:.12f}\n  E2 (two electron)  = {:.12f}\n"
                                        "  Vnn                = {:.12f}\n  E({})             = {:.12f} hartrees\n",
                                        E1, E2, Vnn, name, E);
                *console << fmt::format("  HOMO = {:.8f}", energies(homo));
                if (homo + 1 < energies.size())
                    *console << fmt::format("   LUMO = {:.8f}", energies(homo + 1));
                *console << fmt::format("\n  {} negative energy (positronic) solutions below -c^2\n\n\n",
                                        nNegative);
            } else
                *console << fmt::format("!!! {} procedure failed to converge !!!\n\n\n", name);
        };

        if (console)
            *console << "Beginning SCF iterations...\n";
        bool converged;
        {
            SCESS_PROFILE_SCOPE("DHF/SCF iterations");
            converged = RunSCF(ints.H, levels);
            if (stopped)
                return {};
            Finalise(ints.H);
            if (stopped)
                return {};
        }
        PrintSummary(converged, "DHF");

        DHF_QED qed;
        if (options.qed.Any()) {
            qed.included = true;
            qed.options = options.qed;
            qed.E_NoQED = E;
            if (console)
                *console << "---QED corrections---\n";
            QEDOperator op = BuildQEDOperator(basis, options.qed, console);
            if (thread && thread->ShouldStop())
                return {};
            if (options.qed.positiveProjection) {
                //<mu|P V P|nu> = (S C+)(C+^dagger V C+)(S C+)^dagger for the positive energy spinors C+ of the
                //converged Fock matrix (C^dagger S C = 1)
                const MatrixXcd Cp = C.rightCols(C.cols() - nNegative);
                const MatrixXcd SC = S * Cp;
                auto Project = [&](MatrixXcd &V) {
                    V = SC * (Cp.adjoint() * V * Cp).eval() * SC.adjoint();
                    V = (V + V.adjoint()).eval() * 0.5;
                };
                Project(op.VP);
                Project(op.WK);
                Project(op.SE);
            }
            qed.E1_VP = (op.VP * D).trace().real();
            qed.E1_WK = (op.WK * D).trace().real();
            qed.E1_SE = (op.SE * D).trace().real();
            qed.H = op.VP + op.SE;
            if (console) {
                *console << fmt::format("First order QED energies (DHF density):\n"
                                        "  E(VP)              = {:.12f}\n", qed.E1_VP);
                if (options.qed.vacuumPolarisation == QEDVacuumPolarisation::UehlingWichmannKroll)
                    *console << fmt::format("    of which WK      = {:.12f}\n", qed.E1_WK);
                *console << fmt::format("  E(SE)              = {:.12f}\n"
                                        "  E(DHF) + E1(QED)   = {:.12f} hartrees\n\n", qed.E1_SE, E + qed.E1());
            }
            if (options.qed.relax) {
                if (console)
                    *console << "Relaxing the spinors with the QED potentials in the Fock matrix...\n";
                const MatrixXcd h = ints.H + qed.H;
                {
                    SCESS_PROFILE_SCOPE("DHF/QED relaxation");
                    qed.relaxConverged = RunSCF(h, {levels.back()});
                    if (stopped)
                        return {};
                    Finalise(h);
                    if (stopped)
                        return {};
                }
                qed.relaxed = true;
                qed.E_relaxation = E - (qed.E_NoQED + qed.E1());
                PrintSummary(qed.relaxConverged, "DHF+QED");
                if (console)
                    *console << fmt::format("  E(DHF)             = {:.12f}\n  E1(QED)            = {:.12f}\n"
                                            "  E(QED relaxation)  = {:.12f}\n  E(DHF+QED)         = {:.12f} "
                                            "hartrees\n\n\n", qed.E_NoQED, qed.E1(), qed.E_relaxation, E);
            } else
                E += qed.E1();
        }

        VectorXi occupation = VectorXi::Zero(energies.size());
        occupation.segment(nNegative, (Index) nElectrons).setOnes();

        DHF_Wfn wfn;
        wfn.E_DHF = E;
        wfn.E1 = E1;
        wfn.E2 = E2;
        wfn.Vnn = Vnn;
        wfn.converged = converged && (!qed.relaxed || qed.relaxConverged);
        wfn.includeSSSS = options.includeSSSS;
        wfn.F = std::move(F);
        wfn.D = std::move(D);
        wfn.C = std::move(C);
        wfn.energies = std::move(energies);
        wfn.occupation = std::move(occupation);
        wfn.n2c = n2c;
        wfn.nNegative = nNegative;
        wfn.basis = std::move(basis);
        wfn.qed = std::move(qed);
        return wfn;
    }
    //
    //
}
