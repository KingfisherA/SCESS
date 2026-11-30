#include "CIStates.h"
//
#include <algorithm>
#include <bit>
#include <cmath>
#include <numeric>
#include <optional>
#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <Eigen/Sparse>
#include <fmt/format.h>
//
#include "Dahlia/Tools/Threading.h"
#include "Quantum/Solvers/Davidson.h"
#include "Tensor/TensorParallel.h"


//
//
namespace SCESS::CI {
    //
    using namespace Eigen;
    //
    namespace {
        //The penalty (S^2 - S(S+1))^2 raises the other spins by at least 4 x this
        constexpr double SPIN_SHIFT = 0.5;
        constexpr double SPIN_TOLERANCE = 0.1;
        //Spaces up to this size are diagonalised in full
        constexpr Index DENSE_LIMIT = 2000;

        //The number of occupied spin orbitals before (p, spin) in the order of the determinants of
        //CalculateHamiltonianElement and the string CI: every alpha orbital, then every beta orbital
        //(|D> = a+_(alpha...) a+_(beta...) |0>, ascending within each spin)
        int Before(const SlaterDet &det, const uint32_t p, const int spin) {
            const OrbBitStr below = p >= 64 ? ~OrbBitStr{0} : (OrbBitStr{1} << p) - 1;
            if (spin == 0)
                return std::popcount(det.GetAlphaOrbitals() & below);
            return std::popcount(det.GetAlphaOrbitals()) + std::popcount(det.GetBetaOrbitals() & below);
        }

        OrbBitStr &String(SlaterDet &det, const int spin) {
            return spin == 0 ? det.GetAlphaOrbitals() : det.GetBetaOrbitals();
        }

        //a_(p spin) det, with its sign; false if it vanishes
        bool Annihilate(SlaterDet &det, const uint32_t p, const int spin, double &sign) {
            if (!(String(det, spin) >> p & 1ULL))
                return false;
            if (Before(det, p, spin) % 2)
                sign = -sign;
            String(det, spin) &= ~(OrbBitStr{1} << p);
            return true;
        }

        //a+_(p spin) det, with its sign; false if it vanishes
        bool Create(SlaterDet &det, const uint32_t p, const int spin, double &sign) {
            if (String(det, spin) >> p & 1ULL)
                return false;
            if (Before(det, p, spin) % 2)
                sign = -sign;
            String(det, spin) |= OrbBitStr{1} << p;
            return true;
        }

        //The determinant as an excitation from the closed-shell reference of the lowest nOcc orbitals
        std::string Describe(const SlaterDet &det, const uint32_t nOcc, const uint32_t nOrbitals) {
            const OrbBitStr reference = nOcc >= 64 ? ~OrbBitStr{0} : (OrbBitStr{1} << nOcc) - 1;
            std::string holes, particles;
            for (uint32_t p = 0; p < nOrbitals; p++)
                for (int spin = 0; spin < 2; spin++) {
                    const bool occupied = (spin == 0 ? det.GetAlphaOrbitals() : det.GetBetaOrbitals()) >> p & 1ULL;
                    const bool inReference = reference >> p & 1ULL;
                    const char label = spin == 0 ? 'a' : 'b';
                    if (inReference && !occupied)
                        holes += fmt::format("{}{} ", p + 1, label);
                    if (!inReference && occupied)
                        particles += fmt::format("{}{} ", p + 1, label);
                }
            if (holes.empty())
                return "reference";
            holes.pop_back();
            particles.pop_back();
            return holes + " -> " + particles;
        }

        std::vector<Excited::Configuration> Dominant(const std::vector<SlaterDet> &determinants, const VectorXd &c,
                                                     const uint32_t nOcc, const uint32_t nOrbitals) {
            std::vector<Index> order((size_t) c.size());
            std::iota(order.begin(), order.end(), Index{0});
            const Index nLeading = std::min<Index>(4, c.size());
            std::partial_sort(order.begin(), order.begin() + nLeading, order.end(),
                              [&](Index a, Index b) { return std::abs(c(a)) > std::abs(c(b)); });
            std::vector<Excited::Configuration> dominant;
            for (Index k = 0; k < nLeading; k++) {
                const double weight = c(order[(size_t) k]) * c(order[(size_t) k]);
                if (weight < 0.05 && k > 0)
                    break;
                dominant.push_back({weight, Describe(determinants[(size_t) order[(size_t) k]], nOcc, nOrbitals)});
            }
            return dominant;
        }

        //Sparse matrix from rows of triplets built in parallel
        SparseMatrix<double> BuildSparse(const Index n,
                                         const std::function<void(Index, std::vector<Triplet<double> > &)> &row) {
            std::vector<std::vector<Triplet<double> > > rows((size_t) n);
            ParallelForDynamic((size_t) n, [&](size_t i, int) { row((Index) i, rows[i]); });
            std::vector<Triplet<double> > triplets;
            for (auto &r: rows) {
                triplets.insert(triplets.end(), r.begin(), r.end());
                std::vector<Triplet<double> >().swap(r);
            }
            SparseMatrix<double> M(n, n);
            M.setFromTriplets(triplets.begin(), triplets.end());
            return M;
        }

        //The lowest roots of one spin: energies <H>, <S^2>, vectors and residual norms
        struct Roots {
            VectorXd energies, spinSquared, residualNorms;
            MatrixXd vectors;
            bool converged = true;
        };
    }
    //
    //
    double SpinSquaredDiagonal(const SlaterDet det, const uint32_t nOrbitals) {
        const OrbBitStr all = nOrbitals >= 64 ? ~OrbBitStr{0} : (OrbBitStr{1} << nOrbitals) - 1;
        const OrbBitStr alpha = det.GetAlphaOrbitals() & all, beta = det.GetBetaOrbitals() & all;
        const double Sz = 0.5 * (std::popcount(alpha) - std::popcount(beta));
        //S^2 = S_- S_+ + S_z^2 + S_z; the diagonal of S_- S_+ counts the orbitals with a beta electron alone
        return Sz * Sz + Sz + std::popcount(beta & ~alpha);
    }
    //
    std::vector<std::pair<SlaterDet, double> > SpinSquaredConnections(const SlaterDet det, const uint32_t nOrbitals) {
        //S_- S_+ = sum_pq a+_(p beta) a_(p alpha) a+_(q alpha) a_(q beta) with p != q
        std::vector<std::pair<SlaterDet, double> > connections;
        const OrbBitStr alpha = det.GetAlphaOrbitals(), beta = det.GetBetaOrbitals();
        for (uint32_t q = 0; q < nOrbitals; q++) {
            if (!(beta >> q & 1ULL) || (alpha >> q & 1ULL))
                continue;
            for (uint32_t p = 0; p < nOrbitals; p++) {
                if (p == q || !(alpha >> p & 1ULL) || (beta >> p & 1ULL))
                    continue;
                SlaterDet J = det;
                double sign = 1.0;
                if (Annihilate(J, q, 1, sign) && Create(J, q, 0, sign) && Annihilate(J, p, 0, sign) &&
                    Create(J, p, 1, sign))
                    connections.emplace_back(J, sign);
            }
        }
        return connections;
    }
    //
    DeterminantRDM1 ComputeDeterminantRDM1(const std::vector<SlaterDet> &determinants, const DeterminantIndex &index,
                                           const VectorXd &bra, const VectorXd &ket, const uint32_t nOrbitals) {
        const auto n = (Index) nOrbitals;
        const int nThreads = NumComputeThreads();
        std::vector<MatrixXd> alpha((size_t) nThreads, MatrixXd::Zero(n, n)), beta = alpha;
        ParallelForDynamic(determinants.size(), [&](size_t I, int thread) {
            const double c = ket((Index) I);
            if (c == 0.0)
                return;
            for (int spin = 0; spin < 2; spin++) {
                MatrixXd &gamma = spin == 0 ? alpha[(size_t) thread] : beta[(size_t) thread];
                for (uint32_t q = 0; q < nOrbitals; q++) {
                    SlaterDet annihilated = determinants[I];
                    double signQ = 1.0;
                    if (!Annihilate(annihilated, q, spin, signQ))
                        continue;
                    for (uint32_t p = 0; p < nOrbitals; p++) {
                        SlaterDet J = annihilated;
                        double sign = signQ;
                        if (!Create(J, p, spin, sign))
                            continue;
                        const uint32_t j = index.Find(J);
                        if (j != index.Size())
                            gamma(p, q) += bra(j) * sign * c;
                    }
                }
            }
        });
        DeterminantRDM1 rdm{MatrixXd::Zero(n, n), MatrixXd::Zero(n, n)};
        for (int t = 0; t < nThreads; t++) {
            rdm.alpha += alpha[(size_t) t];
            rdm.beta += beta[(size_t) t];
        }
        return rdm;
    }
    //
    CIStates TruncatedCIStates(const HFWfn &rhf,
                               const Integrals::MolInts &mints,
                               const double Vnn,
                               const int excitationLevel,
                               const std::array<MatrixXd, 3> *dipole,
                               const Excited::ExcitedStateOptions &options,
                               const DH::Thread *thread,
                               std::stringstream *console) {
        if (rhf.isUHF)
            throw std::invalid_argument("The CI methods need a closed-shell RHF reference");
        const SpinOrbitalIntegrals ints = MakeSpinOrbitalIntegrals(rhf, mints);
        const auto nOrbitals = (uint32_t) rhf.C_Alpha.cols();
        const auto nOcc = (uint32_t) std::ranges::count_if(rhf.Occ_Alpha, [](int n) { return n > 0; });
        if (nOrbitals > 64)
            throw std::invalid_argument("Truncated CI is limited to 64 orbitals");
        const double tolerance = std::min(options.residualTolerance, 1e-6);

        const std::vector<SlaterDet> determinants = EnumerateDet(2 * nOrbitals, nOcc, nOcc,
                                                                 (uint32_t) excitationLevel);
        const DeterminantIndex index(determinants);
        const auto nDet = (Index) determinants.size();
        if (console)
            *console << fmt::format("CI to excitation level {}: {} orbitals, {} M_s = 0 determinants\n",
                                    excitationLevel, nOrbitals, nDet);

        //The Hamiltonian (electronic) and S^2 over the determinants
        const SparseMatrix<double> H = BuildSparse(nDet, [&](Index i, std::vector<Triplet<double> > &row) {
            const SlaterDet &I = determinants[(size_t) i];
            row.emplace_back(i, i, CalculateHamiltonianElement(I, I, nOrbitals, nOrbitals, ints));
            for (const SlaterDet J: ConnectedDeterminants(I, nOrbitals)) {
                const uint32_t j = index.Find(J);
                if (j != index.Size())
                    row.emplace_back(i, (Index) j, CalculateHamiltonianElement(I, J, nOrbitals, nOrbitals, ints));
            }
        });
        if (thread && thread->ShouldStop())
            return {};
        const SparseMatrix<double> S2 = BuildSparse(nDet, [&](Index i, std::vector<Triplet<double> > &row) {
            const SlaterDet &I = determinants[(size_t) i];
            row.emplace_back(i, i, SpinSquaredDiagonal(I, nOrbitals));
            for (const auto &[J, value]: SpinSquaredConnections(I, nOrbitals)) {
                const uint32_t j = index.Find(J);
                if (j != index.Size())
                    row.emplace_back((Index) j, i, value);
            }
        });

        std::array<MatrixXd, 3> muMO;
        if (dipole)
            for (size_t x = 0; x < 3; x++)
                muMO[x] = rhf.C_Alpha.transpose() * (*dipole)[x] * rhf.C_Alpha;

        //The lowest nWanted roots of H + shift (S^2 - target)^2 with <S^2> = target
        auto SolveSpin = [&](const double target, const Index nWanted) {
            SparseMatrix<double> identity(nDet, nDet);
            identity.setIdentity();
            const SparseMatrix<double> shifted = S2 - target * identity;
            const SparseMatrix<double> M = H + SPIN_SHIFT * SparseMatrix<double>(shifted * shifted);
            const VectorXd diagonal = M.diagonal();

            Index request = std::min<Index>(nDet, nWanted + 2);
            std::optional<SelfAdjointEigenSolver<MatrixXd> > dense;
            if (nDet <= DENSE_LIMIT)
                dense.emplace(MatrixXd(M));
            Roots roots;
            std::vector<Index> members;
            while (true) {
                MatrixXd vectors;
                VectorXd residuals;
                if (dense) {
                    vectors = dense->eigenvectors().leftCols(request);
                    residuals = VectorXd::Zero(request);
                } else {
                    const Index nGuess = std::min<Index>(nDet, request + 4);
                    std::vector<Index> order((size_t) nDet);
                    std::iota(order.begin(), order.end(), Index{0});
                    std::partial_sort(order.begin(), order.begin() + nGuess, order.end(),
                                      [&](Index a, Index b) { return diagonal(a) < diagonal(b); });
                    MatrixXd guess = MatrixXd::Zero(nDet, nGuess);
                    for (Index k = 0; k < nGuess; k++)
                        guess(order[(size_t) k], k) = 1.0;
                    Solvers::DavidsonOptions davidson;
                    davidson.residualTolerance = tolerance;
                    davidson.maxIterations = 1000;
                    const Solvers::DavidsonResult result = Solvers::SymmetricDavidson(
                        [&M](const MatrixXd &x) { return MatrixXd(M * x); }, diagonal, guess, request, davidson,
                        thread);
                    vectors = result.eigenvectors;
                    residuals = result.residualNorms;
                    roots.converged = result.converged;
                }
                roots.vectors = vectors;
                roots.residualNorms = residuals;
                roots.energies.resize(vectors.cols());
                roots.spinSquared.resize(vectors.cols());
                members.clear();
                for (Index k = 0; k < vectors.cols(); k++) {
                    roots.vectors.col(k).normalize();
                    const VectorXd c = roots.vectors.col(k);
                    roots.energies(k) = c.dot(H * c);
                    roots.spinSquared(k) = c.dot(S2 * c);
                    if (std::abs(roots.spinSquared(k) - target) < SPIN_TOLERANCE)
                        members.push_back(k);
                }
                if ((Index) members.size() >= nWanted || request >= nDet || (thread && thread->ShouldStop()))
                    break;
                request = std::min<Index>(nDet, 2 * request);
            }
            std::ranges::stable_sort(members, [&](Index a, Index b) {
                return roots.energies(a) < roots.energies(b);
            });
            if ((Index) members.size() > nWanted)
                members.resize((size_t) nWanted);
            //Keep only the members, in order
            Roots kept;
            kept.converged = roots.converged;
            const auto m = (Index) members.size();
            kept.energies.resize(m);
            kept.spinSquared.resize(m);
            kept.residualNorms.resize(m);
            kept.vectors.resize(nDet, m);
            for (Index k = 0; k < m; k++) {
                kept.energies(k) = roots.energies(members[(size_t) k]);
                kept.spinSquared(k) = roots.spinSquared(members[(size_t) k]);
                kept.residualNorms(k) = roots.residualNorms(members[(size_t) k]);
                kept.vectors.col(k) = roots.vectors.col(members[(size_t) k]);
            }
            return kept;
        };

        CIStates result;
        result.states.method = excitationLevel == 2 ? "CISD" : fmt::format("CI (level {})", excitationLevel);
        const Roots ground = SolveSpin(0.0, 1);
        if ((thread && thread->ShouldStop()) || ground.energies.size() == 0)
            return {};
        const VectorXd groundVector = ground.vectors.col(0);
        const double E0 = ground.energies(0);
        result.groundEnergy = E0 + Vnn;
        result.groundSpinSquared = ground.spinSquared(0);
        result.groundDominant = Dominant(determinants, groundVector, nOcc, nOrbitals);
        result.converged = ground.converged;
        result.states.groundEnergy = result.groundEnergy;
        if (options.densities)
            result.groundGamma = ComputeDeterminantRDM1(determinants, index, groundVector, groundVector, nOrbitals)
                    .Total();

        for (const Excited::Spin spin: {Excited::Spin::Singlet, Excited::Spin::Triplet}) {
            if (!options.Requested() || !options.Wants(spin))
                continue;
            const bool singlet = spin == Excited::Spin::Singlet;
            const double target = singlet ? 0.0 : 2.0;
            const Index skip = singlet ? 1 : 0;
            std::optional<Roots> last;
            const Excited::RootSolve solve = [&](Index nRoots, const MatrixXd *) {
                last = SolveSpin(target, nRoots + skip);
                Excited::RootBatch batch;
                const Index found = std::max<Index>(0, last->energies.size() - skip);
                batch.omegas = last->energies.segment(skip, found).array() - E0;
                batch.vectors = last->vectors.middleCols(skip, found);
                for (Index k = 0; k < found; k++)
                    batch.converged.push_back(last->residualNorms(skip + k) < 10.0 * tolerance);
                return batch;
            };
            Index estimate = 5;
            if (options.emax_eV) {
                VectorXd diagonal = H.diagonal();
                estimate = Excited::CountBelow(diagonal.array() - diagonal.minCoeff(),
                                               *options.emax_eV / Excited::HARTREE_TO_EV) + 3;
            }
            const Excited::RootBatch batch = Excited::SolveUpTo(options, nDet - skip, estimate, solve);

            for (Index k = 0; k < batch.omegas.size(); k++) {
                const VectorXd c = batch.vectors.col(k);
                Excited::ExcitedState state;
                state.multiplicity = singlet ? 1 : 3;
                state.omega = batch.omegas(k);
                state.energy = E0 + state.omega + Vnn;
                state.spinSquared = c.dot(S2 * c);
                state.converged = batch.converged[(size_t) k];
                state.dominant = Dominant(determinants, c, nOcc, nOrbitals);
                if (options.densities)
                    state.gammaMO = ComputeDeterminantRDM1(determinants, index, c, c, nOrbitals).Total();
                if (dipole) {
                    Vector3d mu = Vector3d::Zero();
                    if (singlet) {
                        const MatrixXd transition =
                                ComputeDeterminantRDM1(determinants, index, groundVector, c, nOrbitals).Total();
                        for (int x = 0; x < 3; x++)
                            mu(x) = -transition.cwiseProduct(muMO[(size_t) x]).sum();
                    }
                    state.transitionDipole = mu;
                    state.oscillatorStrength = Excited::OscillatorStrength(state.omega, mu, mu);
                }
                result.states.states.push_back(std::move(state));
            }
            if (thread && thread->ShouldStop())
                return {};
        }
        result.states.SortAndLabel();
        return result;
    }
    //
    //
}
