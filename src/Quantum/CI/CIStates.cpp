#include "CIStates.h"
//
#include <algorithm>
#include <cmath>
#include <numeric>
#include <fmt/format.h>
//
#include "StringCI.h"
#include "Dahlia/Tools/Threading.h"


//
//
namespace SCESS::CI {
    //
    using namespace Eigen;
    //
    namespace {
        //The penalty on <S^2> above the target spin of a manifold: triplets are raised by 2 hartrees in the singlet
        //manifold and quintets by 4 in the triplet one
        constexpr double SPIN_SHIFT = 1.0;
        //States within this of the target <S^2> belong to the manifold
        constexpr double SPIN_TOLERANCE = 0.1;

        using Manifold = StringCIManifold;

        Manifold SolveManifold(const FCISigma &sigma, const Index nWanted, const double tolerance,
                               const DH::Thread *thread) {
            return SolveStringCIManifold(sigma, nWanted, tolerance, thread, SPIN_TOLERANCE);
        }

        //The largest determinants of c, described from the closed-shell reference of nOcc orbitals
        std::vector<Excited::Configuration> Dominant(const FCISigma &sigma, const VectorXd &c, const uint32_t nOcc) {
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
                dominant.push_back({weight, DescribeDeterminant(sigma, order[(size_t) k], nOcc, nOcc)});
            }
            return dominant;
        }
    }
    //
    //
    CIStates FullCIStates(const HFWfn &rhf,
                          const Integrals::MolInts &mints,
                          const double Vnn,
                          const std::array<MatrixXd, 3> *dipole,
                          const Excited::ExcitedStateOptions &options,
                          const DH::Thread *thread,
                          std::stringstream *console) {
        if (rhf.isUHF)
            throw std::invalid_argument("The CI methods need a closed-shell RHF reference");
        const SpinOrbitalIntegrals ints = MakeSpinOrbitalIntegrals(rhf, mints);
        const auto nOrbitals = (uint32_t) rhf.C_Alpha.cols();
        const auto nOcc = (uint32_t) std::ranges::count_if(rhf.Occ_Alpha, [](int n) { return n > 0; });
        const double tolerance = std::min(options.residualTolerance, 1e-6);

        std::array<MatrixXd, 3> muMO;
        if (dipole)
            for (size_t x = 0; x < 3; x++)
                muMO[x] = rhf.C_Alpha.transpose() * (*dipole)[x] * rhf.C_Alpha;

        CIStates result;
        result.states.method = "FCI";

        //Singlets (and the ground state) in M_s = 0
        const FCISigma singlets(ints, nOrbitals, nOcc, nOcc, SPIN_SHIFT, 0.0);
        if (console)
            *console << fmt::format("FCI: {} orbitals, {} alpha and {} beta electrons, {} determinants (M_s = 0)\n",
                                    nOrbitals, nOcc, nOcc, singlets.Size());
        const Manifold ground = SolveManifold(singlets, 1, tolerance, thread);
        if ((thread && thread->ShouldStop()) || ground.members.empty())
            return {};
        const VectorXd groundVector = ground.roots.vectors.col(ground.members[0]);
        const double E0 = ground.roots.energies(ground.members[0]);
        result.groundEnergy = E0 + Vnn;
        result.groundSpinSquared = ground.roots.spinSquared(ground.members[0]);
        result.groundDominant = Dominant(singlets, groundVector, nOcc);
        result.converged = ground.roots.converged;
        result.states.groundEnergy = result.groundEnergy;
        if (options.densities)
            result.groundGamma = ComputeRDMs(singlets.Alpha(), singlets.Beta(), groundVector, groundVector, false).
                    Gamma1();

        auto Manifolds = [&](const Excited::Spin spin) {
            if (!options.Requested() || !options.Wants(spin))
                return;
            const bool singlet = spin == Excited::Spin::Singlet;
            if (!singlet && (nOcc == 0 || nOcc + 1 > nOrbitals))
                return;
            //Triplets in M_s = 1 (no singlets there)
            std::optional<FCISigma> tripletSigma;
            if (!singlet)
                tripletSigma.emplace(ints, nOrbitals, nOcc + 1, nOcc - 1, SPIN_SHIFT, 2.0);
            const FCISigma &sigma = singlet ? singlets : *tripletSigma;
            //The singlet manifold's lowest state is the ground state
            const Index skip = singlet ? 1 : 0;
            const Index dimension = sigma.Size() - skip;
            if (dimension <= 0)
                return;

            //Each solve keeps its manifold, so that the states can be made from the last one
            std::optional<Manifold> last;
            const Excited::RootSolve solve = [&](Index nRoots, const MatrixXd *) {
                last = SolveManifold(sigma, nRoots + skip, tolerance, thread);
                Excited::RootBatch batch;
                const Index found = std::max<Index>(0, (Index) last->members.size() - skip);
                batch.omegas.resize(found);
                batch.vectors.resize(sigma.Size(), found);
                for (Index k = 0; k < found; k++) {
                    const Index root = last->members[(size_t) (k + skip)];
                    batch.omegas(k) = last->roots.energies(root) - E0;
                    batch.vectors.col(k) = last->roots.vectors.col(root);
                    batch.converged.push_back(last->roots.residualNorms(root) < 10.0 * tolerance);
                }
                return batch;
            };
            //Diagonal estimate for emax: the determinant energies above the reference's
            Index estimate = 5;
            if (options.emax_eV) {
                const VectorXd diagonal = sigma.Diagonal();
                estimate = Excited::CountBelow(diagonal.array() - diagonal.minCoeff(),
                                               *options.emax_eV / Excited::HARTREE_TO_EV) + 3;
            }
            const Excited::RootBatch batch = Excited::SolveUpTo(options, dimension, estimate, solve);
            if (!last)
                return;

            for (Index k = 0; k < batch.omegas.size(); k++) {
                const VectorXd c = batch.vectors.col(k);
                Excited::ExcitedState state;
                state.multiplicity = singlet ? 1 : 3;
                state.omega = batch.omegas(k);
                state.energy = E0 + state.omega + Vnn;
                state.spinSquared = c.dot(sigma.SpinSquaredProduct(c));
                state.converged = batch.converged[(size_t) k];
                state.dominant = Dominant(sigma, c, nOcc);
                if (options.densities) {
                    const StringRDMs rdms = ComputeRDMs(sigma.Alpha(), sigma.Beta(), c, c, false);
                    state.gammaMO = rdms.Gamma1();
                    if (!singlet)
                        state.spinGammaMO = rdms.gammaAlpha - rdms.gammaBeta;
                }
                if (dipole) {
                    //<0|mu|k> = -sum_pq <p|r|q> <0|E_pq|k> for singlets; none to the triplets
                    Vector3d mu = Vector3d::Zero();
                    if (singlet) {
                        const MatrixXd transition =
                                ComputeRDMs(sigma.Alpha(), sigma.Beta(), groundVector, c, false).Gamma1();
                        for (int x = 0; x < 3; x++)
                            mu(x) = -transition.cwiseProduct(muMO[(size_t) x]).sum();
                    }
                    state.transitionDipole = mu;
                    state.oscillatorStrength = Excited::OscillatorStrength(state.omega, mu, mu);
                }
                result.states.states.push_back(std::move(state));
            }
        };
        Manifolds(Excited::Spin::Singlet);
        if (thread && thread->ShouldStop())
            return {};
        Manifolds(Excited::Spin::Triplet);
        result.states.SortAndLabel();
        return result;
    }
    //
    //
}
