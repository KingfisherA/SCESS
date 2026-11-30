#include <Quantum/Q_PCH.h>
#include <algorithm>
#include <numeric>
#include <fmt/format.h>
//
#include "MCSCF.h"
#include "MCSCFDetail.h"
#include "Quantum/CI/StringCI.h"
#include "Dahlia/Tools/Threading.h"


//
//
namespace SCESS::MCSCF {
    //
    using namespace Eigen;
    //
    //
    CASStateSet CASStates(const Integrals::MolInts &mints, const CAS_Wfn &wfn, const double Vnn,
                          const std::array<MatrixXd, 3> *dipole, const Excited::ExcitedStateOptions &options,
                          const CASOptions &casOptions, const DH::Thread *thread, std::stringstream *console) {
        const OrbitalPartition &p = wfn.partition;
        const Index nI = p.nInactive, nA = p.nActive;
        const ActiveHamiltonian ham = BuildActiveHamiltonian(mints, wfn.C, p, Vnn, false);
        const CI::SpinOrbitalIntegrals ints{ham.h, ham.aaaa};
        const CI::FCISigma sigma(ints, (uint32_t) nA, (uint32_t) p.nAlphaActive, (uint32_t) p.nBetaActive,
                                 casOptions.spinShift > 0.0 ? casOptions.spinShift : 0.5, p.TargetSpinSquared());
        const double tolerance = std::min(options.residualTolerance, casOptions.ciResidualTolerance);
        const int multiplicity = p.nAlphaActive - p.nBetaActive + 1;

        //Active dipole integrals
        std::array<MatrixXd, 3> muActive;
        if (dipole)
            for (size_t x = 0; x < 3; x++)
                muActive[x] = wfn.C.middleCols(nI, nA).transpose() * (*dipole)[x] * wfn.C.middleCols(nI, nA);

        //The density over the inactive and active orbitals from the active 1-RDM
        auto FullGamma = [&](const MatrixXd &active) {
            MatrixXd gamma = MatrixXd::Zero(nI + nA, nI + nA);
            gamma.topLeftCorner(nI, nI).diagonal().setConstant(2.0);
            gamma.bottomRightCorner(nA, nA) = active;
            return gamma;
        };

        CASStateSet result;
        result.states.method = MethodName(false, p.nActiveElectrons(), (int) nA);
        const CI::StringCIManifold ground = CI::SolveStringCIManifold(sigma, 1, tolerance, thread);
        if ((thread && thread->ShouldStop()) || ground.members.empty())
            return {};
        const VectorXd groundVector = ground.roots.vectors.col(ground.members[0]);
        const double E0 = ground.roots.energies(ground.members[0]);
        result.groundEnergy = E0 + ham.E_core;
        result.states.groundEnergy = result.groundEnergy;
        result.groundGamma = FullGamma(
            CI::ComputeRDMs(sigma.Alpha(), sigma.Beta(), groundVector, groundVector, false).Gamma1());
        if (!options.Requested())
            return result;

        std::optional<CI::StringCIManifold> last;
        const Excited::RootSolve solve = [&](Index nRoots, const MatrixXd *) {
            last = CI::SolveStringCIManifold(sigma, nRoots + 1, tolerance, thread);
            Excited::RootBatch batch;
            const Index found = std::max<Index>(0, (Index) last->members.size() - 1);
            batch.omegas.resize(found);
            batch.vectors.resize(sigma.Size(), found);
            for (Index k = 0; k < found; k++) {
                const Index root = last->members[(size_t) (k + 1)];
                batch.omegas(k) = last->roots.energies(root) - E0;
                batch.vectors.col(k) = last->roots.vectors.col(root);
                batch.converged.push_back(last->roots.residualNorms(root) < 10.0 * tolerance);
            }
            return batch;
        };
        Index estimate = 5;
        if (options.emax_eV) {
            const VectorXd diagonal = sigma.Diagonal();
            estimate = Excited::CountBelow(diagonal.array() - diagonal.minCoeff(),
                                           *options.emax_eV / Excited::HARTREE_TO_EV) + 3;
        }
        const Excited::RootBatch batch = Excited::SolveUpTo(options, sigma.Size() - 1, estimate, solve);

        for (Index k = 0; k < batch.omegas.size(); k++) {
            const VectorXd c = batch.vectors.col(k);
            Excited::ExcitedState state;
            state.multiplicity = multiplicity;
            state.omega = batch.omegas(k);
            state.energy = result.groundEnergy + state.omega;
            state.spinSquared = c.dot(sigma.SpinSquaredProduct(c));
            state.converged = batch.converged[(size_t) k];
            //The largest determinants, described by the occupations of the active orbitals
            std::vector<Index> order((size_t) c.size());
            std::iota(order.begin(), order.end(), Index{0});
            const Index nLeading = std::min<Index>(4, c.size());
            std::partial_sort(order.begin(), order.begin() + nLeading, order.end(),
                              [&](Index a, Index b) { return std::abs(c(a)) > std::abs(c(b)); });
            for (Index j = 0; j < nLeading; j++) {
                const double weight = c(order[(size_t) j]) * c(order[(size_t) j]);
                if (weight < 0.05 && j > 0)
                    break;
                const CI::OrbBitStr alpha = sigma.Alpha().strings[(size_t) (order[(size_t) j] / sigma.NumBetaStrings())];
                const CI::OrbBitStr beta = sigma.Beta().strings[(size_t) (order[(size_t) j] % sigma.NumBetaStrings())];
                std::string occupation;
                for (Index t = 0; t < nA; t++) {
                    const bool a = alpha >> t & 1ULL, b = beta >> t & 1ULL;
                    occupation += a && b ? '2' : a ? 'a' : b ? 'b' : '0';
                }
                state.dominant.push_back({weight, occupation});
            }
            if (options.densities) {
                const CI::StringRDMs rdms = CI::ComputeRDMs(sigma.Alpha(), sigma.Beta(), c, c, false);
                state.gammaMO = FullGamma(rdms.Gamma1());
                if (multiplicity > 1) {
                    MatrixXd spin = MatrixXd::Zero(nI + nA, nI + nA);
                    spin.bottomRightCorner(nA, nA) = rdms.gammaAlpha - rdms.gammaBeta;
                    state.spinGammaMO = std::move(spin);
                }
            }
            if (dipole) {
                //The transition density has only active elements (the inactive ones are <0|k> = 0)
                const MatrixXd transition =
                        CI::ComputeRDMs(sigma.Alpha(), sigma.Beta(), groundVector, c, false).Gamma1();
                Vector3d mu;
                for (int x = 0; x < 3; x++)
                    mu(x) = -transition.cwiseProduct(muActive[(size_t) x]).sum();
                state.transitionDipole = mu;
                state.oscillatorStrength = Excited::OscillatorStrength(state.omega, mu, mu);
            }
            result.states.states.push_back(std::move(state));
        }
        result.states.SortAndLabel();
        if (console)
            *console << fmt::format("{} states on the final orbitals: {} excited states of multiplicity {}\n",
                                    result.states.method, result.states.states.size(), multiplicity);
        return result;
    }
    //
    //
}
