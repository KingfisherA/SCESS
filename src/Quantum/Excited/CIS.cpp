#include "CIS.h"
//
#include <algorithm>
#include <cmath>
#include <numeric>
#include <optional>
#include <vector>
#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <fmt/format.h>
//
#include "Dahlia/Tools/Threading.h"
#include "Quantum/HF/HF.h"
#include "Quantum/Integrals/IntegralTransforms.h"
#include "Quantum/Integrals/Integrals.h"
#include "Quantum/Solvers/Davidson.h"
#include "Tensor/TensorEinsum.h"


//
//
namespace SCESS::Excited {
    //
    using namespace Eigen;
    //
    namespace {
        using Tensor2 = Tensor<double, 2>;
        using Tensor3 = Tensor<double, 3>;
        using Tensor4 = Tensor<double, 4>;

        enum {
            //Occupied orbitals
            I, J,
            //Virtual orbitals
            A, B,
            //The vectors of a block
            K
        };

        //Spaces up to this size are diagonalised in full
        constexpr Index DENSE_CIS_LIMIT = 1500;

        //Unit vectors on the lowest elements of the diagonal, after the columns of warm (if any)
        MatrixXd Guess(const VectorXd &diagonal, const Index nGuess, const MatrixXd *warm) {
            const Index n = diagonal.size();
            const Index nWarm = warm ? std::min(warm->cols(), nGuess) : 0;
            MatrixXd guess = MatrixXd::Zero(n, nGuess);
            if (nWarm > 0)
                guess.leftCols(nWarm) = warm->leftCols(nWarm);
            std::vector<Index> order((size_t) n);
            std::iota(order.begin(), order.end(), Index{0});
            std::ranges::stable_sort(order, [&](Index a, Index b) { return diagonal(a) < diagonal(b); });
            for (Index k = nWarm, next = 0; k < nGuess && next < n; next++) {
                //Skip directions the warm start already has
                if (nWarm > 0 && warm->leftCols(nWarm).row(order[(size_t) next]).cwiseAbs().maxCoeff() > 0.5)
                    continue;
                guess(order[(size_t) next], k++) = 1.0;
            }
            return guess;
        }

        //The largest contributions r_ia^2 to a state
        std::vector<Configuration> Dominant(const VectorXd &r, const Index nOcc, const Index nVirt) {
            std::vector<Index> order((size_t) r.size());
            std::iota(order.begin(), order.end(), Index{0});
            std::ranges::sort(order, [&](Index a, Index b) { return std::abs(r(a)) > std::abs(r(b)); });
            std::vector<Configuration> dominant;
            for (const Index ia: order) {
                const double weight = r(ia) * r(ia);
                if (dominant.size() >= 4 || (weight < 0.1 && !dominant.empty()))
                    break;
                const Index i = ia % nOcc, a = ia / nOcc;
                dominant.push_back({weight, fmt::format("{} -> {}", DescribeOrbital(i, nOcc),
                                                        DescribeOrbital(nOcc + a, nOcc))});
            }
            (void) nVirt;
            return dominant;
        }
    }
    //
    //
    CIS_Integrals MakeCISIntegrals(const Tensor4 &aoERI, const MatrixXd &C, const VectorXd &orbitalEnergies,
                                   const Index nOcc) {
        CIS_Integrals ints;
        ints.nOcc = nOcc;
        ints.nVirt = C.cols() - nOcc;
        const MatrixXd Co = C.leftCols(nOcc), Cv = C.rightCols(ints.nVirt);
        ints.ovov = Integrals::Transforms::TransformTEI(aoERI, Co, Cv, Co, Cv);
        ints.oovv = Integrals::Transforms::TransformTEI(aoERI, Co, Co, Cv, Cv);
        ints.eia.resize(nOcc, ints.nVirt);
        for (Index a = 0; a < ints.nVirt; a++)
            for (Index i = 0; i < nOcc; i++)
                ints.eia(i, a) = orbitalEnergies(nOcc + a) - orbitalEnergies(i);
        return ints;
    }
    //
    MatrixXd CISSigma(const CIS_Integrals &ints, const bool singlet, const MatrixXd &R) {
        const Index o = ints.nOcc, v = ints.nVirt, nVectors = R.cols();
        const Tensor3 r = TensorMap<const Tensor3>(R.data(), o, v, nVectors);

        //- (ij|ab) r_jb, and + 2 (ia|jb) r_jb for singlets
        Tensor3 sigma = -Einsum<Indices<I, J, A, B>, Indices<J, B, K>, Indices<I, A, K> >(ints.oovv, r);
        if (singlet)
            sigma += 2.0 * Einsum<Indices<I, A, J, B>, Indices<J, B, K>, Indices<I, A, K> >(ints.ovov, r);
        //(e_a - e_i) r_ia
        for (Index k = 0; k < nVectors; k++)
            for (Index a = 0; a < v; a++)
                for (Index i = 0; i < o; i++)
                    sigma(i, a, k) += ints.eia(i, a) * r(i, a, k);

        return Map<const MatrixXd>(sigma.data(), o * v, nVectors);
    }
    //
    VectorXd CISDiagonal(const CIS_Integrals &ints, const bool singlet) {
        const Index o = ints.nOcc, v = ints.nVirt;
        VectorXd diagonal(o * v);
        for (Index a = 0; a < v; a++)
            for (Index i = 0; i < o; i++)
                diagonal(i + o * a) = ints.eia(i, a) - ints.oovv(i, i, a, a) +
                                      (singlet ? 2.0 * ints.ovov(i, a, i, a) : 0.0);
        return diagonal;
    }
    //
    MatrixXd CISDensityChange(const VectorXd &r, const Index nOcc, const Index nVirt) {
        const Map<const MatrixXd> R(r.data(), nOcc, nVirt);
        MatrixXd delta = MatrixXd::Zero(nOcc + nVirt, nOcc + nVirt);
        delta.topLeftCorner(nOcc, nOcc) = -R * R.transpose();
        delta.bottomRightCorner(nVirt, nVirt) = R.transpose() * R;
        return delta;
    }
    //
    ExcitedStateSet CIS(const HF::HF_Wfn &rhf,
                        const Integrals::MolInts &mints,
                        const std::array<MatrixXd, 3> *dipole,
                        const ExcitedStateOptions &optionsIn,
                        const DH::Thread *thread,
                        std::stringstream *console) {
        if (rhf.isUHF)
            throw std::invalid_argument("CIS needs a closed-shell RHF reference");
        ExcitedStateOptions options = optionsIn;
        if (!options.Requested())
            options.nRoots = 5;

        const Index nOcc = (Index) std::ranges::count_if(rhf.Occ_Alpha, [](int n) { return n > 0; });
        const Index nMO = rhf.C_Alpha.cols();
        const CIS_Integrals ints = MakeCISIntegrals(mints.eri, rhf.C_Alpha, rhf.Ep_Alpha, nOcc);
        const Index dimension = ints.Dimension();

        //Occupied-virtual blocks of the MO dipole integrals
        std::array<MatrixXd, 3> muOV;
        if (dipole)
            for (size_t x = 0; x < 3; x++)
                muOV[x] = rhf.C_Alpha.leftCols(nOcc).transpose() * (*dipole)[x] * rhf.C_Alpha.rightCols(ints.nVirt);

        if (console)
            *console << fmt::format("CIS: {} occupied and {} virtual orbitals, {} spin-adapted singles\n", nOcc,
                                    ints.nVirt, dimension);

        ExcitedStateSet set;
        set.method = "CIS";
        set.groundEnergy = rhf.E_HF;
        for (const Spin spin: {Spin::Singlet, Spin::Triplet}) {
            if (!options.Wants(spin) || dimension == 0)
                continue;
            if (thread && thread->ShouldStop())
                return {};
            const bool singlet = spin == Spin::Singlet;
            const VectorXd diagonal = CISDiagonal(ints, singlet);

            //Every root of a small space at once
            std::optional<SelfAdjointEigenSolver<MatrixXd> > dense;
            if (dimension <= DENSE_CIS_LIMIT) {
                const MatrixXd A = CISSigma(ints, singlet, MatrixXd::Identity(dimension, dimension));
                dense.emplace(0.5 * (A + A.transpose()));
            }

            const RootSolve solve = [&](Index nRoots, const MatrixXd *warm) {
                RootBatch batch;
                if (dense) {
                    batch.omegas = dense->eigenvalues().head(nRoots);
                    batch.vectors = dense->eigenvectors().leftCols(nRoots);
                    batch.converged.assign((size_t) nRoots, true);
                    return batch;
                }
                const Index nGuess = std::min(dimension, std::max(nRoots + 4, (Index) (1.5 * (double) nRoots)));
                Solvers::DavidsonOptions davidson;
                davidson.residualTolerance = options.residualTolerance;
                davidson.progressLabel = singlet ? "omega(CIS singlets)" : "omega(CIS triplets)";
                davidson.residualLabel = "|r| (CIS)";
                const Solvers::DavidsonResult result = Solvers::SymmetricDavidson(
                    [&](const MatrixXd &x) { return CISSigma(ints, singlet, x); }, diagonal,
                    Guess(diagonal, nGuess, warm), nRoots, davidson, thread);
                batch.omegas = result.eigenvalues;
                batch.vectors = result.eigenvectors;
                for (Index k = 0; k < result.eigenvalues.size(); k++)
                    batch.converged.push_back(result.residualNorms(k) < options.residualTolerance);
                return batch;
            };
            const RootBatch roots = SolveUpTo(options, dimension, CountBelow(diagonal, options.emax_eV
                                                  ? *options.emax_eV / HARTREE_TO_EV
                                                  : 0.0) + 3, solve);

            for (Index k = 0; k < roots.omegas.size(); k++) {
                const VectorXd r = roots.vectors.col(k).normalized();
                ExcitedState state;
                state.multiplicity = singlet ? 1 : 3;
                state.omega = roots.omegas(k);
                state.energy = rhf.E_HF + state.omega;
                state.spinSquared = singlet ? 0.0 : 2.0;
                state.converged = roots.converged[(size_t) k];
                state.dominant = Dominant(r, nOcc, ints.nVirt);
                if (dipole) {
                    //<0|mu|k> = -sqrt(2) sum_ia r_ia <i|r|a> for singlets (the electron charge is -1); triplets
                    //have no transition dipole from the singlet ground state
                    Vector3d mu = Vector3d::Zero();
                    if (singlet) {
                        const Map<const MatrixXd> R(r.data(), nOcc, ints.nVirt);
                        for (int x = 0; x < 3; x++)
                            mu(x) = -std::sqrt(2.0) * R.cwiseProduct(muOV[(size_t) x]).sum();
                    }
                    state.transitionDipole = mu;
                    state.oscillatorStrength = OscillatorStrength(state.omega, mu, mu);
                }
                if (options.densities) {
                    MatrixXd gamma = MatrixXd::Zero(nMO, nMO);
                    gamma.topLeftCorner(nOcc, nOcc).diagonal().setConstant(2.0);
                    gamma += CISDensityChange(r, nOcc, ints.nVirt);
                    state.gammaMO = std::move(gamma);
                }
                set.states.push_back(std::move(state));
            }
        }
        set.SortAndLabel();
        return set;
    }
    //
    //
}
