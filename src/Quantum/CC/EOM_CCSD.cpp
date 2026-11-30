#include <Quantum/Q_PCH.h>
//
#include "EOM_CCSD.h"
//
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <numeric>
#include <fmt/format.h>
//
#include "Dahlia/Tools/Threading.h"
#include "Quantum/CC/AmplitudeDIIS.h"
#include "Quantum/HF/HF.h"
#include "Quantum/Integrals/Integrals.h"
#include "Quantum/Solvers/Davidson.h"
#include "Tensor/TensorEinsum.h"


//
//
namespace SCESS::CC::EOM {
    //
    using namespace Eigen;
    using Generic::Label;
    using Generic::Labels;
    using Generic::Space;
    using Generic::Term;
    //
    namespace {
        using Tensor2 = Tensor<double, 2>;
        using Tensor4 = Tensor<double, 4>;

        struct Operand {
            const DynamicTensor *tensor;
            const Labels *labels;
        };

        //The contraction of a network in which every label is on at most two operands (summed when it is on two),
        //permuted to the output labels. The operands are contracted pairwise in the order with the fewest operations.
        DynamicTensor ContractNetwork(const std::vector<Operand> &ops, const Labels &output, const Term &term,
                                      const Index o, const Index v) {
            const auto dim = [&](Label l) { return term.labelSpace[l] == Space::Occupied ? (double) o : (double) v; };
            const size_t n = ops.size();
            if (n == 1)
                return Generic::Permute(*ops[0].tensor, Generic::PermutationBetween(*ops[0].labels, output));

            auto Merge = [](const Labels &a, const Labels &b) {
                Labels next;
                for (Label l: a)
                    if (std::find(b.begin(), b.end(), l) == b.end())
                        next.push_back(l);
                for (Label l: b)
                    if (std::find(a.begin(), a.end(), l) == a.end())
                        next.push_back(l);
                return next;
            };
            std::vector<size_t> order(n), best;
            std::iota(order.begin(), order.end(), 0);
            double bestCost = DBL_MAX;
            do {
                Labels current = *ops[order[0]].labels;
                double cost = 0.0;
                for (size_t step = 1; step < n; step++) {
                    const Labels &next = *ops[order[step]].labels;
                    double flops = 1.0;
                    for (Label l: current)
                        flops *= dim(l);
                    for (Label l: next)
                        if (std::find(current.begin(), current.end(), l) == current.end())
                            flops *= dim(l);
                    cost += flops;
                    current = Merge(current, next);
                }
                if (cost < bestCost) {
                    bestCost = cost;
                    best = order;
                }
            } while (std::next_permutation(order.begin(), order.end()));

            DynamicTensor current;
            Labels labels;
            for (size_t step = 1; step < n; step++) {
                const Operand &next = ops[best[step]];
                Labels outLabels;
                current = step == 1
                              ? Generic::Contract(*ops[best[0]].tensor, *ops[best[0]].labels, *next.tensor,
                                                  *next.labels, outLabels)
                              : Generic::Contract(current, labels, *next.tensor, *next.labels, outLabels);
                labels = std::move(outLabels);
            }
            return Generic::Permute(current, Generic::PermutationBetween(labels, output));
        }

        //The antisymmetrised sum of the terms of the projection of rank m over the amplitudes t; with a replacement,
        //each term is evaluated once for every vertex with that vertex's amplitudes replaced (the Jacobian product)
        DynamicTensor EvaluateProjection(const CCSDSystem &cc, const int m, const Amplitudes &t,
                                         const Amplitudes *replacement) {
            DynamicTensor acc = Generic::Detail::AmplitudeTensor(cc.o, cc.v, m);
            for (const Term &term: cc.terms[(size_t) (m - 1)]) {
                const size_t r = term.vertices.size();
                const size_t passes = replacement ? r : 1;
                for (size_t pass = 0; pass < passes; pass++) {
                    std::vector<Operand> ops;
                    ops.push_back({&cc.blocks[(size_t) term.h.Id()], &term.hLabels});
                    for (size_t j = 0; j < r; j++) {
                        const int rank = term.vertices[j].rank;
                        const Amplitudes &source = replacement && j == pass ? *replacement : t;
                        ops.push_back({&source[(size_t) (rank - 1)], &term.vertexLabels[j]});
                    }
                    const DynamicTensor X = ContractNetwork(ops, term.external, term, cc.o, cc.v);
                    acc.Vector() += term.coefficient * X.Vector();
                }
            }
            return Generic::Antisymmetrise(acc, m);
        }

        double Factorial(int k) {
            double f = 1.0;
            for (int i = 2; i <= k; i++)
                f *= i;
            return f;
        }

        VectorXd Flatten(const Amplitudes &x) {
            VectorXd flat(x[0].Size() + x[1].Size());
            flat.head(x[0].Size()) = x[0].Vector();
            flat.tail(x[1].Size()) = x[1].Vector();
            return flat;
        }

        Amplitudes Unflatten(const CCSDSystem &cc, const VectorXd &flat) {
            Amplitudes x = {Generic::Detail::AmplitudeTensor(cc.o, cc.v, 1),
                            Generic::Detail::AmplitudeTensor(cc.o, cc.v, 2)};
            x[0].Vector() = flat.head(x[0].Size());
            x[1].Vector() = flat.tail(x[1].Size());
            return x;
        }

        Amplitudes Zero(const CCSDSystem &cc) {
            Amplitudes x = {Generic::Detail::AmplitudeTensor(cc.o, cc.v, 1),
                            Generic::Detail::AmplitudeTensor(cc.o, cc.v, 2)};
            x[0].SetZero();
            x[1].SetZero();
            return x;
        }

        //Orbital energy differences e_a - e_i and e_a + e_b - e_i - e_j, flattened
        VectorXd Denominators(const CCSDSystem &cc) {
            const Index o = cc.o, v = cc.v;
            const VectorXd &e = cc.system.energies;
            Amplitudes d = Zero(cc);
            for (Index a = 0; a < v; a++)
                for (Index i = 0; i < o; i++) {
                    const Index ia[2] = {i, a};
                    d[0](ia) = e(o + a) - e(i);
                }
            for (Index b = 0; b < v; b++)
                for (Index a = 0; a < v; a++)
                    for (Index j = 0; j < o; j++)
                        for (Index i = 0; i < o; i++) {
                            const Index ijab[4] = {i, j, a, b};
                            d[1](ijab) = e(o + a) + e(o + b) - e(i) - e(j);
                        }
            return Flatten(d);
        }

        double Dot(const Amplitudes &a, const Amplitudes &b) {
            return a[0].Vector().dot(b[0].Vector()) + a[1].Vector().dot(b[1].Vector());
        }

        Tensor2 AsTensor2(const DynamicTensor &x) {
            return TensorMap<const Tensor2>(x.Data(), x.Dimension(0), x.Dimension(1));
        }

        Tensor4 AsTensor4(const DynamicTensor &x) {
            return TensorMap<const Tensor4>(x.Data(), x.Dimension(0), x.Dimension(1), x.Dimension(2),
                                            x.Dimension(3));
        }

        enum { I, J, K, M, N, A, B, C, E, F };
    }
    //
    //
    CCSDSystem PrepareCCSD(const HF::HF_Wfn &rhf, const Integrals::MolInts &mints, const DH::Thread *thread,
                           std::stringstream *console) {
        if (rhf.isUHF)
            throw std::invalid_argument("EOM-CCSD needs a closed-shell RHF reference");
        CCSDSystem cc;
        cc.system = Generic::MakeSpinOrbitalSystem(rhf, mints);
        cc.o = cc.system.nOcc;
        cc.v = cc.system.nVirt;
        const Generic::GenericCC_Wfn wfn = Generic::SolveCC(cc.system, 2, false, thread, console);
        cc.t = wfn.amplitudes;
        cc.E_CC = wfn.E_CC;
        cc.converged = wfn.converged;
        cc.blocks = Generic::Detail::MakeBlocks(cc.system.fock, cc.system.g, cc.o, cc.v);
        for (int m = 1; m <= 2; m++) {
            Generic::GenerationOptions options;
            options.projection = m;
            options.clusterRanks = {1, 2};
            cc.terms[(size_t) (m - 1)] = Generic::GenerateTerms(options);
        }
        return cc;
    }
    //
    Amplitudes Residual(const CCSDSystem &cc, const Amplitudes &t) {
        return {EvaluateProjection(cc, 1, t, nullptr), EvaluateProjection(cc, 2, t, nullptr)};
    }
    //
    Amplitudes RightProduct(const CCSDSystem &cc, const Amplitudes &r) {
        return {EvaluateProjection(cc, 1, cc.t, &r), EvaluateProjection(cc, 2, cc.t, &r)};
    }
    //
    Amplitudes LeftProduct(const CCSDSystem &cc, const Amplitudes &l) {
        Amplitudes gradient = Zero(cc);
        for (int m = 1; m <= 2; m++) {
            //l . A X = (A l) . X, with A the (unnormalised) antisymmetriser of the projection
            const DynamicTensor lA = Generic::Antisymmetrise(l[(size_t) (m - 1)], m);
            for (const Term &term: cc.terms[(size_t) (m - 1)])
                for (size_t j = 0; j < term.vertices.size(); j++) {
                    std::vector<Operand> ops;
                    ops.push_back({&lA, &term.external});
                    ops.push_back({&cc.blocks[(size_t) term.h.Id()], &term.hLabels});
                    for (size_t k = 0; k < term.vertices.size(); k++)
                        if (k != j)
                            ops.push_back({&cc.t[(size_t) (term.vertices[k].rank - 1)], &term.vertexLabels[k]});
                    const DynamicTensor X = ContractNetwork(ops, term.vertexLabels[j], term, cc.o, cc.v);
                    gradient[(size_t) (term.vertices[j].rank - 1)].Vector() += term.coefficient * X.Vector();
                }
        }
        //The orthogonal projection onto the antisymmetric tensors
        for (int k = 1; k <= 2; k++) {
            DynamicTensor projected = Generic::Antisymmetrise(gradient[(size_t) (k - 1)], k);
            projected.Vector() /= Factorial(k) * Factorial(k);
            gradient[(size_t) (k - 1)] = std::move(projected);
        }
        return gradient;
    }
    //
    Amplitudes EnergyGradient(const CCSDSystem &cc) {
        //E = f_ia t_ia + 1/4 <ij||ab> t_ijab + 1/2 <ij||ab> t_ia t_jb
        const Index o = cc.o, v = cc.v;
        Amplitudes eta = Zero(cc);
        const DynamicTensor &t1 = cc.t[0];
        for (Index b = 0; b < v; b++)
            for (Index a = 0; a < v; a++)
                for (Index j = 0; j < o; j++)
                    for (Index i = 0; i < o; i++) {
                        const double g = cc.system.g(i, j, o + a, o + b);
                        const Index ijab[4] = {i, j, a, b}, ia[2] = {i, a}, jb[2] = {j, b};
                        eta[1](ijab) = 0.25 * g;
                        eta[0](ia) += g * t1(jb);
                    }
        for (Index a = 0; a < v; a++)
            for (Index i = 0; i < o; i++) {
                const Index ia[2] = {i, a};
                eta[0](ia) += cc.system.fock(i, o + a);
            }
        return eta;
    }
    //
    void Project(Amplitudes &x, const int flip) {
        DynamicTensor &x1 = x[0], &x2 = x[1];
        const Index o = x1.Dimension(0), v = x1.Dimension(1);
        //Singles: M_s = 0 and the spin flip
        DynamicTensor y1 = x1;
        for (Index a = 0; a < v; a++)
            for (Index i = 0; i < o; i++) {
                const Index ia[2] = {i, a}, flipped[2] = {i ^ 1, a ^ 1};
                if (i % 2 != a % 2)
                    y1(ia) = 0.0;
                else if (flip != 0)
                    y1(ia) = 0.5 * (x1(ia) + flip * x1(flipped));
            }
        //Doubles: M_s = 0, antisymmetric, and the spin flip
        DynamicTensor y2 = x2;
        for (Index b = 0; b < v; b++)
            for (Index a = 0; a < v; a++)
                for (Index j = 0; j < o; j++)
                    for (Index i = 0; i < o; i++) {
                        const Index ijab[4] = {i, j, a, b};
                        if (i % 2 + j % 2 != a % 2 + b % 2) {
                            y2(ijab) = 0.0;
                            continue;
                        }
                        auto Anti = [&](Index p, Index q, Index r, Index s) {
                            const Index pqrs[4] = {p, q, r, s}, qprs[4] = {q, p, r, s}, pqsr[4] = {p, q, s, r},
                                    qpsr[4] = {q, p, s, r};
                            return 0.25 * (x2(pqrs) - x2(qprs) - x2(pqsr) + x2(qpsr));
                        };
                        double value = Anti(i, j, a, b);
                        if (flip != 0)
                            value = 0.5 * (value + flip * Anti(i ^ 1, j ^ 1, a ^ 1, b ^ 1));
                        y2(ijab) = value;
                    }
        x1 = std::move(y1);
        x2 = std::move(y2);
    }
    //
    Amplitudes SolveLambda(const CCSDSystem &cc, const double tolerance, const DH::Thread *thread,
                           std::stringstream *console) {
        const Amplitudes eta = EnergyGradient(cc);
        const VectorXd D = Denominators(cc);
        //lambda <- lambda - (J^T lambda + eta) / D
        Amplitudes lambda = Unflatten(cc, -Flatten(eta).cwiseQuotient(D));
        Project(lambda, 1);
        AmplitudeDIIS diis(8);
        for (int iteration = 0; iteration < 200; iteration++) {
            if (thread && thread->ShouldStop())
                return {};
            Amplitudes residual = LeftProduct(cc, lambda);
            for (int k = 0; k < 2; k++)
                residual[(size_t) k].Vector() += eta[(size_t) k].Vector();
            const VectorXd r = Flatten(residual);
            const double norm = r.norm();
            if (console)
                *console << fmt::format("   Lambda iteration {:3d}: |residual| = {:.3e}\n", iteration + 1, norm);
            if (norm < tolerance)
                break;
            const VectorXd step = -r.cwiseQuotient(D);
            const VectorXd updated = Flatten(lambda) + step;
            lambda = Unflatten(cc, iteration >= 2 ? diis.Extrapolate(updated, step) : updated);
            if (iteration < 2)
                diis.Extrapolate(updated, step);
            Project(lambda, 1);
        }
        return lambda;
    }
    //
    MatrixXd DensityFunctional(const CCSDSystem &cc, const Amplitudes &t, const double lambda0, const Amplitudes &l) {
        const Index o = cc.o, v = cc.v;
        const Tensor2 t1 = AsTensor2(t[0]), l1 = AsTensor2(l[0]);
        const Tensor4 t2 = AsTensor4(t[1]);
        //The usual lambda_ij^ab is 4 times the dense convention
        const Tensor4 l2 = 4.0 * AsTensor4(l[1]);

        //PySCF gccsd_rdm._gamma1_intermediates, with the reference weight lambda0
        const Tensor2 doo = -Einsum<Indices<J, A>, Indices<I, A>, Indices<I, J> >(t1, l1)
                            - 0.5 * Einsum<Indices<J, K, A, B>, Indices<I, K, A, B>, Indices<I, J> >(t2, l2);
        const Tensor2 dvv = Einsum<Indices<I, A>, Indices<I, B>, Indices<A, B> >(t1, l1)
                            + 0.5 * Einsum<Indices<I, J, A, C>, Indices<I, J, B, C>, Indices<A, B> >(t2, l2);
        const Tensor2 xt1 = 0.5 * Einsum<Indices<M, N, E, F>, Indices<I, N, E, F>, Indices<M, I> >(l2, t2);
        const Tensor2 xt2 = 0.5 * Einsum<Indices<M, N, F, A>, Indices<M, N, F, E>, Indices<A, E> >(t2, l2)
                            + Einsum<Indices<M, A>, Indices<M, E>, Indices<A, E> >(t1, l1);
        const Tensor2 dvo = Einsum<Indices<I, M, A, E>, Indices<M, E>, Indices<A, I> >(t2, l1)
                            - Einsum<Indices<M, I>, Indices<M, A>, Indices<A, I> >(xt1, t1)
                            - Einsum<Indices<I, E>, Indices<A, E>, Indices<A, I> >(t1, xt2)
                            + lambda0 * Einsum<Indices<I, A>, Indices<A, I> >(t1);

        const Map<const MatrixXd> Doo(doo.data(), o, o), Dvv(dvv.data(), v, v), Dvo(dvo.data(), v, o),
                Dov(l1.data(), o, v);
        MatrixXd gamma(o + v, o + v);
        gamma.topLeftCorner(o, o) = 0.5 * (Doo + Doo.transpose());
        gamma.topRightCorner(o, v) = 0.5 * (Dov + Dvo.transpose());
        gamma.bottomLeftCorner(v, o) = gamma.topRightCorner(o, v).transpose();
        gamma.bottomRightCorner(v, v) = 0.5 * (Dvv + Dvv.transpose());
        gamma.topLeftCorner(o, o).diagonal().array() += lambda0;
        return gamma;
    }
    //
    MatrixXd SpinSummed(const MatrixXd &gammaSO) {
        const Index n = gammaSO.rows() / 2;
        MatrixXd gamma(n, n);
        for (Index q = 0; q < n; q++)
            for (Index p = 0; p < n; p++)
                gamma(p, q) = gammaSO(2 * p, 2 * q) + gammaSO(2 * p + 1, 2 * q + 1);
        return gamma;
    }
    //
    MatrixXd SpinDifference(const MatrixXd &gammaSO) {
        const Index n = gammaSO.rows() / 2;
        MatrixXd gamma(n, n);
        for (Index q = 0; q < n; q++)
            for (Index p = 0; p < n; p++)
                gamma(p, q) = gammaSO(2 * p, 2 * q) - gammaSO(2 * p + 1, 2 * q + 1);
        return gamma;
    }
    //
    CCSDStates EOM_EE_CCSD(const HF::HF_Wfn &rhf, const Integrals::MolInts &mints, const double Vnn,
                           const std::array<MatrixXd, 3> *dipole, const Excited::ExcitedStateOptions &options,
                           const DH::Thread *thread, std::stringstream *console) {
        (void) Vnn;
        const CCSDSystem cc = PrepareCCSD(rhf, mints, thread, console);
        if (thread && thread->ShouldStop())
            return {};
        CCSDStates result;
        result.E_CCSD = rhf.E_HF + cc.E_CC;
        result.converged = cc.converged;
        result.states.method = "EOM-CCSD";
        result.states.groundEnergy = result.E_CCSD;

        const bool wantLeft = options.densities || options.leftVectors || dipole;
        const Index o = cc.o, v = cc.v;
        const Index nOccSpatial = o / 2;

        //Lambda, for the ground state density and the transition moments
        std::optional<Amplitudes> lambda;
        if (options.densities || (dipole && options.Requested())) {
            if (console)
                *console << "Solving the CCSD Lambda equations\n";
            lambda = SolveLambda(cc, 1e-9, thread, console);
            if (options.densities)
                result.groundGamma = SpinSummed(DensityFunctional(cc, cc.t, 1.0, *lambda));
        }
        if (!options.Requested())
            return result;

        //Spin-orbital dipole integrals over the MOs
        std::array<MatrixXd, 3> muMO;
        if (dipole)
            for (size_t x = 0; x < 3; x++)
                muMO[x] = rhf.C_Alpha.transpose() * (*dipole)[x] * rhf.C_Alpha;
        auto Dipole = [&](const MatrixXd &gammaSO) {
            const MatrixXd gamma = SpinSummed(gammaSO);
            Vector3d mu;
            for (int x = 0; x < 3; x++)
                mu(x) = -gamma.cwiseProduct(muMO[(size_t) x]).sum();
            return mu;
        };

        const VectorXd D = Denominators(cc);
        const Amplitudes eta = EnergyGradient(cc);
        const Index size = D.size();

        for (const Excited::Spin spin: {Excited::Spin::Singlet, Excited::Spin::Triplet}) {
            if (!options.Wants(spin))
                continue;
            const int flip = spin == Excited::Spin::Singlet ? 1 : -1;
            const auto ProjectFlat = [&](Ref<VectorXd> x) {
                Amplitudes a = Unflatten(cc, x);
                Project(a, flip);
                x = Flatten(a);
            };
            const auto Sigma = [&](const MatrixXd &X, bool left) {
                MatrixXd Y(size, X.cols());
                for (Index k = 0; k < X.cols(); k++) {
                    Amplitudes x = Unflatten(cc, X.col(k));
                    Amplitudes y = left ? LeftProduct(cc, x) : RightProduct(cc, x);
                    Project(y, flip);
                    Y.col(k) = Flatten(y);
                }
                return Y;
            };

            //Guesses: the lowest spin-adapted single excitations (alpha-alpha with its flipped partner)
            std::vector<std::pair<double, Index> > singles;
            for (Index a = 0; a < v; a += 2)
                for (Index i = 0; i < o; i += 2)
                    singles.emplace_back(cc.system.energies(o + a) - cc.system.energies(i), i + o * a);
            std::ranges::sort(singles);
            auto Guess = [&](Index nGuess, const MatrixXd *warm) {
                const Index nWarm = warm ? std::min(warm->cols(), nGuess) : 0;
                nGuess = std::min<Index>(nGuess, nWarm + (Index) singles.size());
                MatrixXd guess = MatrixXd::Zero(size, nGuess);
                if (nWarm > 0)
                    guess.leftCols(nWarm) = warm->leftCols(nWarm);
                for (Index k = nWarm; k < nGuess; k++) {
                    VectorXd x = VectorXd::Zero(size);
                    x(singles[(size_t) (k - nWarm)].second) = 1.0;
                    ProjectFlat(x);
                    guess.col(k) = x.normalized();
                }
                return guess;
            };

            Solvers::DavidsonOptions davidson;
            davidson.residualTolerance = std::max(options.residualTolerance, 1e-8);
            davidson.lowerBound = 1e-4;
            davidson.project = ProjectFlat;
            davidson.progressLabel = flip > 0 ? "omega(EOM-CCSD singlets)" : "omega(EOM-CCSD triplets)";
            davidson.residualLabel = "|r| (EOM-CCSD)";
            const Excited::RootSolve solve = [&](Index nRoots, const MatrixXd *warm) {
                const Solvers::DavidsonResult right = Solvers::NonSymmetricDavidson(
                    [&](const MatrixXd &X) { return Sigma(X, false); }, D, Guess(nRoots + 3, warm), nRoots,
                    davidson, thread);
                Excited::RootBatch batch;
                batch.omegas = right.eigenvalues;
                batch.vectors = right.eigenvectors;
                for (Index k = 0; k < right.eigenvalues.size(); k++)
                    batch.converged.push_back(right.residualNorms(k) < 10.0 * davidson.residualTolerance &&
                                              right.imaginary(k) == 0.0);
                return batch;
            };
            Index estimate = 5;
            if (options.emax_eV) {
                VectorXd diagonal(singles.size());
                for (size_t k = 0; k < singles.size(); k++)
                    diagonal((Index) k) = singles[k].first;
                estimate = Excited::CountBelow(diagonal, *options.emax_eV / Excited::HARTREE_TO_EV) + 3;
            }
            const Excited::RootBatch batch = Excited::SolveUpTo(options, (Index) singles.size() * 8, estimate,
                                                                solve);
            if (thread && thread->ShouldStop())
                return {};
            const Index nStates = batch.omegas.size();
            if (nStates == 0)
                continue;

            //Left vectors, biorthonormal to the right ones
            MatrixXd L;
            if (wantLeft) {
                const Solvers::DavidsonResult left = Solvers::NonSymmetricDavidson(
                    [&](const MatrixXd &X) { return Sigma(X, true); }, D, batch.vectors, nStates, davidson, thread);
                L = left.eigenvectors;
                if (L.cols() == nStates) {
                    const double mismatch = (left.eigenvalues - batch.omegas).cwiseAbs().maxCoeff();
                    if (mismatch > 1e-6 && console)
                        *console << fmt::format("!!! EOM-CCSD left and right eigenvalues differ by {:.2e} !!!\n",
                                                mismatch);
                    Solvers::Biorthonormalise(L, batch.vectors, batch.omegas);
                } else
                    L.resize(0, 0);
            }

            for (Index k = 0; k < nStates; k++) {
                const Amplitudes r = Unflatten(cc, batch.vectors.col(k));
                Excited::ExcitedState state;
                state.multiplicity = flip > 0 ? 1 : 3;
                state.omega = batch.omegas(k);
                state.energy = result.E_CCSD + state.omega;
                state.converged = batch.converged[(size_t) k];
                //The largest singles (each spatial excitation is shared equally by the two spins)
                std::vector<std::pair<double, std::string> > weights;
                double singlesWeight = 0.0;
                for (Index a = 0; a < v; a += 2)
                    for (Index i = 0; i < o; i += 2) {
                        const Index ia[2] = {i, a};
                        const double weight = 2.0 * r[0](ia) * r[0](ia);
                        singlesWeight += weight;
                        weights.emplace_back(weight, fmt::format(
                                                 "{} -> {}", Excited::DescribeOrbital(i / 2, nOccSpatial),
                                                 Excited::DescribeOrbital(nOccSpatial + a / 2, nOccSpatial)));
                    }
                std::ranges::sort(weights, std::greater<>());
                for (size_t j = 0; j < weights.size() && j < 3; j++)
                    if (j == 0 || weights[j].first > 0.1 * singlesWeight)
                        state.dominant.push_back({weights[j].first, weights[j].second});

                if (L.size() > 0) {
                    const Amplitudes l = Unflatten(cc, L.col(k));
                    //r0 = <0|H-bar R|0> / omega = dE/dt . r / omega (zero for triplets)
                    const double r0 = Dot(eta, r) / state.omega;
                    //z_ia = sum_kc l_ik^ac r_kc (usual lambda convention), from <0|L2 R1
                    auto Z = [&](const Amplitudes &left) {
                        Amplitudes z = Zero(cc);
                        const Tensor4 l2 = 4.0 * AsTensor4(left[1]);
                        const Tensor2 r1 = AsTensor2(r[0]);
                        const Tensor2 zia = Einsum<Indices<I, K, A, C>, Indices<K, C>, Indices<I, A> >(l2, r1);
                        std::copy(zia.data(), zia.data() + zia.size(), z[0].Data());
                        return z;
                    };
                    //<0|L e^-T p+q e^T (r0 + R)|0>: G is quadratic in t, so the central difference along r is
                    //exact
                    auto StateDensity = [&](const Amplitudes &left, double left0) {
                        Amplitudes plus = cc.t, minus = cc.t;
                        for (int j = 0; j < 2; j++) {
                            plus[(size_t) j].Vector() += r[(size_t) j].Vector();
                            minus[(size_t) j].Vector() -= r[(size_t) j].Vector();
                        }
                        MatrixXd rho = r0 * DensityFunctional(cc, cc.t, left0, left) +
                                       0.5 * (DensityFunctional(cc, plus, left0, left) -
                                              DensityFunctional(cc, minus, left0, left));
                        rho += DensityFunctional(cc, cc.t, Dot(left, r), Z(left));
                        return rho;
                    };
                    if (options.densities) {
                        const MatrixXd gammaSO = StateDensity(l, 0.0);
                        state.gammaMO = SpinSummed(gammaSO);
                    }
                    if (dipole && lambda) {
                        //Spin-forbidden from the singlet ground state: exactly zero for the triplets
                        Vector3d mu0k = Vector3d::Zero(), muk0 = Vector3d::Zero();
                        if (flip > 0) {
                            mu0k = Dipole(StateDensity(*lambda, 1.0));
                            muk0 = Dipole(DensityFunctional(cc, cc.t, 0.0, l));
                        }
                        state.transitionDipole = mu0k;
                        state.oscillatorStrength = Excited::OscillatorStrength(state.omega, mu0k, muk0);
                    }
                }
                result.states.states.push_back(std::move(state));
            }
        }
        result.states.SortAndLabel();
        return result;
    }
    //
    //
}
