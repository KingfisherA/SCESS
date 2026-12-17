#include <Quantum/Q_PCH.h>
#include <atomic>
#include <exception>
//
#include "IntegralsF12.h"
#include "IntegralsCint.h"
#include "Quantum/Basis/BasisSet.h"
#include "Quantum/Molecule.h"
#include "Tensor/TensorEinsum.h"
#include "Tensor/TensorOperations.h"
#include "Dahlia/Tools/Threading.h"
#include "Utilities/Profiler.h"

//
//
namespace SCESS::Integrals::F12 {
    //
    //
    using namespace Eigen;
    using Cint::TwoElectronEvaluator;
    //
    //
    namespace {
        //The libcint operator of each two-electron operator: the geminal f12 = -exp(-gamma r12) / gamma gives
        //  f12 = -Slater(gamma) / gamma,  f12^2 = Slater(2 gamma) / gamma^2,  f12 / r12 = -Yukawa(gamma) / gamma,
        //  |nabla_1 f12|^2 = exp(-2 gamma r12) = Slater(2 gamma)
        struct LibcintOperator {
            Cint::TwoElectron op;
            double zeta, scale;
        };
        //
        LibcintOperator LibcintOperatorOf(Operator2e op, double gamma) {
            switch (op) {
                case Operator2e::Coulomb: return {Cint::TwoElectron::Coulomb, 0.0, 1.0};
                case Operator2e::F12: return {Cint::TwoElectron::Slater, gamma, -1.0 / gamma};
                case Operator2e::F12Squared: return {Cint::TwoElectron::Slater, 2.0 * gamma, 1.0 / (gamma * gamma)};
                case Operator2e::F12Coulomb: return {Cint::TwoElectron::Yukawa, gamma, -1.0 / gamma};
                case Operator2e::DelF12Squared: return {Cint::TwoElectron::Slater, 2.0 * gamma, 1.0};
            }
            throw std::invalid_argument("Unknown two-electron operator");
        }
        //
        //One operator's integrals over a basis, scaled, with a workspace (integral block and libcint cache) per thread
        class Quartets {
        public:
            Quartets(const Cint::Basis &basis, Operator2e op, double gamma)
                : mBasis(basis), mOperator(LibcintOperatorOf(op, gamma)),
                  mEvaluator(basis, mOperator.op, mOperator.zeta), mBuffers(NumComputeThreads()),
                  mCaches(NumComputeThreads()) {
            }

            //The integrals of a quartet, column-major (the first shell's functions fastest), or nullptr if every one
            //is zero. Valid until the thread's next call.
            const double *Compute(int s1, int s2, int s3, int s4, int thread) {
                std::vector<double> &buffer = mBuffers[thread], &cache = mCaches[thread];
                buffer.resize((size_t) (mBasis.Size(s1) * mBasis.Size(s2) * mBasis.Size(s3) * mBasis.Size(s4)));
                cache.resize(mEvaluator.CacheSize());
                if (!mEvaluator.Compute(s1, s2, s3, s4, buffer.data(), cache.data()))
                    return nullptr;
                if (mOperator.scale != 1.0)
                    for (double &x: buffer)
                        x *= mOperator.scale;
                return buffer.data();
            }

        private:
            const Cint::Basis &mBasis;
            LibcintOperator mOperator;
            TwoElectronEvaluator mEvaluator;
            std::vector<std::vector<double> > mBuffers, mCaches;
        };
        //
        //Shell quartets whose Schwarz bound is below this are skipped, which leaves out integrals of at most this size
        constexpr double SCHWARZ_THRESHOLD = 1e-14;
        //
        //Q(s1, s2) = sqrt(max |(ab|cd)|) over the functions of the quartet (s1 s2|s1 s2), so that
        //|(ab|cd)| <= Q(s1, s2) Q(s3, s4) for every quartet (s1 s2|s3 s4) by the Cauchy-Schwarz inequality. This needs
        //the operator to be a definite kernel, which every operator here is: 1/r12, exp(-zeta r12) and
        //exp(-zeta r12) / r12 have positive Fourier transforms (4 pi / k^2, 8 pi zeta / (k^2 + zeta^2)^2 and
        //4 pi / (k^2 + zeta^2)), and a constant factor does not change the bound.
        MatrixXd SchwarzFactors(const Cint::Basis &basis, Quartets &quartets) {
            const int nShells = basis.NumShells();
            MatrixXd Q = MatrixXd::Zero(nShells, nShells);
            ParallelForDynamic((size_t) nShells, [&](size_t item, int thread) {
                const int s1 = (int) item;
                for (int s2 = 0; s2 <= s1; s2++) {
                    const double *ints = quartets.Compute(s1, s2, s1, s2, thread);
                    double largest = 0.0;
                    if (ints != nullptr) {
                        const Index n = basis.Size(s1) * basis.Size(s2);
                        for (Index f = 0; f < n * n; f++)
                            largest = std::max(largest, std::abs(ints[f]));
                    }
                    Q(s1, s2) = Q(s2, s1) = std::sqrt(largest);
                }
            });
            return Q;
        }
        //
        const char *ProfileName(Operator2e op, const char *coulomb, const char *other) {
            return op == Operator2e::Coulomb ? coulomb : other;
        }
    }
    //
    //
    TEITensor AOTwoElectronTensor(const std::vector<Shell> &shells, size_t nShells, Operator2e op, double gamma,
                                  const DH::Thread *thread) {
        SCESS_PROFILE_SCOPE(ProfileName(op, "Integrals/AO ERIs", "Integrals/AO F12 integrals"));
        const Cint::Basis basis(shells, nShells);
        const Index nbf = basis.NumFunctions();
        const int n = basis.NumShells();

        TEITensor tei(nbf, nbf, nbf, nbf);
        // Screened shell quartets are skipped below so must already be zero
        tei.setZero();

        Quartets quartets(basis, op, gamma);
        const MatrixXd Q = SchwarzFactors(basis, quartets);

        //Unique shell quartets s1 >= s2, s1 >= s3 >= s4 and (s1 s2) >= (s3 s4). Every quartet is written by the item
        //of its largest shell alone, so the threads never write to the same elements. The largest (most expensive)
        //items are handed out first.
        ParallelForDynamic((size_t) n, [&](size_t item, int threadIdx) {
            if (thread && thread->ShouldStop())
                return;
            const int s1 = n - 1 - (int) item;
            const Index n1 = basis.Size(s1), bf1 = basis.First(s1);
            for (int s2 = 0; s2 <= s1; s2++) {
                const Index n2 = basis.Size(s2), bf2 = basis.First(s2);
                for (int s3 = 0; s3 <= s1; s3++) {
                    const Index n3 = basis.Size(s3), bf3 = basis.First(s3);
                    const int s4Max = s3 == s1 ? s2 : s3;
                    for (int s4 = 0; s4 <= s4Max; s4++) {
                        const Index n4 = basis.Size(s4), bf4 = basis.First(s4);
                        if (Q(s1, s2) * Q(s3, s4) < SCHWARZ_THRESHOLD)
                            continue;
                        const double *ints = quartets.Compute(s1, s2, s3, s4, threadIdx);
                        if (ints == nullptr)
                            continue;

                        for (Index f4 = 0, f = 0; f4 < n4; f4++) {
                            const Index l = bf4 + f4;
                            for (Index f3 = 0; f3 < n3; f3++) {
                                const Index k = bf3 + f3;
                                for (Index f2 = 0; f2 < n2; f2++) {
                                    const Index j = bf2 + f2;
                                    for (Index f1 = 0; f1 < n1; f1++, f++) {
                                        const Index i = bf1 + f1;
                                        const double value = ints[f];
                                        tei(i, j, k, l) = tei(j, i, k, l) = tei(i, j, l, k) = tei(j, i, l, k) = value;
                                        tei(k, l, i, j) = tei(l, k, i, j) = tei(k, l, j, i) = tei(l, k, j, i) = value;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        });

        if (thread && thread->ShouldStop())
            return {};
        return tei;
    }
    //
    TEITensor OBSTwoElectronRepulsionTensor(const F12BasisSet &basisSet) {
        return AOTwoElectronTensor(basisSet.GetShells(), basisSet.GetNoHFShells(), Operator2e::Coulomb);
    }
    //
    TEITensor HalfTransformTwoElectron(const F12BasisSet &basisSet, Operator2e op,
                                       const MatrixXd &C1, AOSpace space2,
                                       const MatrixXd &C3, AOSpace space4,
                                       double gamma) {
        SCESS_PROFILE_SCOPE(ProfileName(op, "Integrals/Half transformed ERIs", "Integrals/Half transformed F12 integrals"));
        const Cint::Basis basis(basisSet.GetShells());
        const int nShells = basis.NumShells();
        const Index N = basis.NumFunctions();

        if (C1.rows() != N || C3.rows() != N)
            throw std::invalid_argument("HalfTransformTwoElectron: the coefficients need one row per basis function");

        //Shells (and number of functions) spanned by an AO index
        auto Shells = [&](AOSpace space) { return space == AOSpace::OBS ? (int) basisSet.GetNoHFShells() : nShells; };
        auto Funcs = [&](AOSpace space) { return space == AOSpace::OBS ? (Index) basisSet.GetNoHFFuncs() : N; };
        const int nShells2 = Shells(space2), nShells4 = Shells(space4);
        const Index N2 = Funcs(space2), N4 = Funcs(space4);

        //Shells with a non-zero coefficient
        auto ActiveShells = [&](const MatrixXd &C) {
            std::vector<int> active;
            for (int s = 0; s < nShells; s++)
                if (C.cols() > 0 && C.middleRows(basis.First(s), basis.Size(s)).cwiseAbs().maxCoeff() > 0.0)
                    active.push_back(s);
            return active;
        };
        const std::vector<int> active1 = ActiveShells(C1), active3 = ActiveShells(C3);

        //(mu nu|lam sig) = (lam sig|mu nu) so when the two electrons are transformed alike only the quartets with
        //s1 <= s3 are needed: H is then the half with s1 < s3, plus half the s1 = s3 part, plus its transpose
        const bool symmetric = space2 == space4 && C1.cols() == C3.cols() && C1 == C3;

        std::vector<std::pair<int, int> > pairs13;
        for (size_t a = 0; a < active1.size(); a++)
            for (size_t b = symmetric ? a : 0; b < active3.size(); b++)
                pairs13.emplace_back(active1[a], active3[b]);

        const Index P = C1.cols(), R = C3.cols();
        //Row-major copies so that the coefficients of one AO are contiguous
        const Matrix<double, Dynamic, Dynamic, RowMajor> C1r = C1, C3r = C3;

        TEITensor H(P, N2, R, N4);
        H.setZero();
        double *h = H.data();

        Quartets quartets(basis, op, gamma);
        std::vector<std::vector<double> > buffers(NumComputeThreads());
        const MatrixXd Q = SchwarzFactors(basis, quartets);

        //Each item owns the block of H with nu in shell s2 and sig in shell s4, so the threads never write to the same
        //elements
        ParallelForDynamic((size_t) nShells2 * nShells4, [&](size_t item, int thread) {
            const int s2 = (int) (item / nShells4), s4 = (int) (item % nShells4);
            const Index n2 = basis.Size(s2), bf2 = basis.First(s2);
            const Index n4 = basis.Size(s4), bf4 = basis.First(s4);
            std::vector<double> &Y = buffers[thread];

            for (const auto &[s1, s3]: pairs13) {
                const Index n1 = basis.Size(s1), bf1 = basis.First(s1);
                const Index n3 = basis.Size(s3), bf3 = basis.First(s3);
                const double weight = symmetric && s1 == s3 ? 0.5 : 1.0;
                if (Q(s1, s2) * Q(s3, s4) < SCHWARZ_THRESHOLD)
                    continue;
                const double *ints = quartets.Compute(s1, s2, s3, s4, thread);
                if (ints == nullptr)
                    continue;

                //Y(p, f2, f3, f4) = sum_f1 C1(mu, p) (mu nu|lam sig)
                Y.assign(P * n2 * n3 * n4, 0.0);
                for (Index f4 = 0, f = 0; f4 < n4; f4++)
                    for (Index f3 = 0; f3 < n3; f3++)
                        for (Index f2 = 0; f2 < n2; f2++) {
                            double *y = Y.data() + P * (f2 + n2 * (f3 + n3 * f4));
                            for (Index f1 = 0; f1 < n1; f1++, f++) {
                                const double value = weight * ints[f];
                                if (value == 0.0)
                                    continue;
                                const double *c1 = C1r.data() + (bf1 + f1) * P;
                                for (Index p = 0; p < P; p++)
                                    y[p] += c1[p] * value;
                            }
                        }

                //H(p, nu, r, sig) += sum_f3 C3(lam, r) Y(p, f2, f3, f4)
                for (Index f4 = 0; f4 < n4; f4++)
                    for (Index f3 = 0; f3 < n3; f3++) {
                        const double *c3 = C3r.data() + (bf3 + f3) * R;
                        for (Index f2 = 0; f2 < n2; f2++) {
                            const double *y = Y.data() + P * (f2 + n2 * (f3 + n3 * f4));
                            for (Index r = 0; r < R; r++) {
                                const double c = c3[r];
                                if (c == 0.0)
                                    continue;
                                double *hOut = h + P * ((bf2 + f2) + N2 * (r + R * (bf4 + f4)));
                                for (Index p = 0; p < P; p++)
                                    hOut[p] += c * y[p];
                            }
                        }
                    }
            }
        });

        if (symmetric) {
            enum { p, nu, r, sig };
            //p nu r sig -> r sig p nu, evaluated into a new tensor as H would otherwise be read while overwritten
            return Evaluate(H + Einsum<Indices<p, nu, r, sig>, Indices<r, sig, p, nu> >(H));
        }

        return H;
    }
    //
    TEITensor FinishTransform(const TEITensor &halfTransformed, const MatrixXd &C2, const MatrixXd &C4) {
        SCESS_PROFILE_SCOPE("Integrals/Finish half transform");
        enum { p, nu, q, r, sig, s };
        //p nu r sig, sig s -> p nu r s
        const TEITensor quarter = Evaluate(Einsum<Indices<p, nu, r, sig>, Indices<sig, s>, Indices<p, nu, r, s> >(
            halfTransformed, MatrixToTensor(C4)));
        //p nu r s, nu q -> p q r s
        return Evaluate(Einsum<Indices<p, nu, r, s>, Indices<nu, q>, Indices<p, q, r, s> >(
            quarter, MatrixToTensor(C2)));
    }
    //
    MatrixXd CoulombMatrix(const F12BasisSet &basisSet, const MatrixXd &D_OBS) {
        SCESS_PROFILE_SCOPE("Integrals/OBS + CABS Coulomb matrix");
        const Cint::Basis basis(basisSet.GetShells());
        const int nShells = basis.NumShells(), nOBSShells = (int) basisSet.GetNoHFShells();
        const Index N = basis.NumFunctions();

        MatrixXd J = MatrixXd::Zero(N, N);
        Quartets quartets(basis, Operator2e::Coulomb, 1.0);
        const MatrixXd Q = SchwarzFactors(basis, quartets);

        //Each item (s1 >= s2) owns the J blocks (s1, s2) and (s2, s1)
        std::vector<std::pair<int, int> > pairs12;
        for (int s1 = 0; s1 < nShells; s1++)
            for (int s2 = 0; s2 <= s1; s2++)
                pairs12.emplace_back(s1, s2);

        ParallelForDynamic(pairs12.size(), [&](size_t item, int thread) {
            const auto [s1, s2] = pairs12[item];
            const Index n1 = basis.Size(s1), bf1 = basis.First(s1);
            const Index n2 = basis.Size(s2), bf2 = basis.First(s2);

            MatrixXd block = MatrixXd::Zero(n1, n2);
            //(mu nu|lam sig) = (mu nu|sig lam) and D is symmetric so s3 > s4 counts for both orders
            for (int s3 = 0; s3 < nOBSShells; s3++)
                for (int s4 = 0; s4 <= s3; s4++) {
                    const Index n3 = basis.Size(s3), bf3 = basis.First(s3);
                    const Index n4 = basis.Size(s4), bf4 = basis.First(s4);
                    const double factor = s3 == s4 ? 1.0 : 2.0;
                    if (Q(s1, s2) * Q(s3, s4) < SCHWARZ_THRESHOLD)
                        continue;
                    const double *ints = quartets.Compute(s1, s2, s3, s4, thread);
                    if (ints == nullptr)
                        continue;

                    for (Index f4 = 0, f = 0; f4 < n4; f4++)
                        for (Index f3 = 0; f3 < n3; f3++) {
                            const double d = factor * D_OBS(bf3 + f3, bf4 + f4);
                            for (Index f2 = 0; f2 < n2; f2++)
                                for (Index f1 = 0; f1 < n1; f1++, f++)
                                    block(f1, f2) += ints[f] * d;
                        }
                }

            J.block(bf1, bf2, n1, n2) = block;
            J.block(bf2, bf1, n2, n1) = block.transpose();
        });

        return J;
    }
    //
    //
    MatrixXd CalculateOverlapMatrix(const F12BasisSet &basisSet) {
        return Cint::OneElectronMatrix(Cint::Basis(basisSet.GetShells()), Cint::OneElectron::Overlap);
    }
    //
    MatrixXd CalculateKineticMatrix(const F12BasisSet &basisSet) {
        return Cint::OneElectronMatrix(Cint::Basis(basisSet.GetShells()), Cint::OneElectron::Kinetic);
    }
    //
    MatrixXd CalculateNuclearMatrix(const F12BasisSet &basisSet, const std::vector<Atom> &atoms) {
        return Cint::OneElectronMatrix(Cint::Basis(basisSet.GetShells(), atoms), Cint::OneElectron::Nuclear);
    }
    //
    //
}
