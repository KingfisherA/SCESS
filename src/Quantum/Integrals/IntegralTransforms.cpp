#include<Quantum/Q_PCH.h>
#include"IntegralTransforms.h"
//
#include <algorithm>
#include <array>
#include <stdexcept>
#include <vector>
//
#include "Tensor/TensorEinsum.h"
#include "Tensor/TensorOperations.h"
#include "Utilities/Profiler.h"

//
//
namespace SCESS::Integrals::Transforms {
    //
    //
    using namespace Eigen;
    //
    MatrixXd CoulombMatrix(const TEITensor &eri, const MatrixXd &D) {
        SCESS_PROFILE_SCOPE("Integrals/Coulomb matrix");
        const Index n = D.rows();
        //The column-major (mu nu | lam sig) is the n^2 x n^2 matrix M(mu + n nu, lam + n sig), so vec(J) = M vec(D)
        const Map<const MatrixXd> M(eri.data(), n * n, n * n);
        const Map<const VectorXd> vecD(D.data(), n * n);
        VectorXd vecJ = M * vecD;
        return Map<MatrixXd>(vecJ.data(), n, n);
    }
    //
    MatrixXd ExchangeMatrix(const TEITensor &eri, const MatrixXd &D) {
        SCESS_PROFILE_SCOPE("Integrals/Exchange matrix");
        //(mu lam|nu sig) = (lam mu|nu sig) for real functions, so for each sig the column-major slab of the ERIs is
        //the n x n^2 matrix M_sig(lam, mu + n nu) and vec(K) = sum_sig M_sig^T D(:, sig). Each slab is read once, in
        //order, rather than contracting the two separated indices of the full tensor.
        const Index n = D.rows();
        const int nThreads = NumComputeThreads();
        std::vector<VectorXd> partial(nThreads, VectorXd::Zero(n * n));
        ParallelForDynamic((size_t) n, [&](size_t sig, int thread) {
            const Map<const MatrixXd> slab(eri.data() + (Index) sig * n * n * n, n, n * n);
            partial[thread].noalias() += slab.transpose() * D.col((Index) sig);
        });

        VectorXd vecK = VectorXd::Zero(n * n);
        for (const VectorXd &p: partial)
            vecK += p;
        return Map<MatrixXd>(vecK.data(), n, n);
    }
    //
    TEITensor TransformTEI(const TEITensor &tei, const Eigen::MatrixXd &C, bool convertChemToPhys) {
        return TransformTEI(tei, C, C, C, C, convertChemToPhys);
    }
    //
    namespace {
        //Transforms one index of a four-index tensor: index `which` of t becomes the columns of M
        TEITensor TransformIndex(const TEITensor &t, int which, const MatrixXd &M) {
            enum { I0, I1, I2, I3, T };
            const Tensor<double, 2> m = MatrixToTensor(M);
            switch (which) {
                case 0:
                    return Einsum<Indices<I0, I1, I2, I3>, Indices<I0, T>, Indices<T, I1, I2, I3> >(t, m);
                case 1:
                    return Einsum<Indices<I0, I1, I2, I3>, Indices<I1, T>, Indices<I0, T, I2, I3> >(t, m);
                case 2:
                    return Einsum<Indices<I0, I1, I2, I3>, Indices<I2, T>, Indices<I0, I1, T, I3> >(t, m);
                default:
                    return Einsum<Indices<I0, I1, I2, I3>, Indices<I3, T>, Indices<I0, I1, I2, T> >(t, m);
            }
        }
        //
        //Transforms the first index of t with M and moves it to the end, (i0 i1 i2 i3) -> (i1 i2 i3 t): a single
        //matrix product with no shuffle, unlike transforming a middle index in place
        TEITensor TransformFirstAndRotate(const TEITensor &t, const MatrixXd &M) {
            enum { I0, I1, I2, I3, T };
            return Einsum<Indices<I0, I1, I2, I3>, Indices<I0, T>, Indices<I1, I2, I3, T> >(t, MatrixToTensor(M));
        }
    }
    //
    int TransformTEIBatches(const TEITensor &tei, const MatrixXd &A, const MatrixXd &B, const MatrixXd &C,
                            const MatrixXd &D, int batchIndex,
                            const std::function<void(Index first, const TEITensor &block)> &onBatch) {
        const std::array<const MatrixXd *, 4> coefficients = {&A, &B, &C, &D};
        for (int k = 0; k < 4; k++)
            if (coefficients[k]->rows() != tei.dimension(k))
                throw std::invalid_argument("TransformTEI: the coefficients need one row per function of the index");

        //The index with the fewest transformed functions is batched over and transformed first (the last of them
        //on a tie, as contracting the last index of the input is a single matrix product)
        if (batchIndex < 0) {
            batchIndex = 3;
            for (int k = 2; k >= 0; k--)
                if (coefficients[k]->cols() < coefficients[batchIndex]->cols())
                    batchIndex = k;
        }
        //The others are then transformed in turn by TransformFirstAndRotate, which brings the indices back to their
        //order after a full turn. Elements of the largest intermediate per transformed function of the batched index:
        std::array<Index, 4> dims = {tei.dimension(0), tei.dimension(1), tei.dimension(2), tei.dimension(3)};
        dims[batchIndex] = 1;
        Index perFunction = dims[0] * dims[1] * dims[2] * dims[3];
        for (int k = 0; k < 4; k++)
            if (k != batchIndex) {
                dims[k] = coefficients[k]->cols();
                perFunction = std::max(perFunction, dims[0] * dims[1] * dims[2] * dims[3]);
            }

        const MatrixXd &batched = *coefficients[batchIndex];
        const Index nFunctions = batched.cols();
        const Index batchSize = std::clamp<Index>(TRANSFORM_BATCH_ELEMENTS / std::max<Index>(perFunction, 1), 1,
                                                  std::max<Index>(nFunctions, 1));

        for (Index first = 0; first < nFunctions; first += batchSize) {
            const Index n = std::min(batchSize, nFunctions - first);
            const MatrixXd batchCoefficients = batched.middleCols(first, n);

            //order[k] is the index of the original tensor now at position k
            std::array<int, 4> order = {0, 1, 2, 3};
            std::array<bool, 4> transformed{};
            auto Rotate = [&order] { std::rotate(order.begin(), order.begin() + 1, order.end()); };
            TEITensor block;
            if (batchIndex == 0) {
                block = TransformFirstAndRotate(tei, batchCoefficients);
                Rotate();
            } else
                block = TransformIndex(tei, batchIndex, batchCoefficients);
            transformed[batchIndex] = true;

            while (!(transformed[0] && transformed[1] && transformed[2] && transformed[3])) {
                if (transformed[order[0]])
                    block = Evaluate(block.shuffle(std::array<Index, 4>{1, 2, 3, 0}));
                else {
                    block = TransformFirstAndRotate(block, *coefficients[order[0]]);
                    transformed[order[0]] = true;
                }
                Rotate();
            }

            //Back to the original order: position k holds original index order[k]
            if (order != std::array<int, 4>{0, 1, 2, 3}) {
                std::array<Index, 4> permutation{};
                for (int k = 0; k < 4; k++)
                    permutation[order[k]] = k;
                block = Evaluate(block.shuffle(permutation));
            }
            onBatch(first, block);
        }
        return batchIndex;
    }
    //
    TEITensor TransformTEI(const TEITensor &tei, const Eigen::MatrixXd &A, const Eigen::MatrixXd &B,
                           const Eigen::MatrixXd &C, const Eigen::MatrixXd &D, bool convertChemToPhys) {
        SCESS_PROFILE_SCOPE("Integrals/AO to MO transform");
        //chemists' (p q | r s) is physicists' <p r | q s>
        constexpr std::array<Index, 4> chemToPhys = {0, 2, 1, 3};
        std::array<Index, 4> dims = {A.cols(), B.cols(), C.cols(), D.cols()};
        if (convertChemToPhys)
            dims = {A.cols(), C.cols(), B.cols(), D.cols()};
        TEITensor transformed(dims);

        TransformTEIBatches(tei, A, B, C, D, -1, [&](Index first, const TEITensor &block) {
            //The batch of the result, which shares its batched index with the block
            std::array<Index, 4> offsets{}, extents{};
            for (int k = 0; k < 4; k++) {
                const Index blockIndex = convertChemToPhys ? chemToPhys[k] : k;
                extents[k] = block.dimension(blockIndex);
                offsets[k] = extents[k] == dims[k] ? 0 : first;
            }
            if (convertChemToPhys)
                transformed.slice(offsets, extents).device(ParallelDevice()) = block.shuffle(chemToPhys);
            else
                transformed.slice(offsets, extents).device(ParallelDevice()) = block;
        });

        return transformed;
    }
    //
    MatrixXd BuildCABSCoefficients(const MatrixXd &S,
                                   const MatrixXd &F_AO,
                                   const MatrixXd &C_HF,
                                   const Index nOBS,
                                   const Index nCABS) {
        const Index N = nOBS + nCABS;
        assert(N == S.rows() && N == F_AO.rows());

        //Inverse of HF block of matrix
        const MatrixXd SInv = S.block(0, 0, nOBS, nOBS).inverse();

        //Projector Matrix
        MatrixXd P = MatrixXd::Zero(N, N);

        for (Index i = 0; i < N; ++i) {
            if (i >= nOBS)
                P(i, i) = 1.0;
            for (Index mu = 0; mu < nOBS; ++mu) {
                double c = 0.0;
                for (Index nu = 0; nu < nOBS; nu++)
                    c -= SInv(mu, nu) * S(nu, i);

                if (i != mu)
                    P(mu, i) = c;
            }
        }

        //Canonical orthogonalisation with normalisation. The OBS directions have been projected out so the
        //projected overlap has (at least) nOBS null eigenvalues; only the remaining directions span the CABS
        const MatrixXd S_tmp = P.transpose() * S * P;
        SelfAdjointEigenSolver<MatrixXd> orthogonalEig(S_tmp);
        MatrixXd U = orthogonalEig.eigenvectors().real();
        VectorXd s = orthogonalEig.eigenvalues().real();

        std::vector<Index> cabsDirections;
        for (Index i = 0; i < s.rows(); ++i)
            if (abs(s(i)) > 1E-8)
                cabsDirections.push_back(i);

        if ((Index) cabsDirections.size() > nCABS)
            throw std::runtime_error("Failed to project the orbital basis set out of the CABS");

        MatrixXd X = MatrixXd::Zero(N, (Index) cabsDirections.size());
        for (Index k = 0; k < (Index) cabsDirections.size(); ++k)
            X.col(k) = U.col(cabsDirections[k]) / std::sqrt(s(cabsDirections[k]));

        const MatrixXd P_Prime = P * X;

        //Canonicalise the CABS with the Fock operator
        const MatrixXd F_Prime = P_Prime.transpose() * F_AO * P_Prime;
        SelfAdjointEigenSolver<MatrixXd> fockEig(F_Prime);

        //Matrix which transforms both the OBS and CABS into the projected canonicalised basis set
        //This matrix is different to MRCC's as the degenerate eigenvectors are different
        //but any observable property will be the same. Should the CABS be linearly dependent on the OBS, the
        //redundant CABS functions are left as zero columns
        MatrixXd Q = MatrixXd::Zero(N, N);
        Q.block(0, 0, nOBS, nOBS) = C_HF;
        Q.block(0, nOBS, N, (Index) cabsDirections.size()) = P_Prime * fockEig.eigenvectors().real();
        return Q;
    }
    //
    TEITensor AntisymmetriseTEI(const TEITensor &tei) {
        TEITensor transformed(tei.dimensions());

        for (Index p = 0; p < transformed.dimension(0); ++p)
            for (Index q = 0; q < transformed.dimension(1); ++q)
                for (Index r = 0; r < transformed.dimension(2); ++r)
                    for (Index s = 0; s < transformed.dimension(3); ++s)
                        transformed(p, q, r, s) = tei(p, r, q, s) - tei(p, s, q, r);

        return transformed;
    }
    //
    TEITensor AntisymmetriseIntegrateOutSpinClosedShell(const TEITensor &moTEI) {
        Eigen::DSizes<Index, 4> dimensions = moTEI.dimensions();

        //Make the tensor twice as big to hold the spin-integrated integrals
        //Each integral in the moTEI actually represents two electrons
        for (Index &dim: dimensions)
            dim *= 2;

        TEITensor transformed(dimensions);

        for (Index p = 0; p < transformed.dimension(0); ++p)
            for (Index q = 0; q < transformed.dimension(1); ++q)
                for (Index r = 0; r < transformed.dimension(2); ++r)
                    for (Index s = 0; s < transformed.dimension(3); ++s) {
                        //Only allow the integral to exist if the alpha is integrated with an alpha
                        //or beta with a beta (spin function orthogonality)
                        Index coloumbMask = (p % 2 == r % 2) * (q % 2 == s % 2);
                        //One if the spin functions commute. Zero otherwise
                        Index exchangeMask = (p % 2 == s % 2) * (q % 2 == r % 2);

                        //Convert from chemist's to physicists' notation and apply spin integration
                        transformed(p, q, r, s) =
                                moTEI(p / 2, r / 2, q / 2, s / 2) * static_cast<double>(coloumbMask)
                                - moTEI(p / 2, s / 2, q / 2, r / 2) * static_cast<double>(exchangeMask);
                    }

        return transformed;
    }
    //
    TEITensor ConvertChemistsToPhysicists(const TEITensor &tei) {
        //mu, nu, kap, lam -> mu, kap, nu, lam
        return tei.Shuffle4({0, 2, 1, 3});

        // TEITensor transformed(tei.dimensions());
        // Index dim = tei.dimension(0);
        //
        // for (Index mu = 0; mu < dim; ++mu)
        //     for (Index nu = 0; nu < dim; ++nu)
        //         for (Index kap = 0; kap < dim; ++kap)
        //             for (Index lam = 0; lam < dim; ++lam)
        //                 transformed(mu, nu, kap, lam) = tei(mu, kap, nu, lam);

        //return transformed;
    }
    //
    TEITensor ConvertPhysicistsToChemists(const TEITensor &tei) {
        //mu, nu, kap, lam -> mu, kap, nu, lam
        return tei.Shuffle4({0, 2, 1, 3});
    }
    //
    //
}
