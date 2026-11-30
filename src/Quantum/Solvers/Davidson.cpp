#include "Davidson.h"
//
#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>
#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
//
#include "Dahlia/Tools/Threading.h"
#include "Utilities/Progress.h"


//
//
namespace SCESS::Solvers {
    //
    using namespace Eigen;
    //
    namespace {
        //
        //t_i = r_i / (theta - D_i), with the denominator kept away from zero
        VectorXd Precondition(const VectorXd &residual, const VectorXd &diagonal, const double theta) {
            VectorXd t(residual.size());
            for (Index i = 0; i < residual.size(); i++) {
                double denominator = theta - diagonal(i);
                if (std::abs(denominator) < 1e-8)
                    denominator = denominator < 0.0 ? -1e-8 : 1e-8;
                t(i) = residual(i) / denominator;
            }
            return t;
        }
        //
        //Orthogonalises the corrections against the orthonormal V and each other (twice, for numerical stability),
        //dropping those which vanish, and returns them as orthonormal columns
        MatrixXd OrthonormaliseCorrections(std::vector<VectorXd> &corrections, const MatrixXd &V) {
            std::vector<VectorXd> added;
            for (VectorXd &t: corrections) {
                for (int pass = 0; pass < 2; pass++) {
                    t -= V * (V.transpose() * t);
                    for (const VectorXd &a: added)
                        t -= a.dot(t) * a;
                }
                const double norm = t.norm();
                if (norm > 1e-10)
                    added.push_back(t / norm);
            }
            MatrixXd newV(V.rows(), (Index) added.size());
            for (Index k = 0; k < newV.cols(); k++)
                newV.col(k) = added[k];
            return newV;
        }
        //
        //Appends newV and its products to the subspace
        void Extend(MatrixXd &V, MatrixXd &S, const MatrixXd &newV, const Sigma &sigma) {
            const MatrixXd newS = sigma(newV);
            const Index n = V.rows(), m = V.cols();
            V.conservativeResize(n, m + newV.cols());
            V.rightCols(newV.cols()) = newV;
            S.conservativeResize(n, m + newS.cols());
            S.rightCols(newS.cols()) = newS;
        }
        //
        //Orthonormal columns spanning the guess, after the optional projection
        MatrixXd InitialSubspace(const MatrixXd &guess, const DavidsonOptions &options) {
            MatrixXd projected = guess;
            if (options.project)
                for (Index k = 0; k < projected.cols(); k++)
                    options.project(projected.col(k));
            const Index nGuess = std::min(projected.cols(), projected.rows());
            return HouseholderQR<MatrixXd>(projected).householderQ() * MatrixXd::Identity(projected.rows(), nGuess);
        }
        //
        Index SubspaceLimit(const DavidsonOptions &options, const Index n, const Index nRoots, const Index nGuess,
                            const Index defaultLimit) {
            Index limit = options.maxSubspace > 0 ? options.maxSubspace : defaultLimit;
            if (options.memoryVectors > 0)
                limit = std::min(limit, options.memoryVectors);
            //Room for at least the Ritz vectors and one correction each
            limit = std::max(limit, std::max(nGuess, 2 * nRoots));
            return std::min(n, limit);
        }
        //
        //
    }
    //
    //
    DavidsonResult SymmetricDavidson(const Sigma &sigma,
                                     const VectorXd &diagonal,
                                     const MatrixXd &guess,
                                     const Index nRootsIn,
                                     const DavidsonOptions &options,
                                     const DH::Thread *thread) {
        const Index n = diagonal.size();
        const Index nRoots = std::min(nRootsIn, n);
        const Index maxSubspace = SubspaceLimit(options, n, nRoots, guess.cols(),
                                                std::max<Index>(4 * nRoots, 12));

        //Orthonormal basis of the subspace and A times it
        MatrixXd V = InitialSubspace(guess, options);
        MatrixXd S = sigma(V);

        DavidsonResult result;
        for (size_t iteration = 0; iteration < options.maxIterations; iteration++) {
            if (thread && thread->ShouldStop())
                return {};
            result.iterations = iteration + 1;

            const MatrixXd subspaceA = V.transpose() * S;
            const SelfAdjointEigenSolver<MatrixXd> eig(0.5 * (subspaceA + subspaceA.transpose()));
            const Index nFound = std::min(nRoots, V.cols());
            const VectorXd theta = eig.eigenvalues().head(nFound);
            const MatrixXd Y = eig.eigenvectors().leftCols(nFound);
            MatrixXd X = V * Y;
            MatrixXd SX = S * Y;
            const MatrixXd R = SX - X * theta.asDiagonal();

            result.eigenvalues = theta;
            result.imaginary = VectorXd::Zero(nFound);
            result.eigenvectors = X;
            result.residualNorms = R.colwise().norm().transpose();
            Progress::Report(Progress::ENERGY_PLOT, options.progressLabel, (double) iteration, theta(0));
            Progress::Report(Progress::CONVERGENCE_PLOT, options.residualLabel, (double) iteration,
                             result.residualNorms(0));

            //Diagonally preconditioned corrections of the unconverged roots
            std::vector<VectorXd> corrections;
            for (Index k = 0; k < nFound; k++) {
                if (result.residualNorms(k) < options.residualTolerance)
                    continue;
                corrections.push_back(Precondition(R.col(k), diagonal, theta(k)));
                if (options.project)
                    options.project(corrections.back());
            }
            if (corrections.empty()) {
                result.converged = nFound == nRoots;
                return result;
            }

            if (V.cols() + (Index) corrections.size() > maxSubspace) {
                V = std::move(X);
                S = std::move(SX);
            }

            const MatrixXd newV = OrthonormaliseCorrections(corrections, V);
            if (newV.cols() == 0) {
                result.converged = nFound == nRoots;
                return result;
            }
            Extend(V, S, newV, sigma);
        }
        return result;
    }
    //
    //
    DavidsonResult NonSymmetricDavidson(const Sigma &sigma,
                                        const VectorXd &diagonal,
                                        const MatrixXd &guess,
                                        const Index nRootsIn,
                                        const DavidsonOptions &options,
                                        const DH::Thread *thread) {
        const Index n = diagonal.size();
        const Index nRoots = std::min(nRootsIn, n);
        const Index maxSubspace = SubspaceLimit(options, n, nRoots, guess.cols(),
                                                std::max<Index>(4 * nRoots, nRoots + 12));

        MatrixXd V = InitialSubspace(guess, options);
        MatrixXd S = sigma(V);

        DavidsonResult result;
        for (size_t iteration = 0; iteration < options.maxIterations; iteration++) {
            if (thread && thread->ShouldStop())
                return {};
            result.iterations = iteration + 1;

            const MatrixXd G = V.transpose() * S;
            const EigenSolver<MatrixXd> eig(G);
            const VectorXcd values = eig.eigenvalues();
            const MatrixXcd vectors = eig.eigenvectors();

            //Candidates: above the lower bound, one member (positive imaginary part) of each conjugate pair, by
            //ascending real part
            auto IsComplex = [](const std::complex<double> z) {
                return std::abs(z.imag()) > 1e-8 * std::max(1.0, std::abs(z.real()));
            };
            std::vector<Index> order;
            for (Index k = 0; k < values.size(); k++)
                if (values(k).real() >= options.lowerBound && !(IsComplex(values(k)) && values(k).imag() < 0.0))
                    order.push_back(k);
            std::ranges::stable_sort(order, [&](Index a, Index b) { return values(a).real() < values(b).real(); });
            const Index nFound = std::min<Index>(nRoots, (Index) order.size());
            if (nFound == 0)
                return result;

            //Subspace eigenvectors of the real roots. The eigenvectors EigenSolver returns for a (nearly) degenerate
            //eigenvalue of a non-normal matrix are ill-conditioned and can be (nearly) parallel, so within each
            //cluster of degenerate real roots they are replaced by an orthonormal basis of the near null space of
            //G - theta I (its right singular vectors with the smallest singular values).
            std::vector<VectorXd> realY((size_t) nFound);
            for (Index k = 0; k < nFound;) {
                const std::complex<double> theta = values(order[k]);
                Index end = k + 1;
                if (!IsComplex(theta))
                    while (end < nFound && !IsComplex(values(order[end])) &&
                           std::abs(values(order[end]).real() - theta.real()) <
                           1e-8 * std::max(1.0, std::abs(theta.real())))
                        end++;
                if (end - k > 1) {
                    double mean = 0.0;
                    for (Index j = k; j < end; j++)
                        mean += values(order[j]).real() / (double) (end - k);
                    const MatrixXd shifted = G - mean * MatrixXd::Identity(G.rows(), G.cols());
                    const JacobiSVD<MatrixXd> svd(shifted, ComputeFullV);
                    for (Index j = k; j < end; j++)
                        realY[(size_t) j] = svd.matrixV().col(G.cols() - 1 - (j - k));
                } else if (!IsComplex(theta)) {
                    const VectorXcd y = vectors.col(order[k]);
                    VectorXd yr = y.real();
                    if (yr.norm() < 1e-8)
                        yr = y.imag();
                    realY[(size_t) k] = yr.normalized();
                }
                k = end;
            }

            //Subspace coefficients of the Ritz vectors: one column per real root, two (real and imaginary parts)
            //per complex pair
            std::vector<VectorXd> ritz;
            std::vector<VectorXd> corrections;
            result.eigenvalues.resize(nFound);
            result.imaginary.resize(nFound);
            result.eigenvectors.resize(n, nFound);
            result.residualNorms.resize(nFound);
            for (Index k = 0; k < nFound; k++) {
                const std::complex<double> theta = values(order[k]);
                const VectorXcd y = vectors.col(order[k]);
                result.eigenvalues(k) = theta.real();
                if (!IsComplex(theta)) {
                    const VectorXd &yr = realY[(size_t) k];
                    const VectorXd x = V * yr;
                    const VectorXd r = S * yr - theta.real() * x;
                    result.imaginary(k) = 0.0;
                    result.eigenvectors.col(k) = x;
                    result.residualNorms(k) = r.norm();
                    ritz.push_back(yr);
                    if (r.norm() >= options.residualTolerance)
                        corrections.push_back(Precondition(r, diagonal, theta.real()));
                } else {
                    //A x = theta x with x = xr + i xi: A xr = a xr - b xi and A xi = b xr + a xi
                    const double a = theta.real(), b = theta.imag();
                    const VectorXd yr = y.real(), yi = y.imag();
                    const VectorXd xr = V * yr, xi = V * yi;
                    const VectorXd rr = S * yr - (a * xr - b * xi);
                    const VectorXd ri = S * yi - (b * xr + a * xi);
                    const double residual = std::sqrt(rr.squaredNorm() + ri.squaredNorm());
                    result.imaginary(k) = b;
                    result.eigenvectors.col(k) = xr.normalized();
                    result.residualNorms(k) = residual;
                    ritz.push_back(yr);
                    ritz.push_back(yi);
                    if (residual >= options.residualTolerance) {
                        corrections.push_back(Precondition(rr, diagonal, a));
                        corrections.push_back(Precondition(ri, diagonal, a));
                    }
                }
            }
            if (options.project)
                for (VectorXd &t: corrections)
                    options.project(t);

            Progress::Report(Progress::ENERGY_PLOT, options.progressLabel, (double) iteration,
                             result.eigenvalues(0));
            Progress::Report(Progress::CONVERGENCE_PLOT, options.residualLabel, (double) iteration,
                             result.residualNorms.maxCoeff());

            if (corrections.empty()) {
                result.converged = nFound == nRoots;
                return result;
            }

            //Collapse onto the (orthonormalised) Ritz vectors. V is orthonormal, so orthonormalising their subspace
            //coefficients orthonormalises the vectors themselves.
            if (V.cols() + (Index) corrections.size() > maxSubspace) {
                MatrixXd Y(V.cols(), (Index) ritz.size());
                for (Index k = 0; k < Y.cols(); k++)
                    Y.col(k) = ritz[k];
                const Index nKeep = std::min(Y.cols(), Y.rows());
                const MatrixXd Q = HouseholderQR<MatrixXd>(Y).householderQ() * MatrixXd::Identity(Y.rows(), nKeep);
                V = V * Q;
                S = S * Q;
            }

            const MatrixXd newV = OrthonormaliseCorrections(corrections, V);
            if (newV.cols() == 0) {
                result.converged = nFound == nRoots && result.residualNorms.maxCoeff() < options.residualTolerance;
                return result;
            }
            Extend(V, S, newV, sigma);
        }
        return result;
    }
    //
    //
    void Biorthonormalise(MatrixXd &left, const MatrixXd &right, const VectorXd &eigenvalues,
                          const double degeneracyTolerance) {
        const Index nRoots = eigenvalues.size();
        Index start = 0;
        while (start < nRoots) {
            Index end = start + 1;
            while (end < nRoots && std::abs(eigenvalues(end) - eigenvalues(end - 1)) < degeneracyTolerance)
                end++;
            const Index size = end - start;
            const MatrixXd M = left.middleCols(start, size).transpose() * right.middleCols(start, size);
            //L <- L M^-T = (M^-1 L^T)^T, so that (L M^-T)^T R = M^-1 M = I
            const MatrixXd scaled = M.partialPivLu().solve(left.middleCols(start, size).transpose()).transpose();
            left.middleCols(start, size) = scaled;
            start = end;
        }
    }
    //
    //
}
