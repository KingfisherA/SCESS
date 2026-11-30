#include "GridEvaluator.h"
//
#include <algorithm>
#include <cmath>
//
#include "Quantum/Basis/BasisSet.h"
#include "Quantum/Basis/CGF.h"
#include "Tensor/TensorParallel.h"


//
//
namespace SCESS::Properties {
    //
    using namespace Eigen;
    //
    namespace {
        //x^n for the small non-negative n of Cartesian Gaussians
        inline double IntPow(const double x, const int n) {
            double result = 1.0;
            for (int i = 0; i < n; i++)
                result *= x;
            return result;
        }
    }
    //
    //
    BasisGridEvaluator::BasisGridEvaluator(const BasisSet &basis, const double threshold) {
        const double logThreshold = std::log(threshold);
        for (const CGF &cgf: basis.GetCGFs()) {
            Contracted f;
            f.centre = cgf.GetPos();
            double cutoff = 0.0;
            for (const PGF &g: cgf.GetGaussians()) {
                const Primitive p{g.mCoeff * g.mNorm, g.mExponent, g.mAngular[0], g.mAngular[1], g.mAngular[2]};
                f.primitives.push_back(p);
                //|c| r^l exp(-a r^2) < threshold beyond r: iterate r^2 = (ln|c| + l ln r - ln threshold) / a
                const int l = p.lx + p.ly + p.lz;
                const double logC = std::log(std::max(std::abs(p.coefficient), 1e-300));
                double r = 1.0;
                for (int iteration = 0; iteration < 8; iteration++)
                    r = std::sqrt(std::max(0.0, logC + l * std::log(std::max(r, 1.0)) - logThreshold) / p.exponent);
                cutoff = std::max(cutoff, r);
            }
            f.cutoffSquared = cutoff * cutoff;
            mFunctions.push_back(std::move(f));
        }
        if (basis.HasShells()) {
            mCartesianToSpherical = basis.CartesianToSpherical();
            mNumFunctions = mCartesianToSpherical.cols();
        } else
            mNumFunctions = (Index) mFunctions.size();
    }
    //
    MatrixXd BasisGridEvaluator::Values(const Matrix3Xd &points) const {
        const Index n = points.cols();
        MatrixXd cartesian = MatrixXd::Zero(n, (Index) mFunctions.size());
        for (Index c = 0; c < (Index) mFunctions.size(); c++) {
            const Contracted &f = mFunctions[(size_t) c];
            for (Index i = 0; i < n; i++) {
                const Vector3d d = points.col(i) - f.centre;
                const double r2 = d.squaredNorm();
                if (r2 > f.cutoffSquared)
                    continue;
                double value = 0.0;
                for (const Primitive &p: f.primitives)
                    value += p.coefficient * IntPow(d.x(), p.lx) * IntPow(d.y(), p.ly) * IntPow(d.z(), p.lz) *
                            std::exp(-p.exponent * r2);
                cartesian(i, c) = value;
            }
        }
        if (mCartesianToSpherical.size() == 0)
            return cartesian;
        return cartesian * mCartesianToSpherical;
    }
    //
    VectorXd BasisGridEvaluator::Density(const Matrix3Xd &points, const MatrixXd &P) const {
        const MatrixXd phi = Values(points);
        return (phi * P).cwiseProduct(phi).rowwise().sum();
    }
    //
    MatrixXd BasisGridEvaluator::Orbitals(const Matrix3Xd &points, const MatrixXd &C) const {
        return Values(points) * C;
    }
    //
    MatrixXd BasisGridEvaluator::EvaluateBlocked(const Matrix3Xd &points,
                                                 const std::function<MatrixXd(const MatrixXd &)> &fn,
                                                 const Index blockSize) const {
        const Index n = points.cols();
        const Index nBlocks = (n + blockSize - 1) / blockSize;
        std::vector<MatrixXd> blocks((size_t) nBlocks);
        ParallelForDynamic((size_t) nBlocks, [&](size_t b, int) {
            const Index start = (Index) b * blockSize;
            const Index size = std::min(blockSize, n - start);
            blocks[b] = fn(Values(points.middleCols(start, size)));
        });
        if (nBlocks == 0)
            return {};
        MatrixXd result(n, blocks[0].cols());
        for (Index b = 0; b < nBlocks; b++)
            result.middleRows(b * blockSize, blocks[(size_t) b].rows()) = blocks[(size_t) b];
        return result;
    }
    //
    VectorXd BasisGridEvaluator::DensityBlocked(const Matrix3Xd &points, const MatrixXd &P) const {
        if (points.cols() == 0)
            return {};
        return EvaluateBlocked(points, [&P](const MatrixXd &phi) {
            return MatrixXd((phi * P).cwiseProduct(phi).rowwise().sum());
        }).col(0);
    }
    //
    MatrixXd BasisGridEvaluator::OrbitalsBlocked(const Matrix3Xd &points, const MatrixXd &C) const {
        return EvaluateBlocked(points, [&C](const MatrixXd &phi) { return MatrixXd(phi * C); });
    }
    //
    //
}
