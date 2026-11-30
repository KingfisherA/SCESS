#pragma once
#include <functional>
#include <vector>
#include <Eigen/Core>


namespace SCESS {
    class BasisSet;
}

//Values of the basis functions, orbitals and densities at arbitrary points (cube files and isosurfaces)
namespace SCESS::Properties {
    //
    //Evaluates the basis functions of a basis set at points, skipping every contracted function beyond the radius at
    //which all its primitives fall below a threshold. Immutable after construction, so one evaluator can be shared
    //by threads.
    class BasisGridEvaluator {
    public:
        explicit BasisGridEvaluator(const BasisSet &basis, double threshold = 1e-10);
        //
        //Number of basis functions of the orbitals and density matrices (solid harmonic where the basis set is)
        [[nodiscard]] Eigen::Index NumFunctions() const { return mNumFunctions; }
        //
        //points: 3 x n (bohr). Returns the n x NumFunctions() matrix of basis function values.
        [[nodiscard]] Eigen::MatrixXd Values(const Eigen::Matrix3Xd &points) const;
        //rho(r) = sum_mn phi_m(r) P_mn phi_n(r) at every point
        [[nodiscard]] Eigen::VectorXd Density(const Eigen::Matrix3Xd &points, const Eigen::MatrixXd &P) const;
        //n x (columns of C): the orbitals C (AO x MO) at every point
        [[nodiscard]] Eigen::MatrixXd Orbitals(const Eigen::Matrix3Xd &points, const Eigen::MatrixXd &C) const;
        //
        //Evaluates fn on blocks of the points in parallel (on the compute pool). fn maps the n_block x NumFunctions()
        //basis function values of a block to an n_block x m matrix; the blocks are stacked into the n x m result.
        [[nodiscard]] Eigen::MatrixXd EvaluateBlocked(const Eigen::Matrix3Xd &points,
                                                      const std::function<Eigen::MatrixXd(const Eigen::MatrixXd &)> &fn,
                                                      Eigen::Index blockSize = 2048) const;
        //Density and orbitals on many points, in parallel blocks
        [[nodiscard]] Eigen::VectorXd DensityBlocked(const Eigen::Matrix3Xd &points, const Eigen::MatrixXd &P) const;
        [[nodiscard]] Eigen::MatrixXd OrbitalsBlocked(const Eigen::Matrix3Xd &points, const Eigen::MatrixXd &C) const;

    private:
        struct Primitive {
            double coefficient, exponent;
            int lx, ly, lz;
        };
        struct Contracted {
            Eigen::Vector3d centre;
            double cutoffSquared;
            std::vector<Primitive> primitives;
        };
        std::vector<Contracted> mFunctions;
        //Cartesian CGFs to the basis functions (empty when they are the same)
        Eigen::MatrixXd mCartesianToSpherical;
        Eigen::Index mNumFunctions = 0;
    };
    //
    //
}
