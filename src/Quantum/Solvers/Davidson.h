#pragma once
#include <functional>
#include <limits>
#include <string_view>
#include <Eigen/Core>


namespace DH {
    class Thread;
}

//Iterative eigensolvers for the lowest eigenpairs of large matrices known only through their products with vectors:
//the CI and CIS Hamiltonians (real symmetric) and the EOM-CC similarity transformed Hamiltonian (real non-symmetric)
namespace SCESS::Solvers {
    //
    //Computes A x for a block of column vectors x
    using Sigma = std::function<Eigen::MatrixXd(const Eigen::MatrixXd &)>;
    //
    struct DavidsonOptions {
        //Convergence on the norm of every residual A x - e x
        double residualTolerance = 1e-7;
        size_t maxIterations = 200;
        //The subspace collapses onto the current Ritz vectors when it would exceed this size. 0 chooses
        //max(4 nRoots, 12) (symmetric) or max(4 nRoots, nRoots + 12) (non-symmetric)
        Eigen::Index maxSubspace = 0;
        //A hard cap on the subspace size from the memory available for the vectors (0: no cap)
        Eigen::Index memoryVectors = 0;
        //Ritz values below this are ignored (spurious roots of the non-symmetric problem)
        double lowerBound = -std::numeric_limits<double>::infinity();
        //Series of the live progress plots: the lowest Ritz value and the residual norm
        std::string_view progressLabel = "E(CI)";
        std::string_view residualLabel = "|r| (ground state)";
        //Optional projector applied to the guess and every correction, keeping the subspace inside a symmetry
        //sector (e.g. the pair symmetry of EOM-CC doubles)
        std::function<void(Eigen::Ref<Eigen::VectorXd>)> project;
    };
    //
    struct DavidsonResult {
        //Lowest eigenvalues in ascending order (the real parts for the non-symmetric solver)
        Eigen::VectorXd eigenvalues;
        //Imaginary parts of the eigenvalues (non-symmetric solver only; non-zero for a complex conjugate pair, whose
        //eigenvector is then the normalised real part)
        Eigen::VectorXd imaginary;
        //One normalised column per eigenvalue
        Eigen::MatrixXd eigenvectors;
        Eigen::VectorXd residualNorms;
        bool converged = false;
        size_t iterations = 0;
    };
    //
    /**
     * Lowest eigenpairs of a real symmetric matrix (Davidson's method with the diagonal preconditioner)
     * @param sigma Computes A x for a block of column vectors x
     * @param diagonal The diagonal of A
     * @param guess Initial vectors, at least nRoots columns
     * @param nRoots The number of eigenpairs
     */
    DavidsonResult SymmetricDavidson(const Sigma &sigma,
                                     const Eigen::VectorXd &diagonal,
                                     const Eigen::MatrixXd &guess,
                                     Eigen::Index nRoots,
                                     const DavidsonOptions &options = {},
                                     const DH::Thread *thread = nullptr);
    //
    /**
     * Lowest (by real part) right eigenpairs of a real non-symmetric matrix (non-symmetric Davidson with the diagonal
     * preconditioner). Left eigenvectors follow from running it again with the transposed products, then
     * Biorthonormalise. A complex conjugate pair of Ritz values takes one root, reported by its real part, with its
     * residual on the real invariant subspace of the pair; it converges only if the matrix has such a pair.
     * @param sigma Computes A x for a block of column vectors x
     * @param diagonal The diagonal of A
     * @param guess Initial vectors, at least nRoots columns
     * @param nRoots The number of eigenpairs
     */
    DavidsonResult NonSymmetricDavidson(const Sigma &sigma,
                                        const Eigen::VectorXd &diagonal,
                                        const Eigen::MatrixXd &guess,
                                        Eigen::Index nRoots,
                                        const DavidsonOptions &options = {},
                                        const DH::Thread *thread = nullptr);
    //
    //Scales the left eigenvectors so that L^T R = I. Left and right vectors of different eigenvalues are already
    //biorthogonal; within each cluster of degenerate eigenvalues (sorted ascending, |de| < degeneracyTolerance) the
    //left vectors are recombined, L <- L (L^T R)^-T.
    void Biorthonormalise(Eigen::MatrixXd &left,
                          const Eigen::MatrixXd &right,
                          const Eigen::VectorXd &eigenvalues,
                          double degeneracyTolerance = 1e-6);
    //
    //
}
