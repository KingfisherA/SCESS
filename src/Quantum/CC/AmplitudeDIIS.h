#pragma once
#include <vector>
//
#include <Eigen/Core>
#include <Eigen/LU>
#include <unsupported/Eigen/CXX11/Tensor>

//Direct inversion in the iterative subspace for the coupled cluster amplitude equations, shared by the closed-shell
//CCSD, CCSDT and CCSDTQ solvers and the generic CC(n) solver
namespace SCESS::CC {
    //
    //
    //DIIS over a flattened amplitude vector
    class AmplitudeDIIS {
    public:
        explicit AmplitudeDIIS(size_t maxVectors) : mMaxVectors(maxVectors) {
        }

        //Stores the amplitudes and their change in the last iteration, returning the extrapolated amplitudes
        Eigen::VectorXd Extrapolate(const Eigen::VectorXd &amplitudes, const Eigen::VectorXd &error) {
            mAmplitudes.push_back(amplitudes);
            mErrors.push_back(error);
            if (mErrors.size() > mMaxVectors) {
                mAmplitudes.erase(mAmplitudes.begin());
                mErrors.erase(mErrors.begin());
            }

            const Eigen::Index n = (Eigen::Index) mErrors.size();
            Eigen::MatrixXd B = Eigen::MatrixXd::Constant(n + 1, n + 1, -1.0);
            B(n, n) = 0.0;
            for (Eigen::Index i = 0; i < n; i++)
                for (Eigen::Index j = 0; j < n; j++)
                    B(i, j) = mErrors[i].dot(mErrors[j]);

            //Scale for the conditioning of the solve
            const double maxVal = B.topLeftCorner(n, n).cwiseAbs().maxCoeff();
            if (maxVal > 0.0)
                B.topLeftCorner(n, n) /= maxVal;

            Eigen::VectorXd rhs = Eigen::VectorXd::Zero(n + 1);
            rhs(n) = -1.0;
            const Eigen::VectorXd coefficients = B.fullPivLu().solve(rhs);

            Eigen::VectorXd result = Eigen::VectorXd::Zero(amplitudes.size());
            for (Eigen::Index i = 0; i < n; i++)
                result += coefficients(i) * mAmplitudes[i];
            return result;
        }

    private:
        size_t mMaxVectors;
        std::vector<Eigen::VectorXd> mAmplitudes, mErrors;
    };
    //
    //The elements of every tensor, one after the other
    template<class... Tensors>
    Eigen::VectorXd FlattenAmplitudes(const Tensors &... tensors) {
        Eigen::VectorXd v((Eigen::Index(tensors.size()) + ...));
        Eigen::Index offset = 0;
        ((v.segment(offset, tensors.size()) = Eigen::Map<const Eigen::VectorXd>(tensors.data(), tensors.size()),
          offset += tensors.size()), ...);
        return v;
    }
    //
    //The inverse of FlattenAmplitudes into tensors of the same sizes
    template<class... Tensors>
    void UnflattenAmplitudes(const Eigen::VectorXd &v, Tensors &... tensors) {
        Eigen::Index offset = 0;
        ((Eigen::Map<Eigen::VectorXd>(tensors.data(), tensors.size()) = v.segment(offset, tensors.size()),
          offset += tensors.size()), ...);
    }
    //
    //
}
