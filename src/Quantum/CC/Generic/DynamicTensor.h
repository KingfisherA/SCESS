#pragma once
#include <cstdint>
#include <vector>
//
#include <Eigen/Core>

//A dense tensor whose rank is only known at runtime, for the contractions of the generic CC(n) equations, which are
//generated when the calculation runs and so cannot use the compile-time Einsum. Elements are stored in column-major
//order (the first index fastest), as in Eigen, so a DynamicTensor of rank r can be viewed as an
//Eigen::TensorMap<Eigen::Tensor<double, r>>.
namespace SCESS::CC::Generic {
    //
    //
    using Index = Eigen::Index;
    //A label of a tensor index; indices with the same label are summed over in a contraction
    using Label = int;
    using Labels = std::vector<Label>;
    //
    class DynamicTensor {
    public:
        DynamicTensor() = default;

        explicit DynamicTensor(std::vector<Index> dimensions);

        [[nodiscard]] int Rank() const { return (int) mDims.size(); }
        [[nodiscard]] const std::vector<Index> &Dimensions() const { return mDims; }
        [[nodiscard]] Index Dimension(int i) const { return mDims[i]; }
        [[nodiscard]] Index Size() const { return (Index) mData.size(); }
        [[nodiscard]] double *Data() { return mData.data(); }
        [[nodiscard]] const double *Data() const { return mData.data(); }
        [[nodiscard]] Eigen::Map<Eigen::VectorXd> Vector() { return {mData.data(), Size()}; }
        [[nodiscard]] Eigen::Map<const Eigen::VectorXd> Vector() const { return {mData.data(), Size()}; }

        void SetZero();

        //Element at the multi-index idx
        [[nodiscard]] double &operator()(const Index *idx);
        [[nodiscard]] double operator()(const Index *idx) const;

    private:
        std::vector<Index> mDims;
        std::vector<double> mData;
    };
    //
    //result(j_0, j_1, ...) = t(i_0, i_1, ...) with output index k being input index perm[k]: as Eigen's shuffle
    DynamicTensor Permute(const DynamicTensor &t, const std::vector<int> &perm);
    //
    //dst += scale * Permute(src, perm)
    void AddPermuted(DynamicTensor &dst, const DynamicTensor &src, const std::vector<int> &perm, double scale);
    //
    /**
     * Contraction of a (labelled la) with b (labelled lb) over their shared labels, evaluated as one BLAS matrix
     * product after permuting the operands into matrix form. The result has the unshared labels of a (in their
     * order) then those of b, returned in labelsOut.
     */
    DynamicTensor Contract(const DynamicTensor &a, const Labels &la, const DynamicTensor &b, const Labels &lb,
                           Labels &labelsOut);
    //
    //The permutation taking a tensor labelled from to the order to (both permutations of the same labels)
    std::vector<int> PermutationBetween(const Labels &from, const Labels &to);
    //
    /**
     * The antisymmetrisation of a tensor indexed (holes..., particles...) with m of each: the sum over every
     * permutation of the hole indices and every permutation of the particle indices, with their parities
     */
    DynamicTensor Antisymmetrise(const DynamicTensor &t, int m);
    //
    //
}
