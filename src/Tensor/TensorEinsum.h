#pragma once

#include "TensorBLAS.h"
#include "TensorOperations.h"
#include "TensorParallel.h"
#include <algorithm>
#include <array>
#include <type_traits>
#include <unsupported/Eigen/CXX11/Tensor>

//Compile-time Einstein summation over Eigen tensor expressions. Each operand is labelled by an Indices<...> list:
//  Einsum<Indices<I, J>, Indices<J, I> >(t)                         ij->ji       (shuffle)
//  Einsum<Indices<I, J, K>, Indices<K, I> >(t)                      ijk->ki      (reduction then shuffle)
//  Einsum<Indices<I, J>, Indices<J, K>, Indices<I, K> >(t1, t2)     ij,jk->ik    (contraction then shuffle)
//Labels shared by both operands of a contraction are summed over. A label repeated within one operand (a trace or
//diagonal) and a label kept in the output from both operands (a Hadamard product) are not supported.
//
//A shuffle or reduction (one operand) is an unevaluated Eigen expression. Like Eigen itself, plain tensors are
//referenced rather than copied, so a tensor operand must outlive the result; a temporary tensor is only safe within the
//same full expression.
//
//A contraction (two operands) is evaluated straight away into a new tensor on every hardware thread. Contractions
//large enough to be limited by arithmetic, rather than memory bandwidth, are evaluated as one BLAS matrix product,
//shuffling an operand or the result into matrix form when that is cheap; the others are evaluated by Eigen on the
//thread pool.
namespace SCESS {
    //
    //
#pragma region Index Arithmetic

    namespace EinsumDetail {
        template<std::size_t N>
        constexpr Idx Find(const std::array<Idx, N> &labels, Idx label) {
            for (Idx i = 0; i < static_cast<Idx>(N); ++i)
                if (labels[i] == label)
                    return i;
            return -1;
        }

        template<std::size_t N>
        constexpr bool HasRepeatedIndices(const std::array<Idx, N> &labels) {
            for (Idx i = 0; i < static_cast<Idx>(N); ++i)
                if (Find(labels, labels[i]) != i)
                    return true;
            return false;
        }

        //Number of labels of IndexA which also appear in IndexB
        template<class IndexA, class IndexB>
        constexpr std::size_t CountShared() {
            std::size_t n = 0;
            for (Idx label: IndexA::values)
                n += Find(IndexB::values, label) >= 0;
            return n;
        }

        //Labels (or their positions) of IndexA which do or do not also appear in IndexB, in IndexA order
        template<class IndexA, class IndexB, bool shared, bool positions = false>
        constexpr auto SelectIndices() {
            constexpr std::size_t nShared = CountShared<IndexA, IndexB>();
            std::array<Idx, shared ? nShared : IndexA::N - nShared> selected{};
            std::size_t p = 0;
            for (Idx a = 0; a < IndexA::N; ++a)
                if ((Find(IndexB::values, IndexA::values[a]) >= 0) == shared)
                    selected[p++] = positions ? a : IndexA::values[a];
            return selected;
        }

        template<std::size_t N, std::size_t M>
        constexpr std::array<Idx, N + M> Concat(const std::array<Idx, N> &first, const std::array<Idx, M> &second) {
            std::array<Idx, N + M> result{};
            for (std::size_t i = 0; i < N; ++i)
                result[i] = first[i];
            for (std::size_t i = 0; i < M; ++i)
                result[N + i] = second[i];
            return result;
        }

        //Eigen shuffle taking dimensions labelled `from` to the order `to`: output dimension k is input dimension
        //perm[k]. A label of `to` missing from `from` gives -1.
        template<std::size_t N, std::size_t M>
        constexpr std::array<Idx, M> Permutation(const std::array<Idx, N> &from, const std::array<Idx, M> &to) {
            std::array<Idx, M> perm{};
            for (std::size_t k = 0; k < M; ++k)
                perm[k] = Find(from, to[k]);
            return perm;
        }

        //True if `to` (free of repeated labels) is a rearrangement of exactly the labels of `from`
        template<std::size_t N, std::size_t M>
        constexpr bool IsPermutationOf(const std::array<Idx, N> &from, const std::array<Idx, M> &to) {
            if (N != M)
                return false;
            for (Idx p: Permutation(from, to))
                if (p < 0)
                    return false;
            return true;
        }

        template<std::size_t N>
        constexpr bool IsIdentity(const std::array<Idx, N> &perm) {
            for (std::size_t i = 0; i < N; ++i)
                if (perm[i] != static_cast<Idx>(i))
                    return false;
            return true;
        }

        //A shuffle which leaves the innermost (contiguous) dimension in place can copy whole contiguous runs
        template<std::size_t N>
        constexpr bool KeepsInnermostDim(const std::array<Idx, N> &perm, int layout) {
            if constexpr (N == 0)
                return true;
            else {
                const Idx inner = layout == Eigen::ColMajor ? 0 : static_cast<Idx>(N) - 1;
                return perm[inner] == inner;
            }
        }

        //Pairs {dimension of IndexA, dimension of IndexB} over the labels shared by both operands
        template<class IndexA, class IndexB>
        constexpr auto ContractionPairs() {
            std::array<IdxP, CountShared<IndexA, IndexB>()> pairs{};
            std::size_t p = 0;
            for (Idx a = 0; a < IndexA::N; ++a)
                if (const Idx b = Find(IndexB::values, IndexA::values[a]); b >= 0)
                    pairs[p++] = {a, b};
            return pairs;
        }

        template<class TensorType>
        constexpr int Rank = Eigen::internal::traits<std::remove_cvref_t<TensorType> >::NumDimensions;

        template<class TensorType>
        constexpr int Layout = Eigen::internal::traits<std::remove_cvref_t<TensorType> >::Layout;

        template<class TensorType>
        using Scalar = std::remove_const_t<typename Eigen::internal::traits<std::remove_cvref_t<TensorType> >::Scalar>;

        template<std::size_t N, std::size_t M>
        constexpr bool Equal(const std::array<Idx, N> &a, const std::array<Idx, M> &b) {
            if (N != M)
                return false;
            for (std::size_t i = 0; i < N; ++i)
                if (a[i] != b[i])
                    return false;
            return true;
        }

        //The labels of `labels` reordered as they appear in `order` (every label must be in `order`)
        template<std::size_t N, std::size_t M>
        constexpr std::array<Idx, N> InOrderOf(const std::array<Idx, N> &labels, const std::array<Idx, M> &order) {
            std::array<Idx, N> result{};
            std::size_t p = 0;
            for (Idx label: order)
                if (Find(labels, label) >= 0)
                    result[p++] = label;
            return result;
        }

        template<class T>
        struct IsPlainTensor : std::false_type {
        };

        template<class S, int R, int O, class I>
        struct IsPlainTensor<Eigen::Tensor<S, R, O, I> > : std::true_type {
        };

        //An Eigen tensor with contiguous storage: a plain tensor operand is used in place, any other expression
        //(a slice, for instance) is evaluated
        template<class TensorType>
        decltype(auto) Materialise(TensorType &&t) {
            if constexpr (IsPlainTensor<std::remove_cvref_t<TensorType> >::value)
                return static_cast<const std::remove_cvref_t<TensorType> &>(t);
            else
                return Evaluate(t);
        }

        //Product of the dimensions of t with the given labels
        template<std::size_t N, std::size_t M, class TensorType>
        Idx LabelSize(const TensorType &t, const std::array<Idx, N> &tLabels, const std::array<Idx, M> &labels) {
            Idx size = 1;
            for (Idx label: labels)
                size *= t.dimension(Find(tLabels, label));
            return size;
        }

        //One way of evaluating A_I B_J -> C_K as a matrix product: A as an M x K matrix (or its transpose), B as a
        //K x N matrix (or its transpose) and C as M x N or N x M, where M, N and K are groups of the free labels of A,
        //the free labels of B and the contracted labels. An operand whose labels cannot be grouped like that is
        //shuffled into a copy (copyA, copyB), as is the result if it is neither M x N nor N x M (shuffleOutput).
        template<class IndexI, class IndexJ, class IndexK, bool copyA_, bool copyB_>
        struct GemmPlan {
            static constexpr bool copyA = copyA_, copyB = copyB_;
            static constexpr auto FA = SelectIndices<IndexI, IndexJ, false>();
            static constexpr auto FB = SelectIndices<IndexJ, IndexI, false>();
            static constexpr auto KA = SelectIndices<IndexI, IndexJ, true>();
            static constexpr auto KB = SelectIndices<IndexJ, IndexI, true>();
            //The contracted labels follow an operand that is used in place
            static constexpr auto Korder = copyA && !copyB ? KB : KA;
            //A copied operand puts its free labels in the order of the result
            static constexpr auto FAused = copyA ? InOrderOf(FA, IndexK::values) : FA;
            static constexpr auto FBused = copyB ? InOrderOf(FB, IndexK::values) : FB;

            static constexpr bool aMK = Equal(IndexI::values, Concat(FA, Korder));
            static constexpr bool aKM = Equal(IndexI::values, Concat(Korder, FA));
            static constexpr bool bKN = Equal(IndexJ::values, Concat(Korder, FB));
            static constexpr bool bNK = Equal(IndexJ::values, Concat(FB, Korder));
            static constexpr bool valid = (copyA || aMK || aKM) && (copyB || bKN || bNK);
            static constexpr bool transA = !copyA && !aMK;
            static constexpr bool transB = !copyB && !bKN;
            static constexpr auto permA = Permutation(IndexI::values, Concat(FAused, Korder));
            static constexpr auto permB = Permutation(IndexJ::values, Concat(Korder, FBused));

            static constexpr auto MN = Concat(FAused, FBused);
            static constexpr bool outputMN = Equal(IndexK::values, MN);
            static constexpr bool outputNM = !outputMN && Equal(IndexK::values, Concat(FBused, FAused));
            static constexpr bool shuffleOutput = !outputMN && !outputNM;
            static constexpr auto permOutput = Permutation(MN, IndexK::values);
        };

        //Elements of scratch memory the plan needs beyond the operands and the result
        template<class Plan>
        Idx GemmScratch(Idx sizeA, Idx sizeB, Idx sizeC) {
            return (Plan::copyA ? sizeA : 0) + (Plan::copyB ? sizeB : 0) + (Plan::shuffleOutput ? sizeC : 0);
        }

        template<class Plan, class IndexI, class IndexJ, class IndexK, class TensorA, class TensorB>
        auto GemmContract(const TensorA &a, const TensorB &b) {
            constexpr int rank = IndexK::N;
            Eigen::Tensor<double, rank> result;
            {
                std::array<Idx, rank> dims{};
                for (std::size_t k = 0; k < rank; ++k) {
                    const Idx inA = Find(IndexI::values, IndexK::values[k]);
                    dims[k] = inA >= 0 ? a.dimension(inA) : b.dimension(Find(IndexJ::values, IndexK::values[k]));
                }
                result.resize(dims);
            }

            const Idx M = LabelSize(a, IndexI::values, Plan::FAused);
            const Idx N = LabelSize(b, IndexJ::values, Plan::FBused);
            const Idx K = LabelSize(a, IndexI::values, Plan::Korder);

            Eigen::Tensor<double, IndexI::N> copyA;
            Eigen::Tensor<double, IndexJ::N> copyB;
            if constexpr (Plan::copyA)
                copyA = Evaluate(a.shuffle(Plan::permA));
            if constexpr (Plan::copyB)
                copyB = Evaluate(b.shuffle(Plan::permB));
            const double *pA = Plan::copyA ? copyA.data() : a.data();
            const double *pB = Plan::copyB ? copyB.data() : b.data();
            const Idx lda = Plan::transA ? K : M;
            const Idx ldb = Plan::transB ? N : K;

            if constexpr (Plan::outputMN)
                Blas::Gemm(Plan::transA, Plan::transB, M, N, K, 1.0, pA, lda, pB, ldb, 0.0, result.data(), M);
            else if constexpr (Plan::outputNM)
                //C^T = op(B)^T op(A)^T
                Blas::Gemm(!Plan::transB, !Plan::transA, N, M, K, 1.0, pB, ldb, pA, lda, 0.0, result.data(), N);
            else {
                std::array<Idx, rank> mnDims{};
                for (std::size_t k = 0; k < rank; ++k)
                    mnDims[k] = result.dimension(Find(IndexK::values, Plan::MN[k]));
                Eigen::Tensor<double, rank> mn(mnDims);
                Blas::Gemm(Plan::transA, Plan::transB, M, N, K, 1.0, pA, lda, pB, ldb, 0.0, mn.data(), M);
                Parallel(result) = mn.shuffle(Plan::permOutput);
            }
            return result;
        }

        //Below these sizes a contraction is limited by memory bandwidth (or is too small to be worth the call) and
        //Eigen is as fast as the BLAS. Each element shuffled into a copy must save this many floating point operations
        //and the copies may use at most a quarter of the memory of the operands and result (or 64 MiB).
        constexpr Idx GEMM_MIN_CONTRACTED = 24;
        constexpr Idx GEMM_MIN_FREE = 4;
        constexpr double GEMM_MIN_FLOPS = 1e6;
        constexpr double GEMM_FLOPS_PER_COPIED_ELEMENT = 64.0;
        constexpr Idx GEMM_MIN_SCRATCH_LIMIT = Idx(8) << 20;
    }

#pragma endregion
    //
    //
#pragma region Shuffle & Reduction

    //Labels of IndexI missing from IndexJ are summed over, the remaining dimensions are shuffled into IndexJ order.
    //When IndexJ is a rearrangement of IndexI this is a pure shuffle, and when it is the same order the operand is
    //returned untouched (by reference for an lvalue).
    template<class IndexI, class IndexJ, class TensorType>
    decltype(auto) Einsum(TensorType &&t1) {
        using namespace EinsumDetail;
        static_assert(Rank<TensorType> == IndexI::N, "The rank of the tensor does not match IndexI");
        static_assert(!HasRepeatedIndices(IndexI::values) && !HasRepeatedIndices(IndexJ::values),
                      "Repeated indices within one operand (traces) are not supported by Einsum");

        constexpr auto reduced = SelectIndices<IndexI, IndexJ, false, true>();
        constexpr auto kept = SelectIndices<IndexI, IndexJ, true>();
        static_assert(IsPermutationOf(kept, IndexJ::values), "Every index of IndexJ must appear in IndexI");
        constexpr auto perm = Permutation(kept, IndexJ::values);

        if constexpr (reduced.size() > 0) {
            if constexpr (IsIdentity(perm))
                return t1.sum(reduced);
            else
                return t1.sum(reduced).shuffle(perm);
        } else if constexpr (!IsIdentity(perm))
            return t1.shuffle(perm);
        else if constexpr (std::is_lvalue_reference_v<TensorType>)
            return t1;
        else
            return std::remove_cvref_t<TensorType>(std::move(t1));
    }

#pragma endregion
    //
    //
#pragma region Contraction

    //The unevaluated Eigen expression of a contraction. Labels shared by IndexI and IndexJ are contracted; IndexK
    //orders the remaining labels. Eigen lays out a contraction as the free dimensions of its left operand followed by
    //those of its right operand, so the operands are swapped whenever that removes the output shuffle, or failing that
    //lets it keep the innermost dimension.
    template<class IndexI, class IndexJ, class IndexK, class TensorType1, class TensorType2>
    auto EinsumExpression(TensorType1 &&t1, TensorType2 &&t2) {
        using namespace EinsumDetail;
        static_assert(Rank<TensorType1> == IndexI::N, "The rank of the first tensor does not match IndexI");
        static_assert(Rank<TensorType2> == IndexJ::N, "The rank of the second tensor does not match IndexJ");
        static_assert(Layout<TensorType1> == Layout<TensorType2>, "Both tensors must have the same storage order");
        static_assert(!HasRepeatedIndices(IndexI::values) && !HasRepeatedIndices(IndexJ::values) &&
                      !HasRepeatedIndices(IndexK::values),
                      "Repeated indices within one operand (traces) are not supported by Einsum");

        constexpr auto freeI = SelectIndices<IndexI, IndexJ, false>();
        constexpr auto freeJ = SelectIndices<IndexJ, IndexI, false>();
        static_assert(IsPermutationOf(Concat(freeI, freeJ), IndexK::values),
                      "IndexK must contain exactly the indices which are not contracted");

        constexpr auto perm = Permutation(Concat(freeI, freeJ), IndexK::values);
        constexpr auto permSwapped = Permutation(Concat(freeJ, freeI), IndexK::values);
        constexpr int layout = Layout<TensorType1>;
        constexpr bool swap = !IsIdentity(perm) &&
                              (IsIdentity(permSwapped) ||
                               (KeepsInnermostDim(permSwapped, layout) && !KeepsInnermostDim(perm, layout)));

        if constexpr (swap) {
            auto contraction = t2.contract(t1, ContractionPairs<IndexJ, IndexI>());
            if constexpr (IsIdentity(permSwapped))
                return contraction;
            else
                return contraction.shuffle(permSwapped);
        } else {
            auto contraction = t1.contract(t2, ContractionPairs<IndexI, IndexJ>());
            if constexpr (IsIdentity(perm))
                return contraction;
            else
                return contraction.shuffle(perm);
        }
    }
    //
    //Labels shared by IndexI and IndexJ are contracted; IndexK orders the remaining labels. Evaluated into a new
    //tensor as a BLAS matrix product or, when that would not be faster, by Eigen on the thread pool.
    template<class IndexI, class IndexJ, class IndexK, class TensorType1, class TensorType2>
    auto Einsum(TensorType1 &&t1, TensorType2 &&t2) {
        using namespace EinsumDetail;
        using Result = Eigen::Tensor<Scalar<TensorType1>, IndexK::N, Layout<TensorType1> >;

        if constexpr (std::is_same_v<Scalar<TensorType1>, double> && std::is_same_v<Scalar<TensorType2>, double> &&
                      Layout<TensorType1> == Eigen::ColMajor && IndexK::N > 0) {
            using P0 = GemmPlan<IndexI, IndexJ, IndexK, false, false>;
            using P1 = GemmPlan<IndexI, IndexJ, IndexK, true, false>;
            using P2 = GemmPlan<IndexI, IndexJ, IndexK, false, true>;
            using P3 = GemmPlan<IndexI, IndexJ, IndexK, true, true>;

            const auto &a = Materialise(t1);
            const auto &b = Materialise(t2);
            const Idx M = LabelSize(a, IndexI::values, P0::FA);
            const Idx N = LabelSize(b, IndexJ::values, P0::FB);
            const Idx K = LabelSize(a, IndexI::values, P0::KA);
            const Idx sizeA = a.size(), sizeB = b.size(), sizeC = M * N;

            //The valid plan with the least scratch memory
            int best = -1;
            Idx bestScratch = 0;
            auto Consider = [&](int plan, bool valid, Idx scratch) {
                if (valid && (best < 0 || scratch < bestScratch)) {
                    best = plan;
                    bestScratch = scratch;
                }
            };
            Consider(0, P0::valid, GemmScratch<P0>(sizeA, sizeB, sizeC));
            Consider(1, P1::valid, GemmScratch<P1>(sizeA, sizeB, sizeC));
            Consider(2, P2::valid, GemmScratch<P2>(sizeA, sizeB, sizeC));
            Consider(3, P3::valid, GemmScratch<P3>(sizeA, sizeB, sizeC));

            const double flops = 2.0 * (double) M * (double) N * (double) K;
            const bool useBlas = K >= GEMM_MIN_CONTRACTED && M >= GEMM_MIN_FREE && N >= GEMM_MIN_FREE &&
                                 flops >= GEMM_MIN_FLOPS &&
                                 flops >= GEMM_FLOPS_PER_COPIED_ELEMENT * (double) bestScratch &&
                                 bestScratch <= std::max(GEMM_MIN_SCRATCH_LIMIT, (sizeA + sizeB + sizeC) / 4);
            if (useBlas) {
                switch (best) {
                    case 0:
                        if constexpr (P0::valid)
                            return GemmContract<P0, IndexI, IndexJ, IndexK>(a, b);
                        break;
                    case 1:
                        if constexpr (P1::valid)
                            return GemmContract<P1, IndexI, IndexJ, IndexK>(a, b);
                        break;
                    case 2:
                        if constexpr (P2::valid)
                            return GemmContract<P2, IndexI, IndexJ, IndexK>(a, b);
                        break;
                    default:
                        return GemmContract<P3, IndexI, IndexJ, IndexK>(a, b);
                }
            }
            return Result(Evaluate(EinsumExpression<IndexI, IndexJ, IndexK>(a, b)));
        } else
            return Result(Evaluate(EinsumExpression<IndexI, IndexJ, IndexK>(t1, t2)));
    }

#pragma endregion
    //
    //
}
