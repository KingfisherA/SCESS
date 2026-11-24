#include "Quantum/CC/Generic/DynamicTensor.h"
//
#include <algorithm>
#include <numeric>
#include <stdexcept>
//
#include "Tensor/TensorBLAS.h"
#include "Tensor/TensorParallel.h"

namespace SCESS::CC::Generic {
    //
    //
    namespace {
        //Elements of the permutation and addition loops per parallel chunk
        constexpr Index CHUNK = Index(1) << 16;

        std::vector<Index> Strides(const std::vector<Index> &dims) {
            std::vector<Index> strides(dims.size());
            Index s = 1;
            for (size_t i = 0; i < dims.size(); i++) {
                strides[i] = s;
                s *= dims[i];
            }
            return strides;
        }

        //For every element of the output (dimensions dims, linear index n) fn(n, offset) with offset the linear
        //index in the input whose strides, in the order of the output indices, are inStrides
        template<class Fn>
        void ForEachPermuted(const std::vector<Index> &dims, const std::vector<Index> &inStrides, Fn &&fn) {
            const int rank = (int) dims.size();
            Index total = 1;
            for (Index d: dims)
                total *= d;
            if (total == 0)
                return;
            const size_t nChunks = (size_t) ((total + CHUNK - 1) / CHUNK);
            const auto chunk = [&](size_t c, int) {
                const Index first = (Index) c * CHUNK, last = std::min(total, first + CHUNK);
                //The multi-index of first and its input offset
                std::vector<Index> idx(rank);
                Index rem = first, offset = 0;
                for (int k = 0; k < rank; k++) {
                    idx[k] = rem % dims[k];
                    rem /= dims[k];
                    offset += idx[k] * inStrides[k];
                }
                for (Index n = first; n < last; n++) {
                    fn(n, offset);
                    //Odometer step
                    for (int k = 0; k < rank; k++) {
                        offset += inStrides[k];
                        if (++idx[k] < dims[k])
                            break;
                        offset -= idx[k] * inStrides[k];
                        idx[k] = 0;
                    }
                }
            };
            if (nChunks == 1)
                chunk(0, 0);
            else
                ParallelForDynamic(nChunks, chunk);
        }

        bool IsIdentity(const std::vector<int> &perm) {
            for (size_t i = 0; i < perm.size(); i++)
                if (perm[i] != (int) i)
                    return false;
            return true;
        }
    }
    //
    //
    DynamicTensor::DynamicTensor(std::vector<Index> dimensions) : mDims(std::move(dimensions)) {
        Index size = 1;
        for (Index d: mDims)
            size *= d;
        mData.assign((size_t) size, 0.0);
    }
    //
    void DynamicTensor::SetZero() { std::fill(mData.begin(), mData.end(), 0.0); }
    //
    double &DynamicTensor::operator()(const Index *idx) {
        Index offset = 0, stride = 1;
        for (size_t k = 0; k < mDims.size(); k++) {
            offset += idx[k] * stride;
            stride *= mDims[k];
        }
        return mData[(size_t) offset];
    }
    //
    double DynamicTensor::operator()(const Index *idx) const {
        return const_cast<DynamicTensor &>(*this)(idx);
    }
    //
    DynamicTensor Permute(const DynamicTensor &t, const std::vector<int> &perm) {
        if (IsIdentity(perm))
            return t;
        std::vector<Index> dims(perm.size());
        const std::vector<Index> strides = Strides(t.Dimensions());
        std::vector<Index> inStrides(perm.size());
        for (size_t k = 0; k < perm.size(); k++) {
            dims[k] = t.Dimension(perm[k]);
            inStrides[k] = strides[perm[k]];
        }
        DynamicTensor result(dims);
        const double *in = t.Data();
        double *out = result.Data();
        ForEachPermuted(dims, inStrides, [in, out](Index n, Index offset) { out[n] = in[offset]; });
        return result;
    }
    //
    void AddPermuted(DynamicTensor &dst, const DynamicTensor &src, const std::vector<int> &perm, double scale) {
        const std::vector<Index> strides = Strides(src.Dimensions());
        std::vector<Index> inStrides(perm.size());
        for (size_t k = 0; k < perm.size(); k++) {
            if (dst.Dimension((int) k) != src.Dimension(perm[k]))
                throw std::invalid_argument("AddPermuted: dimensions do not match");
            inStrides[k] = strides[perm[k]];
        }
        const double *in = src.Data();
        double *out = dst.Data();
        ForEachPermuted(dst.Dimensions(), inStrides,
                        [in, out, scale](Index n, Index offset) { out[n] += scale * in[offset]; });
    }
    //
    std::vector<int> PermutationBetween(const Labels &from, const Labels &to) {
        std::vector<int> perm(to.size());
        for (size_t k = 0; k < to.size(); k++) {
            const auto it = std::find(from.begin(), from.end(), to[k]);
            if (it == from.end())
                throw std::invalid_argument("PermutationBetween: label missing");
            perm[k] = (int) (it - from.begin());
        }
        return perm;
    }
    //
    DynamicTensor Contract(const DynamicTensor &a, const Labels &la, const DynamicTensor &b, const Labels &lb,
                           Labels &labelsOut) {
        Labels freeA, freeB, shared;
        for (Label l: la)
            (std::find(lb.begin(), lb.end(), l) == lb.end() ? freeA : shared).push_back(l);
        for (Label l: lb)
            if (std::find(la.begin(), la.end(), l) == la.end())
                freeB.push_back(l);

        //a as an M x K matrix and b as K x N, both column-major
        Labels aOrder = freeA, bOrder = shared;
        aOrder.insert(aOrder.end(), shared.begin(), shared.end());
        bOrder.insert(bOrder.end(), freeB.begin(), freeB.end());
        const DynamicTensor A = Permute(a, PermutationBetween(la, aOrder));
        const DynamicTensor B = Permute(b, PermutationBetween(lb, bOrder));

        Index M = 1, N = 1, K = 1;
        std::vector<Index> dims;
        for (size_t k = 0; k < freeA.size(); k++) {
            M *= A.Dimension((int) k);
            dims.push_back(A.Dimension((int) k));
        }
        for (size_t k = 0; k < shared.size(); k++)
            K *= B.Dimension((int) k);
        for (size_t k = 0; k < freeB.size(); k++) {
            N *= B.Dimension((int) (shared.size() + k));
            dims.push_back(B.Dimension((int) (shared.size() + k)));
        }

        DynamicTensor C(dims);
        labelsOut = freeA;
        labelsOut.insert(labelsOut.end(), freeB.begin(), freeB.end());
        if (M == 0 || N == 0)
            return C;
        if (K == 0)
            return C;
        Blas::Gemm(false, false, M, N, K, 1.0, A.Data(), M, B.Data(), K, 0.0, C.Data(), M);
        return C;
    }
    //
    DynamicTensor Antisymmetrise(const DynamicTensor &t, int m) {
        //The hole and particle antisymmetrisers commute, so they are applied one after the other: 2 m!
        //permutations rather than (m!)^2
        std::vector<int> sigma(m);
        std::iota(sigma.begin(), sigma.end(), 0);
        const auto parity = [](const std::vector<int> &p) {
            int inversions = 0;
            for (size_t i = 0; i < p.size(); i++)
                for (size_t j = i + 1; j < p.size(); j++)
                    inversions += p[i] > p[j];
            return inversions % 2 ? -1.0 : 1.0;
        };

        DynamicTensor holes(t.Dimensions());
        std::vector<int> perm(2 * m);
        do {
            for (int k = 0; k < m; k++) {
                perm[k] = sigma[k];
                perm[m + k] = m + k;
            }
            AddPermuted(holes, t, perm, parity(sigma));
        } while (std::next_permutation(sigma.begin(), sigma.end()));

        DynamicTensor result(t.Dimensions());
        std::iota(sigma.begin(), sigma.end(), 0);
        do {
            for (int k = 0; k < m; k++) {
                perm[k] = k;
                perm[m + k] = m + sigma[k];
            }
            AddPermuted(result, holes, perm, parity(sigma));
        } while (std::next_permutation(sigma.begin(), sigma.end()));
        return result;
    }
    //
    //
}
