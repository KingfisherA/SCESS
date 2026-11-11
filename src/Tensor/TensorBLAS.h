#pragma once

#include <cstddef>

//Column-major double precision matrix product on the platform BLAS (Accelerate on macOS), which is several times
//faster than Eigen's own kernels for large products. Implemented in QuantumSCESS so that code using the Tensor
//headers does not have to link the BLAS itself.
namespace SCESS::Blas {
    //
    //
    //C = alpha op(A) op(B) + beta C, where op(A) is m x k and op(B) is k x n. transA means A is stored k x m.
    void Gemm(bool transA, bool transB, std::ptrdiff_t m, std::ptrdiff_t n, std::ptrdiff_t k,
              double alpha, const double *A, std::ptrdiff_t lda, const double *B, std::ptrdiff_t ldb,
              double beta, double *C, std::ptrdiff_t ldc);
    //
    //
}
