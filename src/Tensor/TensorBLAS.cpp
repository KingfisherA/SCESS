#include "TensorBLAS.h"
//
#include <limits>
#include <stdexcept>

#ifdef __APPLE__
#define ACCELERATE_NEW_LAPACK
#include <Accelerate/Accelerate.h>
#else
extern "C" void dgemm_(const char *transA, const char *transB, const int *m, const int *n, const int *k,
                       const double *alpha, const double *A, const int *lda, const double *B, const int *ldb,
                       const double *beta, double *C, const int *ldc);
#endif

//
//
namespace SCESS::Blas {
    //
    //
    void Gemm(bool transA, bool transB, std::ptrdiff_t m, std::ptrdiff_t n, std::ptrdiff_t k,
              double alpha, const double *A, std::ptrdiff_t lda, const double *B, std::ptrdiff_t ldb,
              double beta, double *C, std::ptrdiff_t ldc) {
        constexpr std::ptrdiff_t maxInt = std::numeric_limits<int>::max();
        if (m > maxInt || n > maxInt || k > maxInt || lda > maxInt || ldb > maxInt || ldc > maxInt)
            throw std::length_error("Blas::Gemm: a matrix dimension does not fit in a 32 bit BLAS integer");

#ifdef __APPLE__
        cblas_dgemm(CblasColMajor, transA ? CblasTrans : CblasNoTrans, transB ? CblasTrans : CblasNoTrans,
                    (__LAPACK_int) m, (__LAPACK_int) n, (__LAPACK_int) k, alpha, A, (__LAPACK_int) lda,
                    B, (__LAPACK_int) ldb, beta, C, (__LAPACK_int) ldc);
#else
        const char ta = transA ? 'T' : 'N', tb = transB ? 'T' : 'N';
        const int im = (int) m, in = (int) n, ik = (int) k, ilda = (int) lda, ildb = (int) ldb, ildc = (int) ldc;
        dgemm_(&ta, &tb, &im, &in, &ik, &alpha, A, &ilda, B, &ildb, &beta, C, &ildc);
#endif
    }
    //
    //
}
