#include <Quantum/Q_PCH.h>
//
#include <algorithm>
#include <fmt/format.h>
//
#include "Dahlia/Tools/Threading.h"
#include "Quantum/HF/HF.h"
#include "Quantum/Integrals/IntegralTransforms.h"
#include "Tensor/TensorEinsum.h"


//
//
namespace SCESS::HF {
    //
    using namespace Eigen;
    //
    namespace {
        using Tensor2 = Tensor<double, 2>;
        using Tensor4 = Tensor<double, 4>;

        enum {
            //Occupied orbitals
            I, J, K, L,
            //Virtual orbitals
            A, B, C
        };
    }
    //
    //
    MP2_Density MP2_RHF_UnrelaxedDensity(const HF_Wfn &wfn, const TEITensor &aoERI, const DH::Thread *thread,
                                         std::stringstream *console) {
        if (wfn.isUHF)
            throw std::invalid_argument("The MP2 density needs a closed-shell RHF reference");
        const Index o = std::ranges::count_if(wfn.Occ_Alpha, [](int n) { return n > 0; });
        const Index nMO = wfn.C_Alpha.cols(), v = nMO - o;
        const VectorXd &e = wfn.Ep_Alpha;

        //t_ij^ab = (ia|jb) / (e_i + e_j - e_a - e_b) and theta = 2 t_ij^ab - t_ij^ba
        const Tensor4 ovov = Integrals::Transforms::TransformTEI(aoERI, wfn.C_Alpha.leftCols(o),
                                                                 wfn.C_Alpha.rightCols(v), wfn.C_Alpha.leftCols(o),
                                                                 wfn.C_Alpha.rightCols(v));
        if (thread && thread->ShouldStop())
            return {};
        Tensor4 t(o, o, v, v);
        for (Index b = 0; b < v; b++)
            for (Index a = 0; a < v; a++)
                for (Index j = 0; j < o; j++)
                    for (Index i = 0; i < o; i++)
                        t(i, j, a, b) = ovov(i, a, j, b) / (e(i) + e(j) - e(o + a) - e(o + b));
        const Tensor4 theta = 2.0 * t - Einsum<Indices<I, J, A, B>, Indices<I, J, B, A> >(t);

        MP2_Density density;
        //E = sum_ijab theta_ij^ab (ia|jb)
        const Tensor4 iajb = Einsum<Indices<I, A, J, B>, Indices<I, J, A, B> >(ovov);
        const Tensor<double, 0> energy = (theta * iajb).sum();
        density.E_MP2 = energy();

        //D_ij = -sum_kab (t_ki^ab theta_kj^ab + t_kj^ab theta_ki^ab), D_ab = sum_ijc (t_ij^ca theta_ij^cb + ...)
        //(PySCF mp2._gamma1_intermediates and _make_rdm1)
        const Tensor2 doo = Einsum<Indices<K, I, A, B>, Indices<K, J, A, B>, Indices<I, J> >(t, theta);
        const Tensor2 dvv = Einsum<Indices<I, J, C, A>, Indices<I, J, C, B>, Indices<A, B> >(t, theta);
        const Map<const MatrixXd> Doo(doo.data(), o, o), Dvv(dvv.data(), v, v);
        density.gammaMO = MatrixXd::Zero(nMO, nMO);
        density.gammaMO.topLeftCorner(o, o) = -(Doo + Doo.transpose());
        density.gammaMO.topLeftCorner(o, o).diagonal().array() += 2.0;
        density.gammaMO.bottomRightCorner(v, v) = Dvv + Dvv.transpose();

        if (console)
            *console << fmt::format("MP2 unrelaxed density: E(MP2) = {:.12f}, {} occupied and {} virtual orbitals\n",
                                    density.E_MP2, o, v);
        return density;
    }
    //
    //
}
