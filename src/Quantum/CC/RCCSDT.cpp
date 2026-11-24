#include <Quantum/Q_PCH.h>
//
#include "Dahlia/Tools/Threading.h"
//
#include <cfloat>

#include "Quantum/CC/AmplitudeDIIS.h"
#include "Quantum/CC/CC.h"
#include "Quantum/HF/HF.h"
#include "Quantum/Integrals/IntegralTransforms.h"
#include "Tensor/TensorEinsum.h"
#include "Tensor/TensorSlice.h"
#include "Utilities/Profiler.h"
#include "Utilities/Progress.h"

//Closed-shell CCSDT in spatial orbitals: a port of PySCF's rccsdt (update_t1_fock_eris, intermediates_t1t2,
//compute_r1r2, intermediates_t3) and of the full T3 functions of rccsdt_highm (r1r2_add_t3_,
//intermediates_t3_add_t3, compute_r3, update_amps_rccsdt_), from which the einsum strings in the comments are taken.
//The equations are those of Matthews and Stanton, J. Chem. Phys. 142, 064108 (2015), with the T1 amplitudes absorbed
//into the Fock matrix and integrals. The permutation helpers of PySCF's lib/ccsdt/rccsdt.c are written as sums of
//index permutations.
namespace SCESS::CC {
    using namespace Eigen;
    //
    //
    namespace {
        using Tensor2 = Tensor<double, 2>;
        using Tensor4 = Tensor<double, 4>;
        using Tensor6 = Tensor<double, 6>;
        using Tensor8 = Tensor<double, 8>;

        enum {
            //Occupied orbitals
            I, J, K, L, M, N,
            //Virtual orbitals
            A, B, C, D, E, F,
            //Any orbital
            P, Q
        };

        TensorSliceIndices SliceRanges(Index nOcc, Index nVirt) {
            return {
                {I, {0, nOcc}}, {J, {0, nOcc}}, {K, {0, nOcc}}, {L, {0, nOcc}}, {M, {0, nOcc}}, {N, {0, nOcc}},
                {A, {nOcc, nVirt}}, {B, {nOcc, nVirt}}, {C, {nOcc, nVirt}}, {D, {nOcc, nVirt}}, {E, {nOcc, nVirt}},
                {F, {nOcc, nVirt}},
                {P, {0, nOcc + nVirt}}, {Q, {0, nOcc + nVirt}}
            };
        }

        //The Fock matrix and the physicists' integrals <pq|rs> dressed by the T1 amplitudes, in the blocks the
        //equations use, e.g. ovvo(l, a, d, i) = <la|di>
        struct DressedBlocks {
            Tensor2 foo, fov, fvo, fvv;
            Tensor4 oooo, ooov, oovo, oovv, ovov, ovvo, ovvv, vooo, vovv, vvoo, vvvo, vvvv;
        };

        //update_xy, update_fock and update_eris. With x = 1 - t1^T (virtual-occupied block) and y = 1 + t1
        //(occupied-virtual block) the dressed integrals are (pq|rs)~ = sum x_pt y_qu x_rv y_sw (tu|vw), the
        //transformation of the integrals by x^T and y^T, and the dressed Fock matrix is x f' y^T with
        //f'_rs = f_rs + 2 (rs|ia) t_ia - (ra|is) t_ia.
        DressedBlocks T1Dress(const RCCSDT_Integrals &ints, const Tensor2 &t1) {
            SCESS_PROFILE_SCOPE("RCCSDT/T1 dressing");
            const Index o = ints.nOcc, v = ints.nVirt, n = o + v;
            const TensorSliceIndices idxs = SliceRanges(o, v);
            const Map<const MatrixXd> t1Matrix(t1.data(), o, v);

            MatrixXd x = MatrixXd::Identity(n, n), y = MatrixXd::Identity(n, n);
            x.block(o, 0, v, o) -= t1Matrix.transpose();
            y.block(0, o, o, v) += t1Matrix;

            //risa,ia->rs and rias,ia->rs with <ri|sa> = (rs|ia) and <ri|as> = (ra|is)
            const Tensor4 pqia = Evaluate(Slice<Indices<P, Q, I, A> >(idxs, ints.chem));
            const Tensor4 paiq = Evaluate(Slice<Indices<P, A, I, Q> >(idxs, ints.chem));
            const Tensor2 coulomb = Einsum<Indices<P, Q, I, A>, Indices<I, A>, Indices<P, Q> >(pqia, t1);
            const Tensor2 exchange = Einsum<Indices<P, A, I, Q>, Indices<I, A>, Indices<P, Q> >(paiq, t1);
            MatrixXd fock = ints.fock;
            fock += 2.0 * Map<const MatrixXd>(coulomb.data(), n, n) - Map<const MatrixXd>(exchange.data(), n, n);
            const MatrixXd dressedFock = x * fock * y.transpose();

            //<pr|qs>~ indexed (p, r, q, s)
            const MatrixXd xT = x.transpose(), yT = y.transpose();
            const Tensor4 eris = Integrals::Transforms::TransformTEI(ints.chem, xT, yT, xT, yT, true);

            DressedBlocks blocks;
            const Tensor2 f = MatrixToTensor(dressedFock);
            blocks.foo = Evaluate(Slice<Indices<I, J> >(idxs, f));
            blocks.fov = Evaluate(Slice<Indices<I, A> >(idxs, f));
            blocks.fvo = Evaluate(Slice<Indices<A, I> >(idxs, f));
            blocks.fvv = Evaluate(Slice<Indices<A, B> >(idxs, f));

            blocks.oooo = Evaluate(Slice<Indices<I, J, K, L> >(idxs, eris));
            blocks.ooov = Evaluate(Slice<Indices<I, J, K, A> >(idxs, eris));
            blocks.oovo = Evaluate(Slice<Indices<I, J, A, K> >(idxs, eris));
            blocks.oovv = Evaluate(Slice<Indices<I, J, A, B> >(idxs, eris));
            blocks.ovov = Evaluate(Slice<Indices<I, A, J, B> >(idxs, eris));
            blocks.ovvo = Evaluate(Slice<Indices<I, A, B, J> >(idxs, eris));
            blocks.ovvv = Evaluate(Slice<Indices<I, A, B, C> >(idxs, eris));
            blocks.vooo = Evaluate(Slice<Indices<A, I, J, K> >(idxs, eris));
            blocks.vovv = Evaluate(Slice<Indices<A, I, B, C> >(idxs, eris));
            blocks.vvoo = Evaluate(Slice<Indices<A, B, I, J> >(idxs, eris));
            blocks.vvvo = Evaluate(Slice<Indices<A, B, C, I> >(idxs, eris));
            blocks.vvvv = Evaluate(Slice<Indices<A, B, C, D> >(idxs, eris));
            return blocks;
        }

        //-- Permutations of the T3 indices (lib/ccsdt/rccsdt.c) --

        //t(i, j, k, X, Y, Z) taken to the positions (i, j, k, a, b, c), so that Perm<B, C, A>(t)(i, j, k, a, b, c) =
        //t(i, j, k, b, c, a), PySCF's "ijkbca"
        template<Idx X, Idx Y, Idx Z>
        auto Perm(const Tensor6 &t) {
            return Einsum<Indices<I, J, K, X, Y, Z>, Indices<I, J, K, A, B, C> >(t);
        }

        //"P3_full": abc + acb + bac + bca + cab + cba
        Tensor6 SpinSumFull(const Tensor6 &t) {
            return Evaluate(t + Perm<A, C, B>(t) + Perm<B, A, C>(t) + Perm<B, C, A>(t) + Perm<C, A, B>(t) +
                            Perm<C, B, A>(t));
        }

        //"P3_422": 4 abc - 2 acb - 2 bac + bca + cab - 2 cba
        Tensor6 SpinSum422(const Tensor6 &t) {
            return Evaluate(4.0 * t - 2.0 * Perm<A, C, B>(t) - 2.0 * Perm<B, A, C>(t) + Perm<B, C, A>(t) +
                            Perm<C, A, B>(t) - 2.0 * Perm<C, B, A>(t));
        }

        //"P3_201": 2 abc - bac - cba
        Tensor6 SpinSum201(const Tensor6 &t) {
            return Evaluate(2.0 * t - Perm<B, A, C>(t) - Perm<C, B, A>(t));
        }

        //t3_perm_symmetrize_inplace_: ijkabc + ikjacb + jikbac + jkibca + kijcab + kjicba
        Tensor6 PermSymmetrise(const Tensor6 &t) {
            using Out = Indices<I, J, K, A, B, C>;
            return Evaluate(t + Einsum<Indices<I, K, J, A, C, B>, Out>(t) + Einsum<Indices<J, I, K, B, A, C>, Out>(t) +
                            Einsum<Indices<J, K, I, B, C, A>, Out>(t) + Einsum<Indices<K, I, J, C, A, B>, Out>(t) +
                            Einsum<Indices<K, J, I, C, B, A>, Out>(t));
        }

        //purify_tamps_: zero the amplitudes with three equal occupied or three equal virtual indices
        void Purify(Tensor6 &r) {
            const Index o = r.dimension(0), v = r.dimension(3);
            for (Index i = 0; i < o; i++)
                for (Index c = 0; c < v; c++)
                    for (Index b = 0; b < v; b++)
                        for (Index a = 0; a < v; a++)
                            r(i, i, i, a, b, c) = 0.0;
            for (Index a = 0; a < v; a++)
                for (Index k = 0; k < o; k++)
                    for (Index j = 0; j < o; j++)
                        for (Index i = 0; i < o; i++)
                            r(i, j, k, a, a, a) = 0.0;
        }

        //-- Permutations of the T4 indices (lib/ccsdt/rccsdtq.c) --

        //t4 with its virtual indices x and y (0 to 3) exchanged
        Tensor8 SwapVirtual(const Tensor8 &t, int x, int y) {
            std::array<Index, 8> perm = {0, 1, 2, 3, 4, 5, 6, 7};
            std::swap(perm[4 + x], perm[4 + y]);
            return Evaluate(t.shuffle(perm));
        }

        //The spin summations "P4_full", "P4_201", "P4_442" and "P4_444",
        //P(A) = (p7 + p8 P_cd) (p4 + p5 P_bc + p6 P_bd) (p0 + p1 P_ab + p2 P_ac + p3 P_ad) A
        enum class SpinSum4 { Full, P201, P442, P444 };

        Tensor8 SpinSum(const Tensor8 &t, SpinSum4 pattern) {
            static constexpr double coefficients[4][9] = {
                {1, 1, 1, 1, 1, 1, 1, 1, 1},
                {2, -1, -1, -1, 1, 0, 0, 1, 0},
                {2, -1, -1, -1, 2, -1, -1, 1, 0},
                {2, -1, -1, -1, 2, -1, -1, 2, -1}
            };
            const double *p = coefficients[(int) pattern];
            Tensor8 x = Evaluate(p[0] * t + p[1] * SwapVirtual(t, 0, 1) + p[2] * SwapVirtual(t, 0, 2) +
                                 p[3] * SwapVirtual(t, 0, 3));
            if (p[5] != 0.0 || p[6] != 0.0 || p[4] != 1.0)
                x = Evaluate(p[4] * x + p[5] * SwapVirtual(x, 1, 2) + p[6] * SwapVirtual(x, 1, 3));
            if (p[8] != 0.0 || p[7] != 1.0)
                x = Evaluate(p[7] * x + p[8] * SwapVirtual(x, 2, 3));
            return x;
        }

        //t4_perm_symmetrize_inplace_: the sum over the 24 simultaneous permutations of the occupied and virtual
        //indices
        Tensor8 PermSymmetrise(const Tensor8 &t) {
            Tensor8 sum(t.dimensions());
            sum.setZero();
            std::array<Index, 4> perm = {0, 1, 2, 3};
            do {
                const std::array<Index, 8> shuffle = {perm[0], perm[1], perm[2], perm[3],
                                                      4 + perm[0], 4 + perm[1], 4 + perm[2], 4 + perm[3]};
                Parallel(sum) += t.shuffle(shuffle);
            } while (std::next_permutation(perm.begin(), perm.end()));
            return sum;
        }

        //Omega(A): the sum of A over the 6 exchanges of two virtual indices
        Tensor8 Omega(const Tensor8 &t) {
            return Evaluate(SwapVirtual(t, 0, 1) + SwapVirtual(t, 0, 2) + SwapVirtual(t, 0, 3) +
                            SwapVirtual(t, 1, 2) + SwapVirtual(t, 1, 3) + SwapVirtual(t, 2, 3));
        }

        //t4_project_1_minus_p4_p31_inplace_: removes the redundancy of the non-orthogonally spin-adapted T4,
        //(2 Omega^2 + 19 Omega + 48) (Omega - 2) (Omega - 6) A / 576
        Tensor8 ProjectT4(const Tensor8 &t) {
            const Tensor8 x1 = Evaluate(Omega(t) - 6.0 * t);
            const Tensor8 x2 = Evaluate(Omega(x1) - 2.0 * x1);
            const Tensor8 x3 = Omega(x2);
            const Tensor8 x4 = Omega(x3);
            return Evaluate((2.0 * x4 + 19.0 * x3 + 48.0 * x2) / 576.0);
        }

        //purify_tamps_ for T4: zero the amplitudes with three equal occupied or three equal virtual indices
        void Purify(Tensor8 &r) {
            const Index o = r.dimension(0), v = r.dimension(4);
            const auto threeEqual = [](Index p, Index q, Index s, Index t) {
                return (p == q && q == s) || (p == q && q == t) || (p == s && s == t) || (q == s && s == t);
            };
            ParallelForDynamic((size_t) v, [&](size_t item, int) {
                const Index d = (Index) item;
                for (Index c = 0; c < v; c++)
                    for (Index b = 0; b < v; b++)
                        for (Index a = 0; a < v; a++) {
                            const bool virtualEqual = threeEqual(a, b, c, d);
                            for (Index l = 0; l < o; l++)
                                for (Index k = 0; k < o; k++)
                                    for (Index j = 0; j < o; j++)
                                        for (Index i = 0; i < o; i++)
                                            if (virtualEqual || threeEqual(i, j, k, l))
                                                r(i, j, k, l, a, b, c, d) = 0.0;
                        }
            });
        }

        //r4 / (e_i + e_j + e_k + e_l - e_a - e_b - e_c - e_d)
        void DivideByDenominators(Tensor8 &r, const Tensor2 &eia) {
            const Index o = r.dimension(0), v = r.dimension(4);
            ParallelForDynamic((size_t) v, [&](size_t item, int) {
                const Index d = (Index) item;
                for (Index c = 0; c < v; c++)
                    for (Index b = 0; b < v; b++)
                        for (Index a = 0; a < v; a++)
                            for (Index l = 0; l < o; l++)
                                for (Index k = 0; k < o; k++)
                                    for (Index j = 0; j < o; j++)
                                        for (Index i = 0; i < o; i++)
                                            r(i, j, k, l, a, b, c, d) /= eia(i, a) + eia(j, b) + eia(k, c) +
                                                    eia(l, d);
            });
        }

        //c_t2 = 2 t_ij^ab - t_ij^ba
        Tensor4 SpinSum2(const Tensor4 &t2) {
            return Evaluate(2.0 * t2 - Einsum<Indices<I, J, B, A>, Indices<I, J, A, B> >(t2));
        }

        double CorrelationEnergy(const Tensor4 &oovvPhys, const MatrixXd &fock, const Tensor2 &t1, const Tensor4 &t2) {
            const Index o = t1.dimension(0), v = t1.dimension(1);
            //tau = t2 + ia,jb->ijab
            const Tensor4 tau = t2 + Einsum<Indices<I, A>, Indices<J, B>, Indices<I, J, A, B> >(t1, t1);
            //2 ijab,ijab - ijba,ijab + 2 ia,ia
            const Tensor<double, 0> e = ((2.0 * oovvPhys - Einsum<Indices<I, J, B, A>, Indices<I, J, A, B> >(oovvPhys))
                                         * tau).sum();
            double fockTerm = 0.0;
            for (Index a = 0; a < v; a++)
                for (Index i = 0; i < o; i++)
                    fockTerm += fock(i, o + a) * t1(i, a);
            return e(0) + 2.0 * fockTerm;
        }

        //The T1/T2 intermediates (intermediates_t1t2)
        struct Intermediates {
            Tensor2 Foo, Fvv;
            Tensor4 Woooo, Wovvo, Wovov, Wvvvv, Wvooo, Wvvvo;
        };

        //The denominators e_i - e_a and their sums over the pairs and triples
        struct Denominators {
            Tensor2 eia;
            Tensor4 eijab;
            Tensor6 eijkabc;
        };

        Denominators MakeDenominators(const VectorXd &orbitalEnergies, Index o, Index v) {
            Denominators d;
            d.eia = Tensor2(o, v);
            for (Index a = 0; a < v; a++)
                for (Index i = 0; i < o; i++)
                    d.eia(i, a) = orbitalEnergies(i) - orbitalEnergies(o + a);
            d.eijab = Tensor4(o, o, v, v);
            for (Index b = 0; b < v; b++)
                for (Index a = 0; a < v; a++)
                    for (Index j = 0; j < o; j++)
                        for (Index i = 0; i < o; i++)
                            d.eijab(i, j, a, b) = d.eia(i, a) + d.eia(j, b);
            d.eijkabc = Tensor6(o, o, o, v, v, v);
            for (Index c = 0; c < v; c++)
                for (Index b = 0; b < v; b++)
                    for (Index a = 0; a < v; a++)
                        for (Index k = 0; k < o; k++)
                            for (Index j = 0; j < o; j++)
                                for (Index i = 0; i < o; i++)
                                    d.eijkabc(i, j, k, a, b, c) = d.eia(i, a) + d.eia(j, b) + d.eia(k, c);
            return d;
        }

        //The T4 residual (compute_r4 of rccsdtq_highm) before its symmetrisation, from the T3 intermediates w (with
        //Wvvvo dressed by intermediates_t4) and the T4 intermediates made here (intermediates_t4)
        Tensor8 ResidualR4(const DressedBlocks &h, Intermediates &w, const Tensor4 &t2, const Tensor4 &ct2,
                           const Tensor6 &t3, const Tensor6 &ct3, const Tensor8 &t4, const Tensor8 &ct4) {
            Profile::Sections sections;
            sections.Next("RCCSDTQ/  T4 intermediates");
            //-- intermediates_t4 --
            //Wvvvo -= me,mjab->abej
            Parallel(w.Wvvvo) -= Einsum<Indices<M, E>, Indices<M, J, A, B>, Indices<A, B, E, J> >(h.fov, t2);
            //Woovvvo(i, j, e, a, b, m) = 2 maef,jibf - mafe,jibf - 2 mnei,njab + nmei,njab + 1/2 nmfe,nijfab
            //                          - 1/4 mnfe,nijfab (P3_201 t3)
            Tensor6 Woovvvo = Evaluate(2.0 * Einsum<Indices<M, A, E, F>, Indices<J, I, B, F>,
                Indices<I, J, E, A, B, M> >(h.ovvv, t2));
            Parallel(Woovvvo) -= Einsum<Indices<M, A, F, E>, Indices<J, I, B, F>, Indices<I, J, E, A, B, M> >(
                h.ovvv, t2);
            Parallel(Woovvvo) -= 2.0 * Einsum<Indices<M, N, E, I>, Indices<N, J, A, B>, Indices<I, J, E, A, B, M> >(
                h.oovo, t2);
            Parallel(Woovvvo) += Einsum<Indices<N, M, E, I>, Indices<N, J, A, B>, Indices<I, J, E, A, B, M> >(
                h.oovo, t2);
            Parallel(Woovvvo) += 0.5 * Einsum<Indices<N, M, F, E>, Indices<N, I, J, F, A, B>,
                Indices<I, J, E, A, B, M> >(h.oovv, ct3);
            Parallel(Woovvvo) -= 0.25 * Einsum<Indices<M, N, F, E>, Indices<N, I, J, F, A, B>,
                Indices<I, J, E, A, B, M> >(h.oovv, ct3);
            //Wovovvo(i, e, j, a, b, m) = mafe,jibf - mnie,njab - 1/2 nmef,injfab
            Tensor6 Wovovvo = Einsum<Indices<M, A, F, E>, Indices<J, I, B, F>, Indices<I, E, J, A, B, M> >(
                h.ovvv, t2);
            Parallel(Wovovvo) -= Einsum<Indices<M, N, I, E>, Indices<N, J, A, B>, Indices<I, E, J, A, B, M> >(
                h.ooov, t2);
            Parallel(Wovovvo) -= 0.5 * Einsum<Indices<N, M, E, F>, Indices<I, N, J, F, A, B>,
                Indices<I, E, J, A, B, M> >(h.oovv, t3);
            //Wooooov(k, j, i, n, m, a) = mnek,ijae + 1/2 mnef,ijkaef, plus its (kj)(nm) transpose
            Tensor6 Wooooov = Einsum<Indices<M, N, E, K>, Indices<I, J, A, E>, Indices<K, J, I, N, M, A> >(
                h.oovo, t2);
            Parallel(Wooooov) += 0.5 * Einsum<Indices<M, N, E, F>, Indices<I, J, K, A, E, F>,
                Indices<K, J, I, N, M, A> >(h.oovv, t3);
            Wooooov = Evaluate(Wooooov + Einsum<Indices<J, K, I, M, N, A>, Indices<K, J, I, N, M, A> >(Wooooov));
            //Wvvoooo(a, b, m, i, j, k) = amef,ijkebf + maei,jkbe (with the dressed ovvo below) + make,jibe
            //                          - 1/2 mnki,njab + 1/2 mnef,nijkfabe (P4_201 t4)
            Tensor6 Wvvoooo = Einsum<Indices<A, M, E, F>, Indices<I, J, K, E, B, F>, Indices<A, B, M, I, J, K> >(
                h.vovv, t3);
            {
                //ovvo(m, a, e, i) = <ma|ei> + nmfe,nifa - 1/2 mnfe,nifa - 1/2 nmef,infa
                Tensor4 ovvo = h.ovvo;
                Parallel(ovvo) += Einsum<Indices<N, M, F, E>, Indices<N, I, F, A>, Indices<M, A, E, I> >(h.oovv, ct2);
                Parallel(ovvo) -= 0.5 * Einsum<Indices<M, N, F, E>, Indices<N, I, F, A>, Indices<M, A, E, I> >(
                    h.oovv, ct2);
                Parallel(ovvo) -= 0.5 * Einsum<Indices<N, M, E, F>, Indices<I, N, F, A>, Indices<M, A, E, I> >(
                    h.oovv, t2);
                Parallel(Wvvoooo) += Einsum<Indices<M, A, E, I>, Indices<J, K, B, E>, Indices<A, B, M, I, J, K> >(
                    ovvo, t2);
            }
            Parallel(Wvvoooo) += Einsum<Indices<M, A, K, E>, Indices<J, I, B, E>, Indices<A, B, M, I, J, K> >(
                w.Wovov, t2);
            Parallel(Wvvoooo) -= 0.5 * Einsum<Indices<M, N, K, I>, Indices<N, J, A, B>, Indices<A, B, M, I, J, K> >(
                w.Woooo, t2);
            Parallel(Wvvoooo) += 0.5 * Einsum<Indices<M, N, E, F>, Indices<N, I, J, K, F, A, B, E>,
                Indices<A, B, M, I, J, K> >(h.oovv, ct4);
            //Wvvvvoo(a, b, c, e, j, k) = 1/2 abef,jkfc - 1/2 mnef,nmjkfabc (P4_201 t4)
            Tensor6 Wvvvvoo = Evaluate(0.5 * Einsum<Indices<A, B, E, F>, Indices<J, K, F, C>,
                Indices<A, B, C, E, J, K> >(w.Wvvvv, t2));
            Parallel(Wvvvvoo) -= 0.5 * Einsum<Indices<M, N, E, F>, Indices<N, M, J, K, F, A, B, C>,
                Indices<A, B, C, E, J, K> >(h.oovv, ct4);
            //The transposes (1, 0, 2, 4, 3, 5) of Woovvvo and Wvvoooo and (0, 2, 1, 3, 5, 4) of Wvvvvoo
            Woovvvo = Evaluate(Woovvvo + Einsum<Indices<J, I, E, B, A, M>, Indices<I, J, E, A, B, M> >(Woovvvo));
            Wvvoooo = Evaluate(Wvvoooo + Einsum<Indices<B, A, M, J, I, K>, Indices<A, B, M, I, J, K> >(Wvvoooo));
            Wvvvvoo = Evaluate(Wvvvvoo + Einsum<Indices<A, C, B, E, K, J>, Indices<A, B, C, E, J, K> >(Wvvvvoo));

            //-- compute_r4 --
            sections.Next("RCCSDTQ/  T4 residual");
            using Out = Indices<I, J, K, L, A, B, C, D>;
            //1/2 abej,iklecd - 1/2 amij,mklbcd
            Tensor8 r4 = Evaluate(0.5 * Einsum<Indices<A, B, E, J>, Indices<I, K, L, E, C, D>, Out>(w.Wvvvo, t3));
            Parallel(r4) -= 0.5 * Einsum<Indices<A, M, I, J>, Indices<M, K, L, B, C, D>, Out>(w.Wvooo, t3);
            //1/6 ae,ijklebcd - 1/6 mi,mjklabcd
            Parallel(r4) += (1.0 / 6.0) * Einsum<Indices<A, E>, Indices<I, J, K, L, E, B, C, D>, Out>(w.Fvv, t4);
            Parallel(r4) -= (1.0 / 6.0) * Einsum<Indices<M, I>, Indices<M, J, K, L, A, B, C, D>, Out>(w.Foo, t4);
            //1/12 maei,mjklebcd (P4_201 t4)
            Parallel(r4) += (1.0 / 12.0) * Einsum<Indices<M, A, E, I>, Indices<M, J, K, L, E, B, C, D>, Out>(
                w.Wovvo, ct4);
            //-1/4 maie,jmklebcd - 1/2 mbie,jmkleacd
            Parallel(r4) -= 0.25 * Einsum<Indices<M, A, I, E>, Indices<J, M, K, L, E, B, C, D>, Out>(w.Wovov, t4);
            Parallel(r4) -= 0.5 * Einsum<Indices<M, B, I, E>, Indices<J, M, K, L, E, A, C, D>, Out>(w.Wovov, t4);
            //1/4 mnij,mnklabcd + 1/4 abef,ijklefcd
            Parallel(r4) += 0.25 * Einsum<Indices<M, N, I, J>, Indices<M, N, K, L, A, B, C, D>, Out>(w.Woooo, t4);
            Parallel(r4) += 0.25 * Einsum<Indices<A, B, E, F>, Indices<I, J, K, L, E, F, C, D>, Out>(w.Wvvvv, t4);
            //1/8 ijeabm,mklecd (P3_201 t3) - 1/2 iejabm,kmlecd - iejcbm,kmlead
            Parallel(r4) += 0.125 * Einsum<Indices<I, J, E, A, B, M>, Indices<M, K, L, E, C, D>, Out>(Woovvvo, ct3);
            Parallel(r4) -= 0.5 * Einsum<Indices<I, E, J, A, B, M>, Indices<K, M, L, E, C, D>, Out>(Wovovvo, t3);
            Parallel(r4) -= Einsum<Indices<I, E, J, C, B, M>, Indices<K, M, L, E, A, D>, Out>(Wovovvo, t3);
            //1/2 kjinma,mnlbcd - 1/2 abmijk,mlcd + 1/2 abcejk,iled
            Parallel(r4) += 0.5 * Einsum<Indices<K, J, I, N, M, A>, Indices<M, N, L, B, C, D>, Out>(Wooooov, t3);
            Parallel(r4) -= 0.5 * Einsum<Indices<A, B, M, I, J, K>, Indices<M, L, C, D>, Out>(Wvvoooo, t2);
            Parallel(r4) += 0.5 * Einsum<Indices<A, B, C, E, J, K>, Indices<I, L, E, D>, Out>(Wvvvvoo, t2);
            return r4;
        }

        //One update of the amplitudes (update_amps_rccsdt_, or update_amps_rccsdtq_ with t4): t <- t + R(t) / D
        void UpdateAmplitudes(const RCCSDT_Integrals &ints, const Denominators &denominators,
                              Tensor2 &t1, Tensor4 &t2, Tensor6 &t3, Tensor8 *t4) {
            SCESS_PROFILE_SCOPE("RCCSDT/Amplitude update");
            const DressedBlocks h = T1Dress(ints, t1);
            const Tensor4 ct2 = SpinSum2(t2);

            Profile::Sections sections;
            sections.Next("RCCSDT/  T1 and T2 intermediates");
            Intermediates w;
            //-- intermediates_t1t2 --
            //Fvv = f_vv - 2 kldc,kldb->bc + klcd,kldb->bc
            w.Fvv = h.fvv;
            w.Fvv -= 2.0 * Einsum<Indices<K, L, D, C>, Indices<K, L, D, B>, Indices<B, C> >(h.oovv, t2);
            w.Fvv += Einsum<Indices<K, L, C, D>, Indices<K, L, D, B>, Indices<B, C> >(h.oovv, t2);
            //Foo = f_oo + 2 lkcd,ljcd->kj - lkdc,ljcd->kj
            w.Foo = h.foo;
            w.Foo += 2.0 * Einsum<Indices<L, K, C, D>, Indices<L, J, C, D>, Indices<K, J> >(h.oovv, t2);
            w.Foo -= Einsum<Indices<L, K, D, C>, Indices<L, J, C, D>, Indices<K, J> >(h.oovv, t2);
            //Woooo = <kl|ij> + klcd,ijcd->klij
            w.Woooo = h.oooo;
            Parallel(w.Woooo) += Einsum<Indices<K, L, C, D>, Indices<I, J, C, D>, Indices<K, L, I, J> >(h.oovv, t2);
            //Wovvo = 2 <la|di> - <la|id> + mled,miea->ladi - 1/2 mlde,miea->ladi
            w.Wovvo = Evaluate(2.0 * h.ovvo - Einsum<Indices<L, A, I, D>, Indices<L, A, D, I> >(h.ovov));
            Parallel(w.Wovvo) += Einsum<Indices<M, L, E, D>, Indices<M, I, E, A>, Indices<L, A, D, I> >(h.oovv, ct2);
            Parallel(w.Wovvo) -= 0.5 * Einsum<Indices<M, L, D, E>, Indices<M, I, E, A>, Indices<L, A, D, I> >(
                h.oovv, ct2);
            //Wovov = <la|id> - 1/2 mlde,imea->laid
            w.Wovov = h.ovov;
            Parallel(w.Wovov) -= 0.5 * Einsum<Indices<M, L, D, E>, Indices<I, M, E, A>, Indices<L, A, I, D> >(
                h.oovv, t2);

            //-- compute_r1r2 --
            sections.Next("RCCSDT/  T1 and T2 residuals");
            //r1 = f_ai + kc,ikac->ia + akcd,ikcd->ia - klic,klac->ia
            Tensor2 r1 = Einsum<Indices<A, I>, Indices<I, A> >(h.fvo);
            r1 += Einsum<Indices<K, C>, Indices<I, K, A, C>, Indices<I, A> >(h.fov, ct2);
            r1 += Einsum<Indices<A, K, C, D>, Indices<I, K, C, D>, Indices<I, A> >(h.vovv, ct2);
            r1 -= Einsum<Indices<K, L, I, C>, Indices<K, L, A, C>, Indices<I, A> >(h.ooov, ct2);
            //r2 = 1/2 <ba|ji> + bc,ijac->ijab - kj,ikab->ijab + 1/2 abcd,ijcd->ijab + 1/2 klij,klab->ijab
            //   + 1/2 kaci,kjcb->ijab - 1/2 kaic,jkcb->ijab - kbic,jkca->ijab
            Tensor4 r2 = Evaluate(0.5 * Einsum<Indices<B, A, J, I>, Indices<I, J, A, B> >(h.vvoo));
            Parallel(r2) += Einsum<Indices<B, C>, Indices<I, J, A, C>, Indices<I, J, A, B> >(w.Fvv, t2);
            Parallel(r2) -= Einsum<Indices<K, J>, Indices<I, K, A, B>, Indices<I, J, A, B> >(w.Foo, t2);
            Parallel(r2) += 0.5 * Einsum<Indices<A, B, C, D>, Indices<I, J, C, D>, Indices<I, J, A, B> >(h.vvvv, t2);
            Parallel(r2) += 0.5 * Einsum<Indices<K, L, I, J>, Indices<K, L, A, B>, Indices<I, J, A, B> >(w.Woooo, t2);
            Parallel(r2) += 0.5 * Einsum<Indices<K, A, C, I>, Indices<K, J, C, B>, Indices<I, J, A, B> >(w.Wovvo, ct2);
            Parallel(r2) -= 0.5 * Einsum<Indices<K, A, I, C>, Indices<J, K, C, B>, Indices<I, J, A, B> >(w.Wovov, t2);
            Parallel(r2) -= Einsum<Indices<K, B, I, C>, Indices<J, K, C, A>, Indices<I, J, A, B> >(w.Wovov, t2);

            //-- r1r2_add_t3_ --
            sections.Next("RCCSDT/  T3 terms of the T1 and T2 residuals");
            {
                //1/2 jkbc,kijcab->ia with the P3_422 spin summation of t3
                const Tensor6 ct3 = SpinSum422(t3);
                Parallel(r1) += 0.5 * Einsum<Indices<J, K, B, C>, Indices<K, I, J, C, A, B>, Indices<I, A> >(
                    h.oovv, ct3);
            }
            //The P3_201 spin summation of t3, also used by the T3 intermediates and residual
            const Tensor6 ct3 = SpinSum201(t3);
            //1/2 kc,kijcab->ijab + bkcd,kijdac->ijab - kljc,likcab->ijab
            Parallel(r2) += 0.5 * Einsum<Indices<K, C>, Indices<K, I, J, C, A, B>, Indices<I, J, A, B> >(h.fov, ct3);
            Parallel(r2) += Einsum<Indices<B, K, C, D>, Indices<K, I, J, D, A, C>, Indices<I, J, A, B> >(h.vovv, ct3);
            Parallel(r2) -= Einsum<Indices<K, L, J, C>, Indices<L, I, K, C, A, B>, Indices<I, J, A, B> >(h.ooov, ct3);
            //-- r2_add_t4_ --: 1/4 mnef,mnijefab->ijab with the P4_442 spin summation of t4
            if (t4)
                Parallel(r2) += 0.25 * Einsum<Indices<M, N, E, F>, Indices<M, N, I, J, E, F, A, B>,
                    Indices<I, J, A, B> >(h.oovv, SpinSum(*t4, SpinSum4::P442));

            //r2 += r2 transposed in (ij)(ab), then the denominators
            r2 = Evaluate(r2 + Einsum<Indices<J, I, B, A>, Indices<I, J, A, B> >(r2));
            r1 = r1 / denominators.eia;
            r2 = r2 / denominators.eijab;

            //-- intermediates_t3 --
            sections.Next("RCCSDT/  T3 intermediates");
            //Wvvvv = <ab|de> + lmde,lmab->abde
            w.Wvvvv = h.vvvv;
            Parallel(w.Wvvvv) += Einsum<Indices<L, M, D, E>, Indices<L, M, A, B>, Indices<A, B, D, E> >(h.oovv, t2);
            //Wvooo = <al|ij> + ld,ijad->alij + mldj,mida->alij - 1/2 mljd,mida->alij - 1/2 mljd,imda->alij
            //      - mlid,jmda->alij + alde,ijde->alij
            w.Wvooo = h.vooo;
            Parallel(w.Wvooo) += Einsum<Indices<L, D>, Indices<I, J, A, D>, Indices<A, L, I, J> >(h.fov, t2);
            Parallel(w.Wvooo) += Einsum<Indices<M, L, D, J>, Indices<M, I, D, A>, Indices<A, L, I, J> >(h.oovo, ct2);
            Parallel(w.Wvooo) -= 0.5 * Einsum<Indices<M, L, J, D>, Indices<M, I, D, A>, Indices<A, L, I, J> >(
                h.ooov, ct2);
            Parallel(w.Wvooo) -= 0.5 * Einsum<Indices<M, L, J, D>, Indices<I, M, D, A>, Indices<A, L, I, J> >(
                h.ooov, t2);
            Parallel(w.Wvooo) -= Einsum<Indices<M, L, I, D>, Indices<J, M, D, A>, Indices<A, L, I, J> >(h.ooov, t2);
            Parallel(w.Wvooo) += Einsum<Indices<A, L, D, E>, Indices<I, J, D, E>, Indices<A, L, I, J> >(h.vovv, t2);
            //Wvvvo = <ab|dj> + laed,ljeb->abdj - 1/2 lade,ljeb->abdj - 1/2 lade,jleb->abdj - lbde,jlea->abdj
            //      + lmdj,lmab->abdj
            w.Wvvvo = h.vvvo;
            Parallel(w.Wvvvo) += Einsum<Indices<L, A, E, D>, Indices<L, J, E, B>, Indices<A, B, D, J> >(h.ovvv, ct2);
            Parallel(w.Wvvvo) -= 0.5 * Einsum<Indices<L, A, D, E>, Indices<L, J, E, B>, Indices<A, B, D, J> >(
                h.ovvv, ct2);
            Parallel(w.Wvvvo) -= 0.5 * Einsum<Indices<L, A, D, E>, Indices<J, L, E, B>, Indices<A, B, D, J> >(
                h.ovvv, t2);
            Parallel(w.Wvvvo) -= Einsum<Indices<L, B, D, E>, Indices<J, L, E, A>, Indices<A, B, D, J> >(h.ovvv, t2);
            Parallel(w.Wvvvo) += Einsum<Indices<L, M, D, J>, Indices<L, M, A, B>, Indices<A, B, D, J> >(h.oovo, t2);
            //The T3 equations use Wovvo and Wovov with their t2 terms counted twice: mled,miea->ladi -
            //1/2 mlde,miea->ladi and -1/2 mlde,imea->laid again
            Parallel(w.Wovvo) += Einsum<Indices<M, L, E, D>, Indices<M, I, E, A>, Indices<L, A, D, I> >(h.oovv, ct2);
            Parallel(w.Wovvo) -= 0.5 * Einsum<Indices<M, L, D, E>, Indices<M, I, E, A>, Indices<L, A, D, I> >(
                h.oovv, ct2);
            Parallel(w.Wovov) -= 0.5 * Einsum<Indices<M, L, D, E>, Indices<I, M, E, A>, Indices<L, A, I, D> >(
                h.oovv, t2);

            //-- intermediates_t3_add_t3 --
            //lmde,mijead->alij and -lmde,mjleba->abdj
            Parallel(w.Wvooo) += Einsum<Indices<L, M, D, E>, Indices<M, I, J, E, A, D>, Indices<A, L, I, J> >(
                h.oovv, ct3);
            Parallel(w.Wvvvo) -= Einsum<Indices<L, M, D, E>, Indices<M, J, L, E, B, A>, Indices<A, B, D, J> >(
                h.oovv, ct3);

            //-- compute_r3 --
            sections.Next("RCCSDT/  T3 residual");
            //abdj,ikdc->ijkabc - alij,lkbc->ijkabc
            Tensor6 r3 = Einsum<Indices<A, B, D, J>, Indices<I, K, D, C>, Indices<I, J, K, A, B, C> >(w.Wvvvo, t2);
            Parallel(r3) -= Einsum<Indices<A, L, I, J>, Indices<L, K, B, C>, Indices<I, J, K, A, B, C> >(w.Wvooo, t2);
            //1/2 ad,ijkdbc->ijkabc - 1/2 li,ljkabc->ijkabc
            Parallel(r3) += 0.5 * Einsum<Indices<A, D>, Indices<I, J, K, D, B, C>, Indices<I, J, K, A, B, C> >(
                w.Fvv, t3);
            Parallel(r3) -= 0.5 * Einsum<Indices<L, I>, Indices<L, J, K, A, B, C>, Indices<I, J, K, A, B, C> >(
                w.Foo, t3);
            //1/4 ladi,ljkdbc->ijkabc (P3_201 t3)
            Parallel(r3) += 0.25 * Einsum<Indices<L, A, D, I>, Indices<L, J, K, D, B, C>, Indices<I, J, K, A, B, C> >(
                w.Wovvo, ct3);
            //-1/2 laid,jlkdbc->ijkabc - lbid,jlkdac->ijkabc
            Parallel(r3) -= 0.5 * Einsum<Indices<L, A, I, D>, Indices<J, L, K, D, B, C>, Indices<I, J, K, A, B, C> >(
                w.Wovov, t3);
            Parallel(r3) -= Einsum<Indices<L, B, I, D>, Indices<J, L, K, D, A, C>, Indices<I, J, K, A, B, C> >(
                w.Wovov, t3);
            //1/2 lmij,lmkabc->ijkabc
            Parallel(r3) += 0.5 * Einsum<Indices<L, M, I, J>, Indices<L, M, K, A, B, C>, Indices<I, J, K, A, B, C> >(
                w.Woooo, t3);
            //1/2 abde,ijkdec->ijkabc
            Parallel(r3) += 0.5 * Einsum<Indices<A, B, D, E>, Indices<I, J, K, D, E, C>, Indices<I, J, K, A, B, C> >(
                w.Wvvvv, t3);

            //-- r3_add_t4_ --: 1/6 me,mijkeabc + 1/2 amef,mijkfebc - 1/2 mnej,minkeabc (P4_201 t4)
            Tensor8 ct4;
            if (t4) {
                ct4 = SpinSum(*t4, SpinSum4::P201);
                using Out = Indices<I, J, K, A, B, C>;
                Parallel(r3) += (1.0 / 6.0) * Einsum<Indices<M, E>, Indices<M, I, J, K, E, A, B, C>, Out>(h.fov, ct4);
                Parallel(r3) += 0.5 * Einsum<Indices<A, M, E, F>, Indices<M, I, J, K, F, E, B, C>, Out>(h.vovv, ct4);
                Parallel(r3) -= 0.5 * Einsum<Indices<M, N, E, J>, Indices<M, I, N, K, E, A, B, C>, Out>(h.oovo, ct4);
            }

            //Symmetrisation: the permutations of the three electrons, less 1/6 of the P3_full spin summation, then
            //the unphysical amplitudes are zeroed
            sections.Next("RCCSDT/  T3 symmetrisation");
            r3 = PermSymmetrise(r3);
            r3 = Evaluate(r3 - (1.0 / 6.0) * SpinSumFull(r3));
            Purify(r3);
            r3 = r3 / denominators.eijkabc;

            if (t4) {
                //The 24 permutations of the four electrons, the projection removing the redundant part of the
                //spin-adapted T4, the unphysical amplitudes zeroed, then the denominators
                Tensor8 r4 = ResidualR4(h, w, t2, ct2, t3, ct3, *t4, ct4);
                Profile::Sections sections4;
                sections4.Next("RCCSDTQ/  T4 symmetrisation");
                r4 = ProjectT4(PermSymmetrise(r4));
                Purify(r4);
                DivideByDenominators(r4, denominators.eia);
                Parallel(*t4) += r4;
            }

            t1 += r1;
            t2 += r2;
            Parallel(t3) += r3;
        }
    }
    //
    //
    RCCSDT_Integrals MakeRCCSDTIntegrals(const HFWfn &rhfWfn, const Integrals::MolInts &mints) {
        SCESS_PROFILE_SCOPE("RCCSDT/Integrals");
        RCCSDT_Integrals ints;
        ints.nOcc = std::distance(rhfWfn.Occ_Alpha.begin(), std::ranges::find(rhfWfn.Occ_Alpha, 0));
        ints.nVirt = rhfWfn.C_Alpha.cols() - ints.nOcc;
        ints.chem = Integrals::Transforms::TransformTEI(mints.eri, rhfWfn.C_Alpha);
        //The Fock matrix of the orbitals themselves, f_pq = h_pq + sum_i 2 (pq|ii) - (pi|iq), rather than the
        //(DIIS-extrapolated) one of the last SCF iteration, which differs from it at the SCF convergence
        const Index n = ints.nOcc + ints.nVirt;
        ints.fock = rhfWfn.C_Alpha.transpose() * (mints.T + mints.V) * rhfWfn.C_Alpha;
        for (Index q = 0; q < n; q++)
            for (Index p = 0; p < n; p++)
                for (Index i = 0; i < ints.nOcc; i++)
                    ints.fock(p, q) += 2.0 * ints.chem(p, q, i, i) - ints.chem(p, i, i, q);
        return ints;
    }
    //
    namespace {
        //CCSDT, or CCSDTQ with quadruples. DIIS extrapolates t1, t2 and t3; with quadruples t4 (o^4 v^4 elements) is
        //left out of the DIIS vectors, as PySCF does without do_diis_max_t.
        RCCSDT_Wfn SolveCC(const RCCSDT_Integrals &ints,
                           const VectorXd &orbitalEnergies,
                           bool quadruples,
                           const DH::Thread *thread,
                           std::stringstream *console) {
            //Convergence thresholds on the change in energy and the root mean square change in the amplitudes
            constexpr double ENERGY_CONVERGENCE = 1.0E-10;
            constexpr double AMPLITUDE_CONVERGENCE = 1.0E-8;
            constexpr size_t MAX_ITERATIONS = 100;
            constexpr size_t DIIS_START = 2;
            constexpr size_t MAX_DIIS_VECS = 8;

            const Index o = ints.nOcc, v = ints.nVirt;
            const TensorSliceIndices idxs = SliceRanges(o, v);
            const char *name = quadruples ? "CCSDTQ" : "CCSDT";

            if (console) {
                constexpr double MiB = 1024.0 * 1024.0;
                const double t3MiB = double(o * o * o) * double(v * v * v) * sizeof(double) / MiB;
                *console << std::setprecision(12)
                        << (quadruples
                                ? "--- Closed-shell Coupled Cluster Singles, Doubles, Triples & Quadruples (CCSDTQ)"
                                : "--- Closed-shell Coupled Cluster Singles, Doubles & Triples (CCSDT)")
                        << " with DIIS acceleration ---\n"
                        << "   T3 amplitudes: " << t3MiB << " MiB each (" << MAX_DIIS_VECS + 4 << " copies are held)\n";
                if (quadruples)
                    *console << "   T4 amplitudes: " << t3MiB * double(o * v) << " MiB each (about 8 copies are held)\n";
            }

            const Denominators denominators = MakeDenominators(orbitalEnergies, o, v);
            //<ij|ab> = (ia|jb)
            const Tensor4 oovvPhys = Evaluate(Einsum<Indices<I, A, J, B>, Indices<I, J, A, B> >(
                Slice<Indices<I, A, J, B> >(idxs, ints.chem)));

            //MP2 initial guess (init_amps_rhf) with t1 = f_ia / D_ia
            Tensor2 t1(o, v);
            for (Index a = 0; a < v; a++)
                for (Index i = 0; i < o; i++)
                    t1(i, a) = ints.fock(i, o + a) / denominators.eia(i, a);
            Tensor4 t2 = oovvPhys / denominators.eijab;
            Tensor6 t3(o, o, o, v, v, v);
            t3.setZero();
            Tensor8 t4;
            if (quadruples) {
                t4 = Tensor8(o, o, o, o, v, v, v, v);
                t4.setZero();
            }

            AmplitudeDIIS diis(MAX_DIIS_VECS);
            double E_last = DBL_MAX;
            RCCSDT_Wfn wfn;

            for (size_t iteration = 0; iteration < MAX_ITERATIONS; iteration++) {
                if (thread && thread->ShouldStop())
                    return {};

                const VectorXd previous = FlattenAmplitudes(t1, t2, t3);
                const Tensor8 previousT4 = t4;
                UpdateAmplitudes(ints, denominators, t1, t2, t3, quadruples ? &t4 : nullptr);
                SCESS_PROFILE_SCOPE("RCCSDT/DIIS and energy");
                const VectorXd updated = FlattenAmplitudes(t1, t2, t3);
                const VectorXd change = updated - previous;
                double changeSquared = change.squaredNorm();
                Index nAmplitudes = change.size();
                if (quadruples) {
                    const Tensor<double, 0> t4Change = (t4 - previousT4).square().sum();
                    changeSquared += t4Change(0);
                    nAmplitudes += t4.size();
                }

                if (iteration >= DIIS_START) {
                    if (iteration == DIIS_START && console)
                        *console << "Turning on DIIS\n";
                    UnflattenAmplitudes(diis.Extrapolate(updated, change), t1, t2, t3);
                } else
                    diis.Extrapolate(updated, change);

                const double E = CorrelationEnergy(oovvPhys, ints.fock, t1, t2);
                const double dE = std::abs(E - E_last);
                const double rmsChange = std::sqrt(changeSquared / (double) nAmplitudes);
                E_last = E;

                if (console)
                    *console << "   " << name << "(" << iteration << "): E(corr) = " << E << "      dE = " << dE
                            << "      rms(dt) = " << rmsChange << '\n';
                Progress::Report(Progress::ENERGY_PLOT, quadruples ? "E(CCSDTQ corr)" : "E(CCSDT corr)",
                                 (double) iteration, E);
                Progress::Report(Progress::CONVERGENCE_PLOT, "RMS(dt)", (double) iteration, rmsChange);
                if (iteration > 0)
                    Progress::Report(Progress::CONVERGENCE_PLOT, "|dE|", (double) iteration, dE);

                if (dE < ENERGY_CONVERGENCE && rmsChange < AMPLITUDE_CONVERGENCE) {
                    wfn.converged = true;
                    break;
                }
            }

            if (!wfn.converged) {
                if (console)
                    *console << "!!! " << name << " procedure failed to converge !!!\n\n\n";
                return wfn;
            }

            wfn.E_CC = E_last;
            wfn.t1 = std::move(t1);
            wfn.t2 = std::move(t2);
            wfn.t3 = std::move(t3);
            wfn.t4 = std::move(t4);
            if (console)
                *console << "---- " << name << " procedure converged! ----\n"
                        << "E(" << name << " correlation) = " << wfn.E_CC << " hartrees\n";
            return wfn;
        }
    }
    //
    RCCSDT_Wfn SolveRCCSDT_DIIS(const RCCSDT_Integrals &ints,
                                const VectorXd &orbitalEnergies,
                                const DH::Thread *thread,
                                std::stringstream *console) {
        return SolveCC(ints, orbitalEnergies, false, thread, console);
    }
    //
    RCCSDT_Wfn SolveRCCSDTQ_DIIS(const RCCSDT_Integrals &ints,
                                 const VectorXd &orbitalEnergies,
                                 const DH::Thread *thread,
                                 std::stringstream *console) {
        return SolveCC(ints, orbitalEnergies, true, thread, console);
    }
    //
    RCCSDT_Wfn RCCSDTQ(const HFWfn &rhfWfn, const Integrals::MolInts &mints,
                       const DH::Thread *thread, std::stringstream *console) {
        RCCSDT_Wfn wfn = SolveRCCSDTQ_DIIS(MakeRCCSDTIntegrals(rhfWfn, mints), rhfWfn.Ep_Alpha, thread, console);
        if (console && wfn.converged)
            *console << "E(Total) = E(Hartree Fock) + E(CCSDTQ) = " << rhfWfn.E_HF + wfn.E_CC << " hartrees\n\n\n";
        return wfn;
    }
    //
    RCCSDT_Wfn RCCSDT(const HFWfn &rhfWfn, const Integrals::MolInts &mints,
                      const DH::Thread *thread, std::stringstream *console) {
        RCCSDT_Wfn wfn = SolveRCCSDT_DIIS(MakeRCCSDTIntegrals(rhfWfn, mints), rhfWfn.Ep_Alpha, thread, console);
        if (console && wfn.converged)
            *console << "E(Total) = E(Hartree Fock) + E(CCSDT) = " << rhfWfn.E_HF + wfn.E_CC << " hartrees\n\n\n";
        return wfn;
    }
    //
    //
}
