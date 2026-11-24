#include <Quantum/Q_PCH.h>
//
#include "Dahlia/Tools/Threading.h"
//
#include <set>

#include "Quantum/CC/CC.h"
#include "Quantum/HF/HF.h"
#include "Tensor/TensorEinsum.h"
#include "Tensor/TensorSlice.h"
#include "Utilities/Profiler.h"

//The [Q] and (Q) corrections to closed-shell CCSDT: a port of PySCF's rccsdt_q.kernel (Bomble, Stanton, Kallay and
//Gauss, J. Chem. Phys. 123, 054101 (2005)). For each unique quadruple of occupied orbitals i <= j <= k <= l the
//second-order T4 is built for every a, b, c, d in v^4 work arrays from the CCSDT T2 and T3 and the bare integrals,
//and contracted with the parts of <0|T2^+ V and <0|T3^+ V that reach it. The 6 pairs of the four occupied
//orbitals give PySCF's 24 einsum lines for z4 and the 12 (ordered pair, third) choices its 12 W_vvoooo terms; each
//term is evaluated with its virtual indices in a canonical order and shuffled to their positions.
namespace SCESS::CC {
    using namespace Eigen;
    //
    //
    namespace {
        using Tensor2 = Tensor<double, 2>;
        using Tensor3 = Tensor<double, 3>;
        using Tensor4 = Tensor<double, 4>;

        enum {
            I, J, K, L, M, N,
            A, B, C, D, E, F
        };

        //<p0 p1|p2 p3> = (p0 p2|p1 p3) over the occupied and virtual ranges of the labels
        template<Idx P0, Idx P1, Idx P2, Idx P3>
        Tensor4 PhysicistsBlock(const RCCSDT_Integrals &ints) {
            const Index o = ints.nOcc, v = ints.nVirt;
            const TensorSliceIndices idxs = {
                {I, {0, o}}, {J, {0, o}}, {K, {0, o}}, {L, {0, o}}, {M, {0, o}}, {N, {0, o}},
                {A, {o, v}}, {B, {o, v}}, {C, {o, v}}, {D, {o, v}}, {E, {o, v}}, {F, {o, v}}
            };
            return Evaluate(Einsum<Indices<P0, P2, P1, P3>, Indices<P0, P1, P2, P3> >(
                Slice<Indices<P0, P2, P1, P3> >(idxs, ints.chem)));
        }

        //The pairs of the positions 0 to 3 and their complements
        constexpr std::array<std::array<int, 4>, 6> PAIRS = {{
            {0, 1, 2, 3}, {0, 2, 1, 3}, {0, 3, 1, 2}, {1, 2, 0, 3}, {1, 3, 0, 2}, {2, 3, 0, 1}
        }};

        //Adds y, with its virtual indices in the order of the positions pos, to x
        void AddAtPositions(Tensor4 &x, const Tensor4 &y, const std::array<int, 4> &pos) {
            std::array<Index, 4> shuffle{};
            for (int k = 0; k < 4; k++)
                shuffle[pos[k]] = k;
            x += y.shuffle(shuffle);
        }

        Tensor4 Swap(const Tensor4 &t, int x, int y) {
            std::array<Index, 4> perm = {0, 1, 2, 3};
            std::swap(perm[x], perm[y]);
            return t.shuffle(perm);
        }

        //"P4_444": (2 - P_cd) (2 - P_bc - P_bd) (2 - P_ab - P_ac - P_ad) A
        Tensor4 SpinSum444(const Tensor4 &t) {
            Tensor4 x = 2.0 * t - Swap(t, 0, 1) - Swap(t, 0, 2) - Swap(t, 0, 3);
            x = Tensor4(2.0 * x - Swap(x, 1, 2) - Swap(x, 1, 3));
            return 2.0 * x - Swap(x, 2, 3);
        }

        Tensor2 Chip2(const Tensor4 &t, Index p, Index q) { return t.chip(p, 0).chip(q, 0); }
        Tensor3 Chip1(const Tensor4 &t, Index p) { return t.chip(p, 0); }
    }
    //
    //
    QuadruplesCorrection RCCSDT_QuadruplesCorrection(const RCCSDT_Integrals &ints,
                                                     const VectorXd &orbitalEnergies,
                                                     const T2Tensor &t2,
                                                     const T3Tensor &t3,
                                                     const DH::Thread *thread) {
        SCESS_PROFILE_SCOPE("RCCSDT(Q)/Quadruples correction");
        const Index o = ints.nOcc, v = ints.nVirt;
        using Out = Indices<A, B, C, D>;

        //oovo(i, j, a, m) = <ij|am>, ovvv(i, e, a, b) = <ie|ab> and so on
        const Tensor4 oovo = PhysicistsBlock<I, J, A, K>(ints);
        const Tensor4 ovvv = PhysicistsBlock<I, A, B, C>(ints);
        const Tensor4 ovvo = PhysicistsBlock<I, A, B, J>(ints);
        const Tensor4 ovov = PhysicistsBlock<I, A, J, B>(ints);
        const Tensor4 oooo = PhysicistsBlock<I, J, K, L>(ints);
        const Tensor4 oovv = PhysicistsBlock<I, J, A, B>(ints);
        const Tensor4 vvvv = PhysicistsBlock<A, B, C, D>(ints);

        //W_vvoooo(p, q, r)(a, b, m) = eam,be + ebm,ae + ema,be + emb,ae - 1/2 mn,nab - 1/2 mn,nba
        const auto Wvvoooo = [&](Index p, Index q, Index r) -> Tensor3 {
            const Tensor2 t2qr = Chip2(t2, q, r), t2pr = Chip2(t2, p, r), t2qp = Chip2(t2, q, p), t2pq = Chip2(t2, p, q);
            const Tensor3 ovvoP = Chip1(ovvo, p), ovvoQ = Chip1(ovvo, q), ovovR = Chip1(ovov, r);
            const Tensor3 t2Q = t2.chip(q, 1), t2P = t2.chip(p, 1);
            const Tensor2 ooooRP = Chip2(oooo, r, p), ooooRQ = Chip2(oooo, r, q);
            Tensor3 w = Einsum<Indices<E, A, M>, Indices<B, E>, Indices<A, B, M> >(ovvoP, t2qr);
            w += Einsum<Indices<E, B, M>, Indices<A, E>, Indices<A, B, M> >(ovvoQ, t2pr);
            w += Einsum<Indices<E, M, A>, Indices<B, E>, Indices<A, B, M> >(ovovR, t2qp);
            w += Einsum<Indices<E, M, B>, Indices<A, E>, Indices<A, B, M> >(ovovR, t2pq);
            w -= 0.5 * Einsum<Indices<M, N>, Indices<N, A, B>, Indices<A, B, M> >(ooooRP, t2Q);
            w -= 0.5 * Einsum<Indices<M, N>, Indices<N, B, A>, Indices<A, B, M> >(ooooRQ, t2P);
            return w;
        };
        //W_vvvvoo(q, r)(a, b, c, e) = 1/2 abef,fc + 1/2 acef,fb
        const auto Wvvvvoo = [&](Index q, Index r) -> Tensor4 {
            const Tensor2 t2qr = Chip2(t2, q, r), t2rq = Chip2(t2, r, q);
            Tensor4 w = 0.5 * Einsum<Indices<A, B, E, F>, Indices<F, C>, Indices<A, B, C, E> >(vvvv, t2qr);
            w += 0.5 * Einsum<Indices<A, C, E, F>, Indices<F, B>, Indices<A, B, C, E> >(vvvv, t2rq);
            return w;
        };

        double bracket = 0.0, paren = 0.0;
        Tensor4 z4(v, v, v, v), t4(v, v, v, v), zb(v, v, v, v);
        for (Index l = 0; l < o; l++) {
            if (thread && thread->ShouldStop())
                return {};
            for (Index k = 0; k <= l; k++)
                for (Index j = 0; j <= k; j++)
                    for (Index i = 0; i <= j; i++) {
                        //Three equal occupied orbitals give no quadruples
                        if ((i == j && j == k) || (j == k && k == l))
                            continue;
                        const std::array<Index, 4> occ = {i, j, k, l};
                        const size_t distinct = std::set<Index>(occ.begin(), occ.end()).size();
                        const double factor = distinct == 4 ? 24.0 : distinct == 3 ? 12.0 : 6.0;

                        //-- z for (Q): the T3^+ V part --
                        z4.setZero();
                        for (const auto &pos: PAIRS) {
                            const Index p = occ[pos[0]], q = occ[pos[1]], r = occ[pos[2]], s = occ[pos[3]];
                            const Tensor4 X = t3.chip(r, 0).chip(s, 0);
                            const Tensor3 Xp = X.chip(p, 0), Xq = X.chip(q, 0);
                            const Tensor2 oovoPQ = Chip2(oovo, p, q), oovoQP = Chip2(oovo, q, p);
                            const Tensor3 ovvvP = Chip1(ovvv, p), ovvvQ = Chip1(ovvv, q);
                            //-am,mcdb - bm,mcda + eba,cde + eab,cde
                            Tensor4 y = -Einsum<Indices<A, M>, Indices<M, C, D, B>, Out>(oovoPQ, X);
                            y -= Einsum<Indices<B, M>, Indices<M, C, D, A>, Out>(oovoQP, X);
                            y += Einsum<Indices<E, B, A>, Indices<C, D, E>, Out>(ovvvQ, Xp);
                            y += Einsum<Indices<E, A, B>, Indices<C, D, E>, Out>(ovvvP, Xq);
                            AddAtPositions(z4, y, pos);
                        }

                        //-- t4 --
                        t4.setZero();
                        //-abm,mdc over the ordered pairs (P, Q) and third R
                        for (const auto &pair: PAIRS)
                            for (int third = 2; third < 4; third++) {
                                const std::array<int, 4> pos = {pair[0], pair[1], pair[third], pair[5 - third]};
                                const Tensor3 w = Wvvoooo(occ[pos[0]], occ[pos[1]], occ[pos[2]]);
                                const Tensor3 t2S = Chip1(t2, occ[pos[3]]);
                                AddAtPositions(t4, -Einsum<Indices<A, B, M>, Indices<M, D, C>, Out>(w, t2S), pos);
                            }
                        //abce,ed + dbce,ea over the pairs (Q, R) with the others P and S
                        for (const auto &pair: PAIRS) {
                            const std::array<int, 4> pos = {pair[2], pair[0], pair[1], pair[3]};
                            const Index p = occ[pos[0]], q = occ[pos[1]], r = occ[pos[2]], s = occ[pos[3]];
                            const Tensor4 w = Wvvvvoo(q, r);
                            const Tensor2 t2ps = Chip2(t2, p, s), t2sp = Chip2(t2, s, p);
                            Tensor4 y = Einsum<Indices<A, B, C, E>, Indices<E, D>, Out>(w, t2ps);
                            y += Einsum<Indices<D, B, C, E>, Indices<E, A>, Out>(w, t2sp);
                            AddAtPositions(t4, y, pos);
                        }
                        t4 += z4;
                        const double eOcc = orbitalEnergies(i) + orbitalEnergies(j) + orbitalEnergies(k) +
                                            orbitalEnergies(l);
                        for (Index d = 0; d < v; d++)
                            for (Index c = 0; c < v; c++)
                                for (Index b = 0; b < v; b++)
                                    for (Index a = 0; a < v; a++) {
                                        const double denominator = eOcc - orbitalEnergies(o + a) -
                                                                   orbitalEnergies(o + b) - orbitalEnergies(o + c) -
                                                                   orbitalEnergies(o + d);
                                        t4(a, b, c, d) = std::abs(denominator) > 1e-15
                                                             ? t4(a, b, c, d) / denominator
                                                             : 0.0;
                                    }
                        t4 = SpinSum444(t4);
                        const Tensor<double, 0> zt = (z4 * t4).sum();
                        paren += factor * zt(0);

                        //-- z for [Q]: the T2^+ V part, ab,cd over the pairs --
                        zb.setZero();
                        for (const auto &pos: PAIRS) {
                            const Tensor2 oovvPQ = Chip2(oovv, occ[pos[0]], occ[pos[1]]);
                            const Tensor2 t2RS = Chip2(t2, occ[pos[2]], occ[pos[3]]);
                            AddAtPositions(zb, Einsum<Indices<A, B>, Indices<C, D>, Out>(oovvPQ, t2RS), pos);
                        }
                        const Tensor<double, 0> bt = (zb * t4).sum();
                        bracket += factor * bt(0);
                    }
        }
        return {bracket / 12.0, (paren + bracket) / 12.0};
    }
    //
    RCCSDT_Wfn RCCSDT_Q(const HFWfn &rhfWfn, const Integrals::MolInts &mints,
                        const DH::Thread *thread, std::stringstream *console) {
        const RCCSDT_Integrals ints = MakeRCCSDTIntegrals(rhfWfn, mints);
        RCCSDT_Wfn wfn = SolveRCCSDT_DIIS(ints, rhfWfn.Ep_Alpha, thread, console);
        if (!wfn.converged)
            return wfn;
        const QuadruplesCorrection q = RCCSDT_QuadruplesCorrection(ints, rhfWfn.Ep_Alpha, wfn.t2, wfn.t3, thread);
        wfn.E_Q_Bracket = q.bracket;
        wfn.E_Q = q.paren;
        if (console)
            *console << "E[Q] = " << q.bracket << " hartrees\n"
                    << "E(Q) = " << q.paren << " hartrees\n"
                    << "E(Total) = E(Hartree Fock) + E(CCSDT) + E(Q) = " << rhfWfn.E_HF + wfn.E_CC + q.paren
                    << " hartrees\n\n\n";
        return wfn;
    }
    //
    //
}
