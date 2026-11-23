#include<Quantum/Q_PCH.h>
//
#include <fmt/format.h>
//
#include "DiracCC.h"
#include "Quantum/HF/DIIS.h"
#include "Tensor/TensorEinsum.h"
#include "Tensor/TensorParallel.h"
#include "Tensor/TensorSlice.h"
#include "Dahlia/Tools/Threading.h"
#include "Utilities/Profiler.h"
#include "Utilities/Progress.h"

//
//
namespace SCESS::DC {
    //
    //
    using namespace Eigen;
    //
    //
    namespace {
        //Index labels: AO (M, N, K, L), molecular spinor positions (P, Q, R, S), occupied (I, J, Mo, No) and
        //virtual (A, B, E, F) spinors, and the blocks of the slices (O1-O4, V1-V4)
        enum : Idx {
            M, N, K, L,
            P, Q, R, S,
            I, J, Mo, No,
            A, B, E, F,
            O1, O2, O3, O4, V1, V2, V3, V4
        };
        //
        CTensor2 ToTensor(const MatrixXcd &m) {
            CTensor2 t(m.rows(), m.cols());
            Map<MatrixXcd>(t.data(), m.rows(), m.cols()) = m;
            return t;
        }
        //
        //t.transpose(1, 0, 2, 3) and t.transpose(0, 1, 3, 2) of numpy
        CTensor4 SwapFirst(const CTensor4 &t) {
            return Einsum<Indices<Q, P, R, S>, Indices<P, Q, R, S> >(t);
        }

        CTensor4 SwapLast(const CTensor4 &t) {
            return Einsum<Indices<P, Q, S, R>, Indices<P, Q, R, S> >(t);
        }

        CTensor4 Conj(const CTensor4 &t) {
            return t.conjugate();
        }
        //
        //(pq|rs) = sum conj(C1_mu,p) C2_nu,q conj(C3_ka,r) C4_la,s (mu nu|ka la), one index at a time
        CTensor4 Transform(const Integrals::LibCint::ComplexTEI &ao, const MatrixXcd &C1, const MatrixXcd &C2,
                           const MatrixXcd &C3, const MatrixXcd &C4) {
            const CTensor2 c1 = ToTensor(C1.conjugate()), c2 = ToTensor(C2);
            const CTensor2 c3 = ToTensor(C3.conjugate()), c4 = ToTensor(C4);
            CTensor4 t = Einsum<Indices<M, N, K, L>, Indices<M, P>, Indices<P, N, K, L> >(ao, c1);
            t = Einsum<Indices<P, N, K, L>, Indices<N, Q>, Indices<P, Q, K, L> >(t, c2);
            t = Einsum<Indices<P, Q, K, L>, Indices<K, R>, Indices<P, Q, R, L> >(t, c3);
            return Einsum<Indices<P, Q, R, L>, Indices<L, S>, Indices<P, Q, R, S> >(t, c4);
        }
        //
        //t1 (x) t1 antisymmetrised, as PySCF's make_tau: tau = t2 + fac P(ij) P(ab) t1_ia t1_jb / 2
        CTensor4 MakeTau(const CTensor4 &t2, const CTensor2 &t1, double fac) {
            const Index o = t1.dimension(0), v = t1.dimension(1);
            CTensor4 tau = t2;
            for (Index b = 0; b < v; b++)
                for (Index a = 0; a < v; a++)
                    for (Index j = 0; j < o; j++)
                        for (Index i = 0; i < o; i++)
                            tau(i, j, a, b) += fac * 0.5 * (t1(i, a) * t1(j, b) - t1(j, a) * t1(i, b) -
                                                            t1(i, b) * t1(j, a) + t1(j, b) * t1(i, a));
            return tau;
        }
        //
        //The CCSD energy (PySCF gccsd.energy), complex
        Complex Energy(const SpinorIntegrals &ints, const CTensor2 &fov, const CTensor2 &t1, const CTensor4 &t2) {
            const Eigen::Tensor<Complex, 0> e1 = Einsum<Indices<I, A>, Indices<I, A>, Indices<> >(fov, t1);
            const Eigen::Tensor<Complex, 0> e2 = Einsum<Indices<I, J, A, B>, Indices<I, J, A, B>, Indices<> >(
                t2, ints.oovv);
            const CTensor2 x = Einsum<Indices<I, A>, Indices<I, J, A, B>, Indices<J, B> >(t1, ints.oovv);
            const Eigen::Tensor<Complex, 0> e3 = Einsum<Indices<J, B>, Indices<J, B>, Indices<> >(t1, x);
            return e1() + 0.25 * e2() + 0.5 * e3();
        }
        //
        VectorXcd Pack(const CTensor2 &t1, const CTensor4 &t2) {
            VectorXcd v(t1.size() + t2.size());
            v.head(t1.size()) = Map<const VectorXcd>(t1.data(), t1.size());
            v.tail(t2.size()) = Map<const VectorXcd>(t2.data(), t2.size());
            return v;
        }

        void Unpack(const VectorXcd &v, CTensor2 &t1, CTensor4 &t2) {
            Map<VectorXcd>(t1.data(), t1.size()) = v.head(t1.size());
            Map<VectorXcd>(t2.data(), t2.size()) = v.tail(t2.size());
        }
    }
    //
    //
    SpinorIntegrals MakeSpinorIntegrals(const HF::DiracInts &ints, const HF::DHF_Wfn &dhf, const ActiveSpace &active,
                                        const DH::Thread *thread, std::stringstream *console) {
        SCESS_PROFILE_SCOPE("DC/Spinor integral transformation");
        const Index n2c = ints.n2c;
        const Index nElectrons = dhf.occupation.sum();
        const Index nFrozen = (Index) active.frozenCore;
        if (nFrozen >= nElectrons)
            throw std::invalid_argument("Every electron would be frozen");
        if (dhf.includeSSSS && ints.SSSS.size() == 0)
            throw std::invalid_argument("The (SS|SS) integrals of the DHF calculation are missing");

        //The positive energy spinors: occupied first, then the virtual ones (in order of energy)
        const Index firstOccupied = dhf.nNegative;
        const Index firstVirtual = firstOccupied + nElectrons;
        Index nVirt = 0;
        while (firstVirtual + nVirt < dhf.energies.size() &&
               dhf.energies(firstVirtual + nVirt) <= active.virtualCutoff)
            nVirt++;
        if (nVirt == 0)
            throw std::invalid_argument("No virtual spinors are below the virtual cutoff");

        SpinorIntegrals result;
        result.nOcc = nElectrons - nFrozen;
        result.nVirt = nVirt;
        result.nFrozen = nFrozen;
        result.nDeleted = dhf.energies.size() - firstVirtual - nVirt;
        const Index first = firstOccupied + nFrozen, nAct = result.nOcc + nVirt;
        if (console)
            *console << fmt::format("Correlating {} occupied and {} virtual spinors ({} frozen core, {} virtual "
                                    "spinors above the cutoff left out)\n", result.nOcc, nVirt, nFrozen,
                                    result.nDeleted);

        const MatrixXcd C = dhf.C.middleCols(first, nAct);
        const MatrixXcd CL = C.topRows(n2c), CS = C.bottomRows(n2c);
        result.energies = dhf.energies.segment(first, nAct);
        result.fock = ToTensor(C.adjoint() * dhf.F * C);

        //(pq|rs) over the active spinors from the (LL|LL), (SS|LL), (LL|SS) and (SS|SS) blocks, with
        //(LL|SS)_pqrs = (SS|LL)_rspq
        CTensor4 phys;
        {
            CTensor4 chem = Transform(ints.LLLL, CL, CL, CL, CL);
            if (thread && thread->ShouldStop())
                return {};
            {
                const CTensor4 ssll = Transform(ints.SSLL, CS, CS, CL, CL);
                Parallel(chem) += ssll + Einsum<Indices<R, S, P, Q>, Indices<P, Q, R, S> >(ssll);
            }
            if (dhf.includeSSSS)
                Parallel(chem) += Transform(ints.SSSS, CS, CS, CS, CS);
            if (thread && thread->ShouldStop())
                return {};

            //<pq||rs> = (pr|qs) - (ps|qr)
            phys.resize(nAct, nAct, nAct, nAct);
            Parallel(phys) = Einsum<Indices<P, R, Q, S>, Indices<P, Q, R, S> >(chem) -
                             Einsum<Indices<P, S, Q, R>, Indices<P, Q, R, S> >(chem);
        }

        const Index o = result.nOcc, v = nVirt;
        const TensorSliceIndices idxs = {
            {O1, {0, o}}, {O2, {0, o}}, {O3, {0, o}}, {O4, {0, o}},
            {V1, {o, v}}, {V2, {o, v}}, {V3, {o, v}}, {V4, {o, v}}
        };
        result.oooo = Slice<Indices<O1, O2, O3, O4> >(idxs, phys);
        result.ooov = Slice<Indices<O1, O2, O3, V1> >(idxs, phys);
        result.oovv = Slice<Indices<O1, O2, V1, V2> >(idxs, phys);
        result.ovov = Slice<Indices<O1, V1, O2, V2> >(idxs, phys);
        result.ovvo = Slice<Indices<O1, V1, V2, O2> >(idxs, phys);
        result.ovvv = Slice<Indices<O1, V1, V2, V3> >(idxs, phys);
        result.vvvv = Slice<Indices<V1, V2, V3, V4> >(idxs, phys);
        return result;
    }
    //
    //
    double MP2(const SpinorIntegrals &ints) {
        const Index o = ints.nOcc, v = ints.nVirt;
        double e = 0.0;
        for (Index b = 0; b < v; b++)
            for (Index a = 0; a < v; a++)
                for (Index j = 0; j < o; j++)
                    for (Index i = 0; i < o; i++)
                        e += std::norm(ints.oovv(i, j, a, b)) /
                        (ints.energies(i) + ints.energies(j) - ints.energies(o + a) - ints.energies(o + b));
        return 0.25 * e;
    }
    //
    //
    CCSDResult CCSD(const SpinorIntegrals &ints, double convergeLimit, size_t maxIterations,
                    const DH::Thread *thread, std::stringstream *console) {
        SCESS_PROFILE_SCOPE("DC/CCSD iterations");
        const Index o = ints.nOcc, v = ints.nVirt;
        const VectorXd eO = ints.energies.head(o), eV = ints.energies.tail(v);

        CTensor2 fov(o, v), foo(o, o), fvv(v, v);
        for (Index i = 0; i < o; i++) {
            for (Index a = 0; a < v; a++)
                fov(i, a) = ints.fock(i, o + a);
            for (Index j = 0; j < o; j++)
                foo(i, j) = ints.fock(i, j);
        }
        for (Index a = 0; a < v; a++)
            for (Index b = 0; b < v; b++)
                fvv(a, b) = ints.fock(o + a, o + b);
        const CTensor2 fovConj = fov.conjugate();
        const CTensor4 oovvConj = Conj(ints.oovv), ovvvConj = Conj(ints.ovvv), ooovConj = Conj(ints.ooov);
        //<ia||bj> and <ij||ak> as PySCF's cc_Wovvo forms them
        const CTensor4 ovvo = -SwapLast(ints.ovov);
        const CTensor4 oovo = -SwapLast(ints.ooov);

        CTensor2 eia(o, v);
        for (Index a = 0; a < v; a++)
            for (Index i = 0; i < o; i++)
                eia(i, a) = eO(i) - eV(a);
        CTensor4 eijab(o, o, v, v);
        for (Index b = 0; b < v; b++)
            for (Index a = 0; a < v; a++)
                for (Index j = 0; j < o; j++)
                    for (Index i = 0; i < o; i++)
                        eijab(i, j, a, b) = eia(i, a) + eia(j, b);

        //MP2 amplitudes as the guess
        CTensor2 t1 = fovConj / eia;
        CTensor4 t2 = oovvConj / eijab;

        //One Jacobi update of the amplitudes (PySCF gccsd.update_amps)
        auto Update = [&](const CTensor2 &t1, const CTensor4 &t2, CTensor2 &t1new, CTensor4 &t2new) {
            const CTensor4 tau = MakeTau(t2, t1, 1.0);
            const CTensor4 tauTilde = MakeTau(t2, t1, 0.5);

            // -- Intermediates (PySCF gintermediates cc_*) --
            CTensor2 Fov = fov + Einsum<Indices<No, F>, Indices<Mo, No, E, F>, Indices<Mo, E> >(t1, ints.oovv);

            CTensor2 Fvv = fvv
                           - 0.5 * Einsum<Indices<Mo, E>, Indices<Mo, A>, Indices<A, E> >(fov, t1)
                           + Einsum<Indices<Mo, F>, Indices<Mo, A, F, E>, Indices<A, E> >(t1, ints.ovvv)
                           - 0.5 * Einsum<Indices<Mo, No, A, F>, Indices<Mo, No, E, F>, Indices<A, E> >(
                               tauTilde, ints.oovv);

            CTensor2 Foo = foo
                           + 0.5 * Einsum<Indices<Mo, E>, Indices<I, E>, Indices<Mo, I> >(fov, t1)
                           + Einsum<Indices<No, E>, Indices<Mo, No, I, E>, Indices<Mo, I> >(t1, ints.ooov)
                           + 0.5 * Einsum<Indices<I, No, E, F>, Indices<Mo, No, E, F>, Indices<Mo, I> >(
                               tauTilde, ints.oovv);

            CTensor4 Woooo;
            {
                const CTensor4 tmp = Einsum<Indices<J, E>, Indices<Mo, No, I, E>, Indices<Mo, No, I, J> >(
                    t1, ints.ooov);
                Woooo = ints.oooo + tmp - SwapLast(tmp)
                        + 0.25 * Einsum<Indices<I, J, E, F>, Indices<Mo, No, E, F>, Indices<Mo, No, I, J> >(
                            tau, ints.oovv);
            }
            CTensor4 Wvvvv;
            {
                const CTensor4 tmp = Einsum<Indices<Mo, B>, Indices<Mo, A, F, E>, Indices<B, A, F, E> >(
                    t1, ints.ovvv);
                Wvvvv = ints.vvvv - tmp + SwapFirst(tmp)
                        + 0.25 * Einsum<Indices<Mo, No, A, B>, Indices<Mo, No, E, F>, Indices<A, B, E, F> >(
                            tau, ints.oovv);
            }
            CTensor4 Wovvo;
            {
                const CTensor4 x = Einsum<Indices<No, B>, Indices<Mo, No, E, F>, Indices<Mo, B, E, F> >(
                    t1, ints.oovv);
                Wovvo = Einsum<Indices<J, F>, Indices<Mo, B, E, F>, Indices<Mo, B, E, J> >(t1, ints.ovvv)
                        - Einsum<Indices<No, B>, Indices<Mo, No, E, J>, Indices<Mo, B, E, J> >(t1, oovo)
                        - 0.5 * Einsum<Indices<J, No, F, B>, Indices<Mo, No, E, F>, Indices<Mo, B, E, J> >(
                            t2, ints.oovv)
                        - Einsum<Indices<J, F>, Indices<Mo, B, E, F>, Indices<Mo, B, E, J> >(t1, x)
                        + ovvo;
            }

            //Move the orbital energies to the other side
            for (Index a = 0; a < v; a++)
                Fvv(a, a) -= eV(a);
            for (Index i = 0; i < o; i++)
                Foo(i, i) -= eO(i);

            // -- T1 --
            t1new = Einsum<Indices<I, E>, Indices<A, E>, Indices<I, A> >(t1, Fvv)
                    - Einsum<Indices<Mo, A>, Indices<Mo, I>, Indices<I, A> >(t1, Foo)
                    + Einsum<Indices<I, Mo, A, E>, Indices<Mo, E>, Indices<I, A> >(t2, Fov)
                    - Einsum<Indices<No, F>, Indices<No, A, I, F>, Indices<I, A> >(t1, ints.ovov)
                    - 0.5 * Einsum<Indices<I, Mo, E, F>, Indices<Mo, A, E, F>, Indices<I, A> >(t2, ints.ovvv)
                    - 0.5 * Einsum<Indices<Mo, No, A, E>, Indices<Mo, No, I, E>, Indices<I, A> >(t2, ints.ooov)
                    + fovConj;

            // -- T2 --
            {
                const CTensor2 Ftmp = Fvv - 0.5 * Einsum<Indices<Mo, B>, Indices<Mo, E>, Indices<B, E> >(t1, Fov);
                const CTensor4 tmp = Einsum<Indices<I, J, A, E>, Indices<B, E>, Indices<I, J, A, B> >(t2, Ftmp);
                t2new = tmp - SwapLast(tmp);
            }
            {
                const CTensor2 Ftmp = Foo + 0.5 * Einsum<Indices<J, E>, Indices<Mo, E>, Indices<Mo, J> >(t1, Fov);
                const CTensor4 tmp = Einsum<Indices<I, Mo, A, B>, Indices<Mo, J>, Indices<I, J, A, B> >(t2, Ftmp);
                t2new -= tmp - SwapFirst(tmp);
            }
            t2new += oovvConj;
            t2new += 0.5 * Einsum<Indices<Mo, No, A, B>, Indices<Mo, No, I, J>, Indices<I, J, A, B> >(tau, Woooo);
            t2new += 0.5 * Einsum<Indices<I, J, E, F>, Indices<A, B, E, F>, Indices<I, J, A, B> >(tau, Wvvvv);
            {
                CTensor4 tmp = Einsum<Indices<I, Mo, A, E>, Indices<Mo, B, E, J>, Indices<I, J, A, B> >(t2, Wovvo);
                const CTensor4 y = Einsum<Indices<I, E>, Indices<Mo, B, J, E>, Indices<I, Mo, B, J> >(
                    t1, ints.ovov);
                tmp += Einsum<Indices<Mo, A>, Indices<I, Mo, B, J>, Indices<I, J, A, B> >(t1, y);
                tmp = (tmp - SwapFirst(tmp)).eval();
                tmp = (tmp - SwapLast(tmp)).eval();
                t2new += tmp;
            }
            {
                const CTensor4 tmp = Einsum<Indices<I, E>, Indices<J, E, B, A>, Indices<I, J, A, B> >(t1, ovvvConj);
                t2new += tmp - SwapFirst(tmp);
            }
            {
                const CTensor4 tmp = Einsum<Indices<Mo, A>, Indices<I, J, Mo, B>, Indices<I, J, A, B> >(
                    t1, ooovConj);
                t2new -= tmp - SwapLast(tmp);
            }

            t1new = (t1new / eia).eval();
            t2new = (t2new / eijab).eval();
        };

        CCSDResult result;
        Complex E = Energy(ints, fov, t1, t2);
        if (console)
            *console << fmt::format("DC-CCSD: {} occupied and {} virtual spinors\n   E(MP2 guess) = {:.12f}\n", o,
                                    v, E.real());

        HF::BasicFockDIIS<MatrixXcd> diis(8);
        const double normLimit = std::sqrt(convergeLimit) / 10.0;
        CTensor2 t1new;
        CTensor4 t2new;
        for (size_t iteration = 1; iteration <= maxIterations; iteration++) {
            if (thread && thread->ShouldStop())
                return {};
            Update(t1, t2, t1new, t2new);

            const VectorXcd previous = Pack(t1, t2);
            VectorXcd next = Pack(t1new, t2new);
            const double dNorm = (next - previous).norm();
            diis.Add({next}, {next - previous});
            if (diis.Size() >= 2)
                next = diis.Extrapolate()[0];
            Unpack(next, t1, t2);

            const Complex Enew = Energy(ints, fov, t1, t2);
            const double dE = std::abs(Enew.real() - E.real());
            E = Enew;
            if (console)
                *console << fmt::format("   DC-CCSD({}): E = {:.12f}      dE = {:.3e}      |dt| = {:.3e}\n",
                                        iteration, E.real(), dE, dNorm);
            Progress::Report(Progress::ENERGY_PLOT, "E(DC-CCSD correlation)", (double) iteration, E.real());
            Progress::Report(Progress::CONVERGENCE_PLOT, "|dE|", (double) iteration, dE);
            Progress::Report(Progress::CONVERGENCE_PLOT, "|dt|", (double) iteration, dNorm);
            if (dE < convergeLimit && dNorm < normLimit) {
                result.converged = true;
                break;
            }
        }

        result.E_CCSD = E.real();
        result.E_CCSD_Imag = E.imag();
        result.t1 = std::move(t1);
        result.t2 = std::move(t2);
        if (console) {
            if (result.converged)
                *console << fmt::format("---- DC-CCSD converged ----\n  E(DC-CCSD correlation) = {:.12f} "
                                        "(imaginary part {:.1e})\n", result.E_CCSD, result.E_CCSD_Imag);
            else
                *console << "!!! DC-CCSD failed to converge !!!\n";
        }
        return result;
    }
    //
    //
    double TriplesCorrection(const SpinorIntegrals &ints, const CTensor2 &t1, const CTensor4 &t2,
                             const DH::Thread *thread) {
        SCESS_PROFILE_SCOPE("DC/(T)");
        const Index o = ints.nOcc, v = ints.nVirt, o2 = o * o;
        const VectorXd eO = ints.energies.head(o), eV = ints.energies.tail(v);

        //The arrays of PySCF's gccsd_t, laid out so that each (a, b, c) needs contiguous matrices:
        //  t2ae(e, j, k, a)  = t2(j, k, a, e)                   (w term 1, per a: v x o^2)
        //  bce(e, i, b, c)   = conj <ie||cb>  (bcei[b, c, e, i]) (w term 1, per (b, c): v x o)
        //  mjka(m, j, k, a)  = conj <jk||ma>  (majk[m, a, j, k]) (w term 2, per a: o x o^2)
        //  t2 itself gives t2T[b, c, i, m] = t2(i, m, b, c) (per (b, c): o x o)
        const CTensor4 t2ae = Einsum<Indices<J, K, A, E>, Indices<E, J, K, A> >(t2);
        const CTensor4 bce = Einsum<Indices<I, E, R, Q>, Indices<E, I, Q, R> >(Conj(ints.ovvv));
        const CTensor4 mjka = Einsum<Indices<J, K, Mo, A>, Indices<Mo, J, K, A> >(Conj(ints.ooov));
        const CTensor4 oovvConj = Conj(ints.oovv);

        auto Slab = [](const CTensor4 &t, Index rows, Index cols, Index slab) {
            return Map<const MatrixXcd>(t.data() + slab * rows * cols, rows, cols);
        };

        //w and v of PySCF's get_wv, each indexed (i, j + o k)
        auto GetWV = [&](Index a, Index b, Index c, MatrixXcd &w, MatrixXcd &vv) {
            //w_ijk = sum_e t2(j,k,a,e) conj<ie||cb> - sum_m t2(i,m,b,c) conj<jk||ma>
            w.noalias() = Slab(bce, v, o, b + v * c).transpose() * Slab(t2ae, v, o2, a);
            w.noalias() -= Slab(t2, o, o, b + v * c) * Slab(mjka, o, o2, a);
            //v_ijk = t1(i,a) conj<jk||bc> + f(a,i) t2(j,k,b,c) + w_ijk
            const Map<const VectorXcd> bcjk(oovvConj.data() + (b + v * c) * o2, o2);
            const Map<const VectorXcd> t2bc(t2.data() + (b + v * c) * o2, o2);
            VectorXcd fai(o);
            for (Index i = 0; i < o; i++)
                fai(i) = ints.fock(o + a, i);
            vv = w;
            vv.noalias() += Map<const VectorXcd>(t1.data() + a * o, o) * bcjk.transpose();
            vv.noalias() += fai * t2bc.transpose();
            //w = w + w.transpose(2,0,1) + w.transpose(1,2,0): w_ijk + w_jki + w_kij
            MatrixXcd wp(o, o2);
            for (Index k = 0; k < o; k++)
                for (Index j = 0; j < o; j++)
                    for (Index i = 0; i < o; i++)
                        wp(i, j + o * k) = w(i, j + o * k) + w(j, k + o * i) + w(k, i + o * j);
            w = std::move(wp);
        };

        std::vector<Complex> partial(NumComputeThreads(), 0.0);
        ParallelForDynamic((size_t) v, [&](size_t item, int threadIdx) {
            if (thread && thread->ShouldStop())
                return;
            //The largest a have the most (b, c) pairs, so they go first
            const Index a = v - 1 - (Index) item;
            MatrixXcd wabc, vabc, wcab, vcab, wbac, vbac;
            Complex sum = 0.0;
            for (Index b = 0; b < a; b++)
                for (Index c = 0; c < b; c++) {
                    GetWV(a, b, c, wabc, vabc);
                    GetWV(c, a, b, wcab, vcab);
                    GetWV(b, a, c, wbac, vbac);
                    const double eabc = eV(a) + eV(b) + eV(c);
                    for (Index k = 0; k < o; k++)
                        for (Index j = 0; j < o; j++)
                            for (Index i = 0; i < o; i++) {
                                const Index jk = j + o * k;
                                const Complex w = (wabc(i, jk) + wcab(i, jk) - wbac(i, jk)) /
                                                  (eO(i) + eO(j) + eO(k) - eabc);
                                const Complex vt = vabc(i, jk) + vcab(i, jk) - vbac(i, jk);
                                sum += w * std::conj(vt);
                            }
                }
            partial[threadIdx] += sum;
        });

        Complex et = 0.0;
        for (const Complex &p: partial)
            et += p;
        return (et / 2.0).real();
    }
    //
    //
}
