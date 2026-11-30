#include <Quantum/Q_PCH.h>
//
#include "Dahlia/Tools/Threading.h"
//
#include <cfloat>
#include <numeric>

#include "Quantum/CC/AmplitudeDIIS.h"
#include "Quantum/CC/Generic/Diagrams.h"
#include "Quantum/CC/Generic/GenericCC.h"
#include "Quantum/HF/HF.h"
#include "Quantum/Integrals/IntegralTransforms.h"
#include "Quantum/Integrals/Integrals.h"
#include "Tensor/TensorEinsum.h"
#include "Tensor/TensorSlice.h"
#include "Utilities/Profiler.h"
#include "Utilities/Progress.h"

namespace SCESS::CC::Generic {
    using Eigen::MatrixXd;
    using Eigen::VectorXd;
    //
    //
    namespace {
        using Tensor2 = Eigen::Tensor<double, 2>;
        using Tensor4 = Eigen::Tensor<double, 4>;

        enum { P, Q, R, S, T, U, V, W, I, A };

        //The blocks of the normal-ordered Hamiltonian, indexed by HamiltonianBlock::Id(), in the slot layout of
        //HamiltonianBlock (upper occupied, upper virtual, lower occupied, lower virtual)
        using Blocks = std::vector<DynamicTensor>;

        Blocks MakeBlocks(const MatrixXd &f, const Tensor4 &g, Index nOcc, Index nVirt) {
            Blocks blocks(13);
            const auto range = [nOcc, nVirt](Space space) {
                return space == Space::Occupied ? std::pair<Index, Index>{0, nOcc} : std::pair<Index, Index>{
                    nOcc, nVirt
                };
            };
            for (int twoBody = 0; twoBody <= 1; twoBody++) {
                const int maxOcc = twoBody ? 2 : 1;
                for (int uo = 0; uo <= maxOcc; uo++)
                    for (int lo = 0; lo <= maxOcc; lo++) {
                        const HamiltonianBlock h{(bool) twoBody, uo, lo};
                        const std::vector<Space> spaces = h.SlotSpaces();
                        std::vector<Index> dims, offsets;
                        for (Space space: spaces) {
                            offsets.push_back(range(space).first);
                            dims.push_back(range(space).second);
                        }
                        DynamicTensor block(dims);
                        double *data = block.Data();
                        Index n = 0;
                        if (twoBody) {
                            for (Index s = 0; s < dims[3]; s++)
                                for (Index r = 0; r < dims[2]; r++)
                                    for (Index q = 0; q < dims[1]; q++)
                                        for (Index p = 0; p < dims[0]; p++)
                                            data[n++] = g(offsets[0] + p, offsets[1] + q, offsets[2] + r,
                                                          offsets[3] + s);
                        } else {
                            for (Index q = 0; q < dims[1]; q++)
                                for (Index p = 0; p < dims[0]; p++)
                                    data[n++] = f(offsets[0] + p, offsets[1] + q);
                        }
                        blocks[h.Id()] = std::move(block);
                    }
            }
            return blocks;
        }

        //The Hamiltonian dressed by T1, H~ = e^(-T1) H e^(T1): with x = 1 - t1^T (virtual-occupied block) and
        //y = 1 + t1 (occupied-virtual block), g~_pqrs = x_pt x_qu y_rv y_sw g_tuvw and f~ = x f' y^T with
        //f'_rs = f_rs + <ri||sa> t_ia (the spin-orbital form of PySCF's update_fock and update_eris)
        Blocks DressedBlocks(const SpinOrbitalSystem &system, const DynamicTensor &t1) {
            SCESS_PROFILE_SCOPE("CC(n)/T1 dressing");
            const Index o = system.nOcc, v = system.nVirt, n = o + v;
            const Eigen::Map<const MatrixXd> t1Matrix(t1.Data(), o, v);
            MatrixXd x = MatrixXd::Identity(n, n), y = MatrixXd::Identity(n, n);
            x.block(o, 0, v, o) -= t1Matrix.transpose();
            y.block(0, o, o, v) += t1Matrix;

            const TensorSliceIndices idxs = {{R, {0, n}}, {S, {0, n}}, {I, {0, o}}, {A, {o, v}}};
            const Tensor4 risa = Evaluate(Slice<Indices<R, I, S, A> >(idxs, system.g));
            const Eigen::TensorMap<const Tensor2> t1Tensor(t1.Data(), o, v);
            const Tensor2 t1Copy = t1Tensor;
            //risa,ia->rs
            const Tensor2 dressing = Einsum<Indices<R, I, S, A>, Indices<I, A>, Indices<R, S> >(risa, t1Copy);
            const MatrixXd fock = system.fock + Eigen::Map<const MatrixXd>(dressing.data(), n, n);
            const MatrixXd dressedFock = x * fock * y.transpose();

            const Tensor2 xT = MatrixToTensor(x), yT = MatrixToTensor(y);
            //pt,tqrs->pqrs then qu,purs->pqrs, rv,pqvs->pqrs and sw,pqrw->pqrs
            Tensor4 g = Einsum<Indices<P, T>, Indices<T, Q, R, S>, Indices<P, Q, R, S> >(xT, system.g);
            g = Einsum<Indices<Q, U>, Indices<P, U, R, S>, Indices<P, Q, R, S> >(xT, g);
            g = Einsum<Indices<R, V>, Indices<P, Q, V, S>, Indices<P, Q, R, S> >(yT, g);
            g = Einsum<Indices<S, W>, Indices<P, Q, R, W>, Indices<P, Q, R, S> >(yT, g);
            return MakeBlocks(dressedFock, g, o, v);
        }

        Index Power(Index base, int exponent) {
            Index p = 1;
            for (int i = 0; i < exponent; i++)
                p *= base;
            return p;
        }

        //An amplitude or residual tensor of rank k: (o^k, v^k)
        DynamicTensor AmplitudeTensor(Index o, Index v, int k) {
            std::vector<Index> dims(2 * k);
            for (int i = 0; i < k; i++) {
                dims[i] = o;
                dims[k + i] = v;
            }
            return DynamicTensor(dims);
        }

        //Evaluates one term into acc, which is indexed by the term's external labels. The cluster operators are
        //contracted one at a time onto H in the order with the fewest operations.
        void AccumulateTerm(const Term &term, const Blocks &blocks, const std::vector<DynamicTensor> &t, Index o,
                            Index v, DynamicTensor &acc) {
            const auto dim = [&term, o, v](Label l) {
                return term.labelSpace[l] == Space::Occupied ? (double) o : (double) v;
            };
            const size_t r = term.vertices.size();
            std::vector<size_t> order(r), best;
            std::iota(order.begin(), order.end(), 0);
            double bestCost = DBL_MAX;
            do {
                Labels current = term.hLabels;
                double cost = 0.0;
                for (size_t j: order) {
                    const Labels &lb = term.vertexLabels[j];
                    Labels all = current, next;
                    for (Label l: lb)
                        if (std::find(all.begin(), all.end(), l) == all.end())
                            all.push_back(l);
                    double flops = 1.0;
                    for (Label l: all)
                        flops *= dim(l);
                    cost += flops;
                    for (Label l: current)
                        if (std::find(lb.begin(), lb.end(), l) == lb.end())
                            next.push_back(l);
                    for (Label l: lb)
                        if (std::find(current.begin(), current.end(), l) == current.end())
                            next.push_back(l);
                    current = next;
                }
                if (cost < bestCost) {
                    bestCost = cost;
                    best = order;
                }
            } while (std::next_permutation(order.begin(), order.end()));

            const DynamicTensor &h = blocks[term.h.Id()];
            if (r == 0) {
                AddPermuted(acc, h, PermutationBetween(term.hLabels, term.external), term.coefficient);
                return;
            }
            DynamicTensor current;
            Labels labels;
            for (size_t step = 0; step < r; step++) {
                const size_t j = best[step];
                const DynamicTensor &tj = t[term.vertices[j].rank - 1];
                Labels outLabels;
                current = step == 0
                              ? Contract(h, term.hLabels, tj, term.vertexLabels[j], outLabels)
                              : Contract(current, labels, tj, term.vertexLabels[j], outLabels);
                labels = std::move(outLabels);
            }
            AddPermuted(acc, current, PermutationBetween(labels, term.external), term.coefficient);
        }

        //The antisymmetric sum of the terms of a projection of rank m
        DynamicTensor EvaluateProjection(const std::vector<Term> &terms, int m, const Blocks &blocks,
                                         const std::vector<DynamicTensor> &t, Index o, Index v,
                                         const DH::Thread *thread) {
            DynamicTensor acc = AmplitudeTensor(o, v, m);
            for (const Term &term: terms) {
                if (thread && thread->ShouldStop())
                    return acc;
                AccumulateTerm(term, blocks, t, o, v, acc);
            }
            return Antisymmetrise(acc, m);
        }

        //r / (e_i1 + ... + e_im - e_a1 - ... - e_am)
        void DivideByDenominators(DynamicTensor &r, int m, const VectorXd &energies, Index o) {
            const int rank = 2 * m;
            std::vector<Index> idx(rank, 0);
            double *data = r.Data();
            const Index size = r.Size();
            const auto denominator = [&]() {
                double d = 0.0;
                for (int k = 0; k < m; k++)
                    d += energies(idx[k]) - energies(o + idx[m + k]);
                return d;
            };
            for (Index n = 0; n < size; n++) {
                data[n] /= denominator();
                for (int k = 0; k < rank; k++) {
                    if (++idx[k] < r.Dimension(k))
                        break;
                    idx[k] = 0;
                }
            }
        }

        //E = f_ia t_ia + 1/4 <ij||ab> t_ijab + 1/2 <ij||ab> t_ia t_jb
        double CorrelationEnergy(const SpinOrbitalSystem &system, const std::vector<DynamicTensor> &t) {
            const Index o = system.nOcc, v = system.nVirt;
            const DynamicTensor &t1 = t[0];
            double E = 0.0;
            for (Index a = 0; a < v; a++)
                for (Index i = 0; i < o; i++) {
                    const Index idx[2] = {i, a};
                    E += system.fock(i, o + a) * t1(idx);
                }
            const bool doubles = t.size() >= 2;
            for (Index b = 0; b < v; b++)
                for (Index a = 0; a < v; a++)
                    for (Index j = 0; j < o; j++)
                        for (Index i = 0; i < o; i++) {
                            const double g = system.g(i, j, o + a, o + b);
                            const Index ia[2] = {i, a}, jb[2] = {j, b};
                            E += 0.5 * g * t1(ia) * t1(jb);
                            if (doubles) {
                                const Index ijab[4] = {i, j, a, b};
                                E += 0.25 * g * t[1](ijab);
                            }
                        }
            return E;
        }

        VectorXd Flatten(const std::vector<DynamicTensor> &t) {
            Index size = 0;
            for (const DynamicTensor &tk: t)
                size += tk.Size();
            VectorXd v(size);
            Index offset = 0;
            for (const DynamicTensor &tk: t) {
                v.segment(offset, tk.Size()) = tk.Vector();
                offset += tk.Size();
            }
            return v;
        }

        void Unflatten(const VectorXd &v, std::vector<DynamicTensor> &t) {
            Index offset = 0;
            for (DynamicTensor &tk: t) {
                tk.Vector() = v.segment(offset, tk.Size());
                offset += tk.Size();
            }
        }

        //The CC(n)(n+1) correction from the converged amplitudes with the bare Hamiltonian
        double PerturbativeCorrection(const SpinOrbitalSystem &system, int n, const std::vector<DynamicTensor> &t,
                                      const DH::Thread *thread, std::stringstream *console) {
            SCESS_PROFILE_SCOPE("CC(n)/Perturbative correction");
            const Index o = system.nOcc, v = system.nVirt;
            const Blocks bare = MakeBlocks(system.fock, system.g, o, v);

            //Leading-order T(n+1) from the products of T(k >= 2) with sum (k - 1) = n - 1
            GenerationOptions source;
            source.projection = n + 1;
            for (int k = 2; k <= n; k++)
                source.clusterRanks.push_back(k);
            source.oneBody = false;
            source.allowNoClusters = false;
            source.acceptRanks = [n](const std::vector<int> &ranks) {
                int order = 0;
                for (int k: ranks)
                    order += k - 1;
                return order == n - 1;
            };
            const std::vector<Term> sourceTerms = GenerateTerms(source);
            std::vector<DynamicTensor> amplitudes = t;
            DynamicTensor tNext = EvaluateProjection(sourceTerms, n + 1, bare, amplitudes, o, v, thread);
            DivideByDenominators(tNext, n + 1, system.energies, o);
            amplitudes.push_back(std::move(tNext));

            //<0| T(j)^+ (V T(n+1))_C |0> for j = n - 1 and n
            double correction = 0.0;
            for (int j = n - 1; j <= n; j++) {
                GenerationOptions energy;
                energy.projection = j;
                energy.clusterRanks = {n + 1};
                energy.oneBody = false;
                energy.allowNoClusters = false;
                const DynamicTensor projected = EvaluateProjection(GenerateTerms(energy), j, bare, amplitudes, o, v,
                                                                   thread);
                double normalisation = 1.0;
                for (int k = 2; k <= j; k++)
                    normalisation *= k * k;
                const double part = t[j - 1].Vector().dot(projected.Vector()) / normalisation;
                if (console)
                    *console << "   <0|T" << j << "^+ (V T" << n + 1 << ")_C|0> = " << part << " hartrees\n";
                correction += part;
            }
            return correction;
        }
    }
    //
    //
    namespace Detail {
        Blocks MakeBlocks(const MatrixXd &f, const Tensor4 &g, Index nOcc, Index nVirt) {
            return Generic::MakeBlocks(f, g, nOcc, nVirt);
        }

        DynamicTensor AmplitudeTensor(Index o, Index v, int k) {
            return Generic::AmplitudeTensor(o, v, k);
        }
    }
    //
    SpinOrbitalSystem MakeSpinOrbitalSystem(const HF::HF_Wfn &rhfWfn, const Integrals::MolInts &mints) {
        SCESS_PROFILE_SCOPE("CC(n)/Spin-orbital integrals");
        SpinOrbitalSystem system;
        const Index nOccSpatial = std::distance(rhfWfn.Occ_Alpha.begin(), std::ranges::find(rhfWfn.Occ_Alpha, 0));
        const Index nSpatial = rhfWfn.C_Alpha.cols();
        system.nOcc = 2 * nOccSpatial;
        system.nVirt = 2 * (nSpatial - nOccSpatial);
        const Tensor4 chem = Integrals::Transforms::TransformTEI(mints.eri, rhfWfn.C_Alpha);
        system.g = Integrals::Transforms::AntisymmetriseIntegrateOutSpinClosedShell(chem);
        //The Fock matrix of the orbitals themselves, f_pq = h_pq + sum_i 2 (pq|ii) - (pi|iq), rather than the
        //(DIIS-extrapolated) one of the last SCF iteration, which differs from it at the SCF convergence
        MatrixXd fockMO = rhfWfn.C_Alpha.transpose() * (mints.T + mints.V) * rhfWfn.C_Alpha;
        for (Index q = 0; q < nSpatial; q++)
            for (Index p = 0; p < nSpatial; p++)
                for (Index i = 0; i < nOccSpatial; i++)
                    fockMO(p, q) += 2.0 * chem(p, q, i, i) - chem(p, i, i, q);
        system.fock = MatrixXd::Zero(2 * nSpatial, 2 * nSpatial);
        system.energies.resize(2 * nSpatial);
        for (Index p = 0; p < 2 * nSpatial; p++) {
            system.energies(p) = rhfWfn.Ep_Alpha(p / 2);
            for (Index q = p % 2; q < 2 * nSpatial; q += 2)
                system.fock(p, q) = fockMO(p / 2, q / 2);
        }
        return system;
    }
    //
    double EstimateMemoryGiB(Index nOcc, Index nVirt, int level, bool perturbative) {
        //Amplitudes, residual and accumulator, the DIIS vectors and the flattened amplitudes of an iteration
        constexpr double COPIES = 14.0;
        double elements = 0.0;
        for (int k = 1; k <= level; k++)
            elements += COPIES * (double) Power(nOcc, k) * (double) Power(nVirt, k);
        if (perturbative)
            elements += 3.0 * (double) Power(nOcc, level + 1) * (double) Power(nVirt, level + 1);
        return elements * sizeof(double) / (1024.0 * 1024.0 * 1024.0);
    }
    //
    std::string MethodName(int level, bool perturbative) {
        static const char LETTERS[] = "SDTQPH";
        std::string name;
        if (level <= 6 && (!perturbative || level <= 5)) {
            name = "CC";
            for (int k = 0; k < level; k++)
                name += LETTERS[k];
            if (perturbative)
                name += std::string("(") + LETTERS[level] + ")";
        } else {
            name = "CC(" + std::to_string(level) + ")";
            if (perturbative)
                name += "(" + std::to_string(level + 1) + ")";
        }
        return name;
    }
    //
    GenericCC_Wfn SolveCC(const SpinOrbitalSystem &system, int requestedLevel, bool perturbative,
                          const DH::Thread *thread, std::stringstream *console, double memoryLimitGiB) {
        constexpr double ENERGY_CONVERGENCE = 1.0E-10;
        constexpr double AMPLITUDE_CONVERGENCE = 1.0E-8;
        constexpr size_t MAX_ITERATIONS = 100;
        constexpr size_t DIIS_START = 2;
        constexpr size_t MAX_DIIS_VECS = 8;

        const Index o = system.nOcc, v = system.nVirt;
        GenericCC_Wfn wfn;
        if (requestedLevel < 1) {
            if (console)
                *console << "!!! The CC excitation level must be at least 1 !!!\n";
            return wfn;
        }
        //Beyond min(o, v) there are no excitations of the level, so CC(n) is full CI
        const int n = (int) std::min<Index>(requestedLevel, std::min(o, v));
        const bool doCorrection = perturbative && n >= 2 && n + 1 <= std::min(o, v);
        wfn.level = n;
        const std::string name = MethodName(n, false);

        const double memory = EstimateMemoryGiB(o, v, n, doCorrection);
        if (console) {
            *console << std::setprecision(12) << "--- Coupled Cluster to excitation level " << n << " (" << name
                    << ") in spin orbitals, from generated equations ---\n"
                    << "   " << o << " occupied and " << v << " virtual spin orbitals, about " << memory
                    << " GiB of amplitudes\n";
            if (n < requestedLevel)
                *console << "   (level " << requestedLevel << " requested: there are no higher excitations, so this "
                        "is full CI)\n";
            if (perturbative && !doCorrection)
                *console << "   (no perturbative correction: it needs a level of at least 2 and a higher one)\n";
        }
        if (memory > memoryLimitGiB) {
            if (console)
                *console << "!!! " << name << " needs about " << memory << " GiB, more than the limit of "
                        << memoryLimitGiB << " GiB !!!\n";
            return wfn;
        }

        //The residual equations of each rank, with T1 absorbed into the Hamiltonian
        std::vector<std::vector<Term> > equations(n);
        size_t nTerms = 0;
        for (int m = 1; m <= n; m++) {
            GenerationOptions options;
            options.projection = m;
            for (int k = 2; k <= n; k++)
                options.clusterRanks.push_back(k);
            equations[m - 1] = GenerateTerms(options);
            nTerms += equations[m - 1].size();
        }
        if (console)
            *console << "   " << nTerms << " generated terms\n";

        //MP2 initial guess: t1 = f_ia / D_ia, t2 = <ij||ab> / D_ijab
        std::vector<DynamicTensor> t;
        for (int k = 1; k <= n; k++)
            t.push_back(AmplitudeTensor(o, v, k));
        {
            const Blocks bare = MakeBlocks(system.fock, system.g, o, v);
            t[0] = bare[HamiltonianBlock{false, 1, 0}.Id()];
            DivideByDenominators(t[0], 1, system.energies, o);
            if (n >= 2) {
                //g(oo|vv) is <ij||ab> indexed (i, j, a, b)
                t[1] = bare[HamiltonianBlock{true, 2, 0}.Id()];
                DivideByDenominators(t[1], 2, system.energies, o);
            }
        }

        //The number of unique amplitudes, C(o, k) C(v, k) for each k: the root mean square change is over these
        //rather than over the dense tensors, most of whose elements are fixed by the antisymmetry
        double nUnique = 0.0;
        for (int k = 1; k <= n; k++) {
            double combinations = 1.0;
            for (int i = 0; i < k; i++)
                combinations *= double(o - i) * double(v - i) / double((i + 1) * (i + 1));
            nUnique += combinations;
        }

        AmplitudeDIIS diis(MAX_DIIS_VECS);
        double E_last = DBL_MAX;
        for (size_t iteration = 0; iteration < MAX_ITERATIONS; iteration++) {
            if (thread && thread->ShouldStop())
                return {};
            SCESS_PROFILE_SCOPE("CC(n)/Iteration");
            const Blocks blocks = DressedBlocks(system, t[0]);
            const VectorXd previous = Flatten(t);
            for (int m = 1; m <= n; m++) {
                DynamicTensor r = EvaluateProjection(equations[m - 1], m, blocks, t, o, v, thread);
                DivideByDenominators(r, m, system.energies, o);
                //The new amplitudes only enter once every residual is made
                r.Vector() += t[m - 1].Vector();
                t[m - 1] = std::move(r);
            }
            if (thread && thread->ShouldStop())
                return {};
            const VectorXd updated = Flatten(t);
            const VectorXd change = updated - previous;
            if (iteration >= DIIS_START) {
                if (iteration == DIIS_START && console)
                    *console << "Turning on DIIS\n";
                Unflatten(diis.Extrapolate(updated, change), t);
            } else
                diis.Extrapolate(updated, change);

            const double E = CorrelationEnergy(system, t);
            const double dE = std::abs(E - E_last);
            //Each unique amplitude appears (k!)^2 times in the dense t(k), so the squared change of the unique
            //amplitudes is that of the dense tensors divided by (k!)^2
            double uniqueChangeSquared = 0.0;
            {
                Index offset = 0;
                double factorial = 1.0;
                for (int k = 1; k <= n; k++) {
                    factorial *= k;
                    const Index size = t[k - 1].Size();
                    uniqueChangeSquared += change.segment(offset, size).squaredNorm() / (factorial * factorial);
                    offset += size;
                }
            }
            const double rmsChange = std::sqrt(uniqueChangeSquared / nUnique);
            E_last = E;
            if (console)
                *console << "   " << name << "(" << iteration << "): E(corr) = " << E << "      dE = " << dE
                        << "      rms(dt) = " << rmsChange << '\n';
            Progress::Report(Progress::ENERGY_PLOT, "E(" + name + " corr)", (double) iteration, E);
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
        if (console)
            *console << "---- " << name << " procedure converged! ----\n"
                    << "E(" << name << " correlation) = " << wfn.E_CC << " hartrees\n";

        if (doCorrection) {
            wfn.E_PT = PerturbativeCorrection(system, n, t, thread, console);
            if (console)
                *console << "E(" << MethodName(n, true) << " correction) = " << wfn.E_PT << " hartrees\n";
        }
        wfn.amplitudes = std::move(t);
        return wfn;
    }
    //
    GenericCC_Wfn CC(const HF::HF_Wfn &rhfWfn, const Integrals::MolInts &mints, int level, bool perturbative,
                     const DH::Thread *thread, std::stringstream *console) {
        GenericCC_Wfn wfn = SolveCC(MakeSpinOrbitalSystem(rhfWfn, mints), level, perturbative, thread, console);
        if (console && wfn.converged)
            *console << "E(Total) = E(Hartree Fock) + E(" << MethodName(wfn.level, perturbative) << ") = "
                    << rhfWfn.E_HF + wfn.E_CC + wfn.E_PT << " hartrees\n\n\n";
        return wfn;
    }
    //
    //
}
