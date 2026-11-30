#include <algorithm>
#include <bit>
#include <unordered_map>
#include <cppitertools/combinations.hpp>
#include <boost/range/irange.hpp>
#include <boost/math/special_functions/binomial.hpp>
//
#include "StringCI.h"
#include "Tensor/TensorParallel.h"
#include "Dahlia/Tools/Threading.h"
#include <Eigen/Eigenvalues>
#include <fmt/format.h>
#include <numeric>
#include <tuple>


//
//
namespace SCESS::CI {
    //
    using namespace Eigen;
    //
    //
    StringSpace::StringSpace(uint32_t nOrbitals, uint32_t nElectrons) : nOrbitals(nOrbitals), nElectrons(nElectrons) {
        for (auto &&combination: iter::combinations(boost::irange<uint32_t>(0, nOrbitals), nElectrons)) {
            OrbBitStr str = 0;
            for (const auto orb: combination)
                str |= 1ULL << orb;
            strings.push_back(str);
        }
        std::unordered_map<OrbBitStr, uint32_t> index;
        index.reserve(strings.size());
        for (uint32_t i = 0; i < strings.size(); i++)
            index.emplace(strings[i], i);

        replacements.resize(strings.size());
        for (uint32_t i = 0; i < strings.size(); i++) {
            const OrbBitStr str = strings[i];
            for (uint32_t q = 0; q < nOrbitals; q++) {
                if (!(str >> q & 1ULL))
                    continue;
                for (uint32_t p = 0; p < nOrbitals; p++) {
                    if (p != q && (str >> p & 1ULL))
                        continue;
                    const OrbBitStr target = str ^ (1ULL << q) ^ (1ULL << p);
                    //The electrons between p and q which the moved electron passes
                    const uint32_t lo = std::min(p, q), hi = std::max(p, q);
                    const OrbBitStr between = hi - lo > 1 ? ((1ULL << hi) - 1) & ~((1ULL << (lo + 1)) - 1) : 0;
                    const double sign = std::popcount(str & between) % 2 ? -1.0 : 1.0;
                    replacements[i].push_back({index.at(target), p + nOrbitals * q, sign});
                }
            }
        }
    }
    //
    double NumDeterminants(uint32_t nOrbitals, uint32_t nAlpha, uint32_t nBeta) {
        if (nAlpha > nOrbitals || nBeta > nOrbitals)
            return 0.0;
        return boost::math::binomial_coefficient<double>(nOrbitals, nAlpha) *
               boost::math::binomial_coefficient<double>(nOrbitals, nBeta);
    }
    //
    //
    FCISigma::FCISigma(const SpinOrbitalIntegrals &ints, uint32_t nOrbitals, uint32_t nAlpha, uint32_t nBeta,
                       double spinShift, double targetS2)
        : mAlpha(std::make_shared<const StringSpace>(nOrbitals, nAlpha)), mN(nOrbitals), mSpinShift(spinShift),
          mTargetS2(targetS2) {
        //The same string space serves both spins when their electron counts are equal
        mBeta = nAlpha == nBeta ? mAlpha : std::make_shared<const StringSpace>(nOrbitals, nBeta);

        const Index n = nOrbitals;
        mG = n > 0 ? MatrixXd(Map<const MatrixXd>(ints.eri.data(), n * n, n * n)) : MatrixXd(0, 0);
        //k_pq = h_pq - 1/2 sum_r (pr|rq)
        mK = ints.h;
        mHDiagonal = ints.h.diagonal();
        mJ.resize(n, n);
        mExchange.resize(n, n);
        for (Index p = 0; p < n; p++)
            for (Index q = 0; q < n; q++) {
                for (Index r = 0; r < n; r++)
                    mK(p, q) -= 0.5 * ints.eri(p, r, r, q);
                mJ(p, q) = ints.eri(p, p, q, q);
                mExchange(p, q) = ints.eri(p, q, q, p);
            }

        //Only the spin penalty needs it in every product (plain full CI is left as it was)
        if (spinShift != 0.0)
            mBetaMove = BetaMoves();
    }
    //
    std::vector<StringReplacement> FCISigma::BetaMoves() const {
        const Index n2 = mN * mN;
        std::vector<StringReplacement> moves((size_t) (mBeta->Size() * n2), StringReplacement{0, 0, 0.0});
        for (Index Ib = 0; Ib < mBeta->Size(); Ib++)
            for (const StringReplacement &r: mBeta->replacements[Ib])
                moves[Ib * n2 + r.pq] = r;
        return moves;
    }
    //
    MatrixXd FCISigma::operator()(const MatrixXd &vectors) const {
        MatrixXd result(vectors.rows(), vectors.cols());
        for (Index v = 0; v < vectors.cols(); v++)
            result.col(v) = Apply(vectors.col(v));
        return result;
    }
    //
    VectorXd FCISigma::Apply(const VectorXd &c) const {
        const Index nA = NumAlphaStrings(), nB = NumBetaStrings();
        const Map<const MatrixXd> C(c.data(), nB, nA);
        MatrixXd sigma = MatrixXd::Zero(nB, nA);

        //Alpha-alpha (the columns are the alpha strings) and beta-beta on the transpose (whose columns are the beta
        //strings)
        SameSpin(*mAlpha, C, sigma);
        const MatrixXd CT = C.transpose();
        MatrixXd sigmaT = MatrixXd::Zero(nA, nB);
        SameSpin(*mBeta, CT, sigmaT);
        sigma += sigmaT.transpose();
        OppositeSpin(C, sigma);

        if (mSpinShift != 0.0) {
            //S^2 = M^2 + N/2 - sum_pq E^alpha_qp E^beta_pq
            const double M = 0.5 * ((double) mAlpha->nElectrons - (double) mBeta->nElectrons);
            const double N = (double) mAlpha->nElectrons + (double) mBeta->nElectrons;
            sigma += mSpinShift * (M * M + 0.5 * N - mTargetS2) * C;
            AlphaBetaExchange(C, sigma, -mSpinShift, mBetaMove);
        }

        return Map<const VectorXd>(sigma.data(), sigma.size());
    }
    //
    //out(:, I) += sum_J <J| sum_pq k_pq E_pq + 1/2 sum_pqrs (pq|rs) E_pq E_rs |I> in(:, J), the excitations acting
    //on the strings of space, which label the columns
    void FCISigma::SameSpin(const StringSpace &space, const MatrixXd &in, MatrixXd &out) const {
        const Index nStr = space.Size();
        std::vector<VectorXd> F(NumComputeThreads(), VectorXd::Zero(nStr));
        std::vector<std::vector<uint32_t> > touched(NumComputeThreads());

        ParallelForDynamic((size_t) nStr, [&](size_t I, int thread) {
            VectorXd &f = F[thread];
            std::vector<uint32_t> &t = touched[thread];
            auto Add = [&](uint32_t J, double value) {
                if (f(J) == 0.0)
                    t.push_back(J);
                f(J) += value;
            };
            for (const StringReplacement &r1: space.replacements[I]) {
                const Index p = r1.pq % mN, q = r1.pq / mN;
                Add(r1.target, r1.sign * mK(p, q));
                for (const StringReplacement &r2: space.replacements[r1.target])
                    Add(r2.target, 0.5 * r1.sign * r2.sign * mG(r1.pq, r2.pq));
            }
            for (uint32_t J: t) {
                if (f(J) != 0.0)
                    out.col((Index) I) += f(J) * in.col(J);
                f(J) = 0.0;
            }
            t.clear();
        });
    }
    //
    //out(Ib, Ia) += sum (pq|rs) <Ia|E_pq|Ja> <Ib|E_rs|Jb> C(Jb, Ja)
    void FCISigma::OppositeSpin(const Map<const MatrixXd> &C, MatrixXd &out) const {
        const Index nA = NumAlphaStrings(), nB = NumBetaStrings();
        ParallelForDynamic((size_t) nA, [&](size_t Ia, int) {
            for (const StringReplacement &a: mAlpha->replacements[Ia]) {
                const auto column = C.col(a.target);
                const auto g = mG.row(a.pq);
                for (Index Ib = 0; Ib < nB; Ib++) {
                    double value = 0.0;
                    for (const StringReplacement &b: mBeta->replacements[Ib])
                        value += b.sign * g(b.pq) * column(b.target);
                    out(Ib, (Index) Ia) += a.sign * value;
                }
            }
        });
    }
    //
    //out(Ib, Ia) += factor sum_pq <Ia|E^alpha_pq|Ja> <Ib|E^beta_qp|Jb> C(Jb, Ja), the opposite-spin product with
    //(pq|rs) replaced by delta_ps delta_qr
    void FCISigma::AlphaBetaExchange(const Map<const MatrixXd> &C, MatrixXd &out, double factor,
                                     const std::vector<StringReplacement> &betaMoves) const {
        const Index nA = NumAlphaStrings(), nB = NumBetaStrings(), n2 = mN * mN;
        ParallelForDynamic((size_t) nA, [&](size_t Ia, int) {
            for (const StringReplacement &a: mAlpha->replacements[Ia]) {
                const Index p = a.pq % mN, q = a.pq / mN;
                const Index qp = q + mN * p;
                const auto column = C.col(a.target);
                for (Index Ib = 0; Ib < nB; Ib++) {
                    const StringReplacement &b = betaMoves[Ib * n2 + qp];
                    if (b.sign != 0.0)
                        out(Ib, (Index) Ia) += factor * a.sign * b.sign * column(b.target);
                }
            }
        });
    }
    //
    VectorXd FCISigma::SpinSquaredProduct(const VectorXd &c) const {
        const Index nA = NumAlphaStrings(), nB = NumBetaStrings();
        const Map<const MatrixXd> C(c.data(), nB, nA);
        const double M = 0.5 * ((double) mAlpha->nElectrons - (double) mBeta->nElectrons);
        const double N = (double) mAlpha->nElectrons + (double) mBeta->nElectrons;
        MatrixXd result = (M * M + 0.5 * N) * C;
        AlphaBetaExchange(C, result, -1.0, mBetaMove.empty() ? BetaMoves() : mBetaMove);
        return Map<const VectorXd>(result.data(), result.size());
    }
    //
    VectorXd FCISigma::Diagonal() const {
        const Index nA = NumAlphaStrings(), nB = NumBetaStrings(), n = mN;
        //Occupations of the strings and their same-spin energies
        auto SameSpinEnergies = [&](const StringSpace &space, MatrixXd &occupations) {
            occupations = MatrixXd::Zero(space.Size(), n);
            VectorXd energies = VectorXd::Zero(space.Size());
            for (Index I = 0; I < space.Size(); I++) {
                const OrbBitStr str = space.strings[I];
                double e = 0.0;
                for (Index p = 0; p < n; p++) {
                    if (!(str >> p & 1ULL))
                        continue;
                    occupations(I, p) = 1.0;
                    e += mHDiagonal(p);
                    for (Index q = p + 1; q < n; q++)
                        if (str >> q & 1ULL)
                            e += mJ(p, q) - mExchange(p, q);
                }
                energies(I) = e;
            }
            return energies;
        };
        MatrixXd occA, occB;
        const VectorXd eA = SameSpinEnergies(*mAlpha, occA);
        const VectorXd eB = SameSpinEnergies(*mBeta, occB);
        //sum_{p in alpha, q in beta} (pp|qq)
        const MatrixXd cross = occA * mJ * occB.transpose();

        const double M = 0.5 * ((double) mAlpha->nElectrons - (double) mBeta->nElectrons);
        const double N = (double) mAlpha->nElectrons + (double) mBeta->nElectrons;
        VectorXd diagonal(nA * nB);
        for (Index Ia = 0; Ia < nA; Ia++)
            for (Index Ib = 0; Ib < nB; Ib++) {
                double value = eA(Ia) + eB(Ib) + cross(Ia, Ib);
                if (mSpinShift != 0.0) {
                    const int doubly = std::popcount(mAlpha->strings[Ia] & mBeta->strings[Ib]);
                    value += mSpinShift * (M * M + 0.5 * N - doubly - mTargetS2);
                }
                diagonal(Ib + nB * Ia) = value;
            }
        return diagonal;
    }
    //
    //
    StringRDMs ComputeRDMs(const StringSpace &alpha, const StringSpace &beta,
                           const VectorXd &bra, const VectorXd &ket, bool twoBody) {
        const Index n = alpha.nOrbitals, n2 = n * n;
        const Index nA = alpha.Size(), nB = beta.Size();
        const bool sameVector = bra.data() == ket.data() || bra == ket;
        const Map<const MatrixXd> Cbra(bra.data(), nB, nA), Cket(ket.data(), nB, nA);

        StringRDMs rdms;
        rdms.gammaAlpha = MatrixXd::Zero(n, n);
        rdms.gammaBeta = MatrixXd::Zero(n, n);
        //D(qp, rs) accumulated as sum_J <bra|E_pq|J> <J|E_rs|ket>
        MatrixXd D = twoBody ? MatrixXd::Zero(n2, n2) : MatrixXd(0, 0);
        double exchange = 0.0;

        //X^sigma(J, pq) = (E^sigma_pq c)(J) over the determinants J = (Jb, Ja) of a block of alpha strings Ja
        auto Build = [&](const Map<const MatrixXd> &C, Index first, Index count, MatrixXd &Xa, MatrixXd &Xb) {
            Xa.setZero(nB * count, n2);
            Xb.setZero(nB * count, n2);
            ParallelForDynamic((size_t) count, [&](size_t k, int) {
                const Index Ja = first + (Index) k;
                const Index row0 = nB * (Index) k;
                //E_pq |Ja> = s |Ia> gives <Ja|E_qp|Ia> = s
                for (const StringReplacement &r: alpha.replacements[Ja]) {
                    const Index p = r.pq % n, q = r.pq / n;
                    Xa.col(q + n * p).segment(row0, nB) += r.sign * C.col(r.target);
                }
                for (Index Jb = 0; Jb < nB; Jb++)
                    for (const StringReplacement &r: beta.replacements[Jb]) {
                        const Index p = r.pq % n, q = r.pq / n;
                        Xb(row0 + Jb, q + n * p) += r.sign * C(r.target, Ja);
                    }
            });
        };

        //Blocks of alpha strings keep the intermediates near 256 MiB
        const double bytesPerAlpha = (double) nB * (double) std::max<Index>(n2, 1) * 8.0 * (sameVector ? 3.0 : 5.0);
        const Index block = std::clamp<Index>((Index) (256.0 * 1024 * 1024 / bytesPerAlpha), 1, std::max<Index>(nA, 1));
        MatrixXd XaK, XbK, XaB, XbB;
        for (Index first = 0; first < nA; first += block) {
            const Index count = std::min(block, nA - first);
            Build(Cket, first, count, XaK, XbK);
            if (!sameVector)
                Build(Cbra, first, count, XaB, XbB);
            const MatrixXd &XaBra = sameVector ? XaK : XaB, &XbBra = sameVector ? XbK : XbB;

            const Map<const VectorXd> braBlock(Cbra.col(first).data(), nB * count);
            const VectorXd ga = XaK.transpose() * braBlock, gb = XbK.transpose() * braBlock;
            rdms.gammaAlpha += Map<const MatrixXd>(ga.data(), n, n);
            rdms.gammaBeta += Map<const MatrixXd>(gb.data(), n, n);
            exchange += XaBra.cwiseProduct(XbK).sum();
            if (twoBody && n > 0) {
                const MatrixXd Xk = XaK + XbK;
                if (sameVector)
                    D.noalias() += Xk.transpose() * Xk;
                else
                    D.noalias() += (XaBra + XbBra).transpose() * Xk;
            }
        }

        //<S^2> = M^2 + N/2 - sum_pq <E^alpha_pq E^beta_qp>
        const double M = 0.5 * ((double) alpha.nElectrons - (double) beta.nElectrons);
        const double N = (double) alpha.nElectrons + (double) beta.nElectrons;
        rdms.spinSquared = (M * M + 0.5 * N) * bra.dot(ket) - exchange;

        if (twoBody) {
            //<E_pq E_rs> = D(qp, rs) and Gamma_pqrs = <E_pq E_rs> - delta_qr gamma_ps
            const MatrixXd gamma = rdms.Gamma1();
            rdms.Gamma.resize(n, n, n, n);
            for (Index s = 0; s < n; s++)
                for (Index r = 0; r < n; r++)
                    for (Index q = 0; q < n; q++)
                        for (Index p = 0; p < n; p++)
                            rdms.Gamma(p, q, r, s) = D(q + n * p, r + n * s) - (q == r ? gamma(p, s) : 0.0);
            if (sameVector) {
                //Gamma_pqrs = Gamma_rspq exactly; symmetrise the rounding
                for (Index s = 0; s < n; s++)
                    for (Index r = 0; r < n; r++)
                        for (Index q = 0; q < n; q++)
                            for (Index p = 0; p < n; p++)
                                if (p + n * q < r + n * s) {
                                    const double value = 0.5 * (rdms.Gamma(p, q, r, s) + rdms.Gamma(r, s, p, q));
                                    rdms.Gamma(p, q, r, s) = rdms.Gamma(r, s, p, q) = value;
                                }
            }
        } else
            rdms.Gamma.resize(0, 0, 0, 0);
        return rdms;
    }
    //
    //
    //
    StringCIRoots SolveStringCIRoots(const FCISigma &sigma, Index nRoots, const double residualTolerance,
                                     const MatrixXd *guess, const DH::Thread *thread, const size_t maxIterations,
                                     const Index denseLimit, const Index extraGuesses) {
        const Index nDet = sigma.Size();
        nRoots = std::min<Index>(std::max<Index>(nRoots, 1), nDet);

        StringCIRoots roots;
        VectorXd eigenvalues;
        if (nDet <= denseLimit) {
            const MatrixXd H = sigma(MatrixXd::Identity(nDet, nDet));
            const SelfAdjointEigenSolver<MatrixXd> solver(0.5 * (H + H.transpose()));
            eigenvalues = solver.eigenvalues().head(nRoots);
            roots.vectors = solver.eigenvectors().leftCols(nRoots);
            roots.residualNorms = VectorXd::Zero(nRoots);
            roots.converged = true;
        } else {
            const VectorXd diagonal = sigma.Diagonal();
            MatrixXd start;
            if (guess && guess->rows() == nDet && guess->cols() >= nRoots)
                start = guess->leftCols(std::min<Index>(guess->cols(), nRoots + extraGuesses));
            else {
                //Unit vectors on the lowest diagonal elements
                const Index nGuess = std::min<Index>(nDet, nRoots + extraGuesses);
                std::vector<Index> order(nDet);
                std::iota(order.begin(), order.end(), 0);
                std::partial_sort(order.begin(), order.begin() + nGuess, order.end(),
                                  [&](Index a, Index b) { return diagonal(a) < diagonal(b); });
                start = MatrixXd::Zero(nDet, nGuess);
                for (Index k = 0; k < nGuess; k++)
                    start(order[k], k) = 1.0;
            }
            Solvers::DavidsonOptions options;
            options.residualTolerance = residualTolerance;
            options.maxIterations = maxIterations;
            const Solvers::DavidsonResult davidson = Solvers::SymmetricDavidson(sigma, diagonal, start, nRoots,
                                                                                options, thread);
            if (thread && thread->ShouldStop())
                return {};
            eigenvalues = davidson.eigenvalues;
            roots.vectors = davidson.eigenvectors;
            roots.residualNorms = davidson.residualNorms;
            roots.converged = davidson.converged;
        }

        //The energies without the spin penalty: <H> = <H + shift (S^2 - target)> - shift (<S^2> - target)
        const Index nFound = eigenvalues.size();
        roots.energies.resize(nFound);
        roots.spinSquared.resize(nFound);
        for (Index k = 0; k < nFound; k++) {
            roots.vectors.col(k).normalize();
            roots.spinSquared(k) = roots.vectors.col(k).dot(sigma.SpinSquaredProduct(roots.vectors.col(k)));
            roots.energies(k) = eigenvalues(k) - sigma.SpinShift() * (roots.spinSquared(k) - sigma.TargetS2());
        }
        return roots;
    }
    //
    StringCIManifold SolveStringCIManifold(const FCISigma &sigma, const Index nWanted, const double residualTolerance,
                                           const DH::Thread *thread, const double spinTolerance) {
        const Index dimension = sigma.Size();
        Index request = std::min<Index>(dimension, nWanted + 2);
        StringCIManifold manifold;
        while (true) {
            manifold.roots = SolveStringCIRoots(sigma, request, residualTolerance, nullptr, thread, 1000, 1000, 4);
            manifold.members.clear();
            for (Index k = 0; k < manifold.roots.energies.size(); k++)
                if (std::abs(manifold.roots.spinSquared(k) - sigma.TargetS2()) < spinTolerance)
                    manifold.members.push_back(k);
            if ((Index) manifold.members.size() >= nWanted || request >= dimension ||
                (thread && thread->ShouldStop()))
                break;
            request = std::min<Index>(dimension, 2 * request);
        }
        //Lowest energy first among the members (the penalty can reorder them)
        std::ranges::stable_sort(manifold.members, [&](Index a, Index b) {
            return manifold.roots.energies(a) < manifold.roots.energies(b);
        });
        if ((Index) manifold.members.size() > nWanted)
            manifold.members.resize((size_t) nWanted);
        return manifold;
    }
    //
    std::string DescribeDeterminant(const FCISigma &sigma, const Index index, const uint32_t nAlphaRef,
                                    const uint32_t nBetaRef) {
        const Index nBeta = sigma.NumBetaStrings();
        const OrbBitStr alpha = sigma.Alpha().strings[(size_t) (index / nBeta)];
        const OrbBitStr beta = sigma.Beta().strings[(size_t) (index % nBeta)];
        auto Lowest = [](uint32_t n) { return n >= 64 ? ~OrbBitStr{0} : (OrbBitStr{1} << n) - 1; };
        const OrbBitStr alphaRef = Lowest(nAlphaRef), betaRef = Lowest(nBetaRef);
        std::string holes, particles;
        for (uint32_t p = 0; p < sigma.Alpha().nOrbitals; p++) {
            const OrbBitStr bit = 1ULL << p;
            for (const auto &[string, reference, spin]: {std::tuple{alpha, alphaRef, 'a'},
                                                         std::tuple{beta, betaRef, 'b'}}) {
                if ((reference & bit) && !(string & bit))
                    holes += fmt::format("{}{} ", p + 1, spin);
                if (!(reference & bit) && (string & bit))
                    particles += fmt::format("{}{} ", p + 1, spin);
            }
        }
        if (holes.empty() && particles.empty())
            return "reference";
        if (!holes.empty())
            holes.pop_back();
        if (!particles.empty())
            particles.pop_back();
        return holes + " -> " + particles;
    }
    //
}
