#pragma once
#include <cstdint>
#include <memory>
#include <string>
#include <vector>
#include <Eigen/Core>

#include "CI.h"

//
//String-driven full CI over alpha x beta string products (Knowles & Handy, Chem. Phys. Lett. 111, 315 (1984);
//Olsen et al., J. Chem. Phys. 89, 2185 (1988)), for any numbers of alpha and beta electrons. A CI vector is the
//column-major matrix C(I_beta, I_alpha) flattened, which is the determinant order of EnumerateAllDet.
//
namespace SCESS::CI {
    //
    //E_pq |string> = sign |target> (a+_p a_q) over the orbitals of one spin
    struct StringReplacement {
        uint32_t target;
        //p + n q, the row of (pq|rs) in the n^2 x n^2 integral matrix
        uint32_t pq;
        double sign;
    };
    //
    //Every string of nElectrons in nOrbitals orbitals (lexical order of the occupied orbitals, as EnumerateAllDet),
    //with every replacement E_pq of each string (including p == q)
    struct StringSpace {
        uint32_t nOrbitals = 0, nElectrons = 0;
        std::vector<OrbBitStr> strings;
        std::vector<std::vector<StringReplacement> > replacements;

        StringSpace(uint32_t nOrbitals, uint32_t nElectrons);

        [[nodiscard]] Eigen::Index Size() const { return (Eigen::Index) strings.size(); }
    };
    //
    //The number of determinants of nAlpha and nBeta electrons in nOrbitals orbitals (as a double, it can be large)
    double NumDeterminants(uint32_t nOrbitals, uint32_t nAlpha, uint32_t nBeta);
    //
    //Products of (H + spinShift (S^2 - targetS2)) with CI vectors, H the electronic Hamiltonian of ints over nOrbitals
    //spatial orbitals. A positive spinShift raises the states of total spin above the target, which keeps Davidson
    //on the requested spin state.
    class FCISigma {
    public:
        FCISigma(const SpinOrbitalIntegrals &ints, uint32_t nOrbitals, uint32_t nAlpha, uint32_t nBeta,
                 double spinShift = 0.0, double targetS2 = 0.0);

        [[nodiscard]] Eigen::Index NumAlphaStrings() const { return mAlpha->Size(); }
        [[nodiscard]] Eigen::Index NumBetaStrings() const { return mBeta->Size(); }
        [[nodiscard]] Eigen::Index Size() const { return NumAlphaStrings() * NumBetaStrings(); }
        [[nodiscard]] const StringSpace &Alpha() const { return *mAlpha; }
        [[nodiscard]] const StringSpace &Beta() const { return *mBeta; }

        //(H + shift (S^2 - target)) x for a block of column vectors x
        Eigen::MatrixXd operator()(const Eigen::MatrixXd &vectors) const;
        //The diagonal of the same operator
        [[nodiscard]] Eigen::VectorXd Diagonal() const;
        //S^2 x
        [[nodiscard]] Eigen::VectorXd SpinSquaredProduct(const Eigen::VectorXd &c) const;
        [[nodiscard]] double SpinShift() const { return mSpinShift; }
        [[nodiscard]] double TargetS2() const { return mTargetS2; }

    private:
        Eigen::VectorXd Apply(const Eigen::VectorXd &c) const;
        void SameSpin(const StringSpace &space, const Eigen::MatrixXd &in, Eigen::MatrixXd &out) const;
        void OppositeSpin(const Eigen::Map<const Eigen::MatrixXd> &C, Eigen::MatrixXd &out) const;
        //out += factor sum_pq E^alpha_qp E^beta_pq C, with the table of BetaMoves
        void AlphaBetaExchange(const Eigen::Map<const Eigen::MatrixXd> &C, Eigen::MatrixXd &out, double factor,
                               const std::vector<StringReplacement> &betaMoves) const;
        //E^beta_pq |Ib> = sign |target> as element Ib * n^2 + p + n q, sign 0 when it vanishes
        [[nodiscard]] std::vector<StringReplacement> BetaMoves() const;

        std::shared_ptr<const StringSpace> mAlpha, mBeta;
        Eigen::Index mN;
        Eigen::MatrixXd mG, mK, mJ, mExchange;
        Eigen::VectorXd mHDiagonal;
        double mSpinShift, mTargetS2;
        //BetaMoves(), kept when there is a spin penalty
        std::vector<StringReplacement> mBetaMove;
    };
    //
    //One- and two-particle reduced density matrices <bra| ... |ket> of CI vectors over the string spaces:
    //gammaAlpha_pq = <a+_pa a_qa>, gammaBeta_pq = <a+_pb a_qb>, and the spin-summed
    //Gamma_pqrs = sum_st <a+_ps a+_rt a_st a_qs> (chemists' order), so that
    //E = sum_pq h_pq (gammaAlpha + gammaBeta)_pq + 1/2 sum_pqrs (pq|rs) Gamma_pqrs. spinSquared is <bra|S^2|ket>.
    struct StringRDMs {
        Eigen::MatrixXd gammaAlpha, gammaBeta;
        TEITensor Gamma;
        double spinSquared = 0.0;

        [[nodiscard]] Eigen::MatrixXd Gamma1() const { return gammaAlpha + gammaBeta; }
    };
    //
    StringRDMs ComputeRDMs(const StringSpace &alpha, const StringSpace &beta,
                           const Eigen::VectorXd &bra, const Eigen::VectorXd &ket, bool twoBody = true);
    //
    //The lowest roots of (H + shift (S^2 - target)) (the FCISigma operator)
    struct StringCIRoots {
        //Electronic energies without the spin penalty, lowest (with it) first
        Eigen::VectorXd energies;
        //<S^2> of each root
        Eigen::VectorXd spinSquared;
        //One normalised column per root
        Eigen::MatrixXd vectors;
        //Residual norms of the roots (zero for a dense diagonalisation)
        Eigen::VectorXd residualNorms;
        bool converged = false;
    };
    //
    /**
     * The lowest nRoots roots of sigma: dense diagonalisation of sigma(I) for up to denseLimit determinants, otherwise
     * Davidson's method from guess (when it has the right size and at least nRoots columns) or from unit vectors on
     * the nRoots + extraGuesses lowest diagonal elements
     */
    StringCIRoots SolveStringCIRoots(const FCISigma &sigma, Eigen::Index nRoots, double residualTolerance,
                                     const Eigen::MatrixXd *guess, const DH::Thread *thread,
                                     size_t maxIterations = 1000, Eigen::Index denseLimit = 1000,
                                     Eigen::Index extraGuesses = 0);
    //
    //The lowest roots of sigma with <S^2> = sigma.TargetS2() (within spinTolerance): solves for more roots until there
    //are nWanted of them (or the space is exhausted)
    struct StringCIManifold {
        StringCIRoots roots;
        //Indices of the roots with the target spin, lowest energy first, at most nWanted
        std::vector<Eigen::Index> members;
    };
    //
    StringCIManifold SolveStringCIManifold(const FCISigma &sigma, Eigen::Index nWanted, double residualTolerance,
                                           const DH::Thread *thread, double spinTolerance = 0.1);
    //
    //Determinant (alpha string, beta string) of element index of a CI vector of sigma, described by its excitation
    //from the reference of the lowest nAlphaRef alpha and nBetaRef beta orbitals: "5a 5b -> 6a 6b" (1-based
    //orbitals), or "reference". The reference can have other numbers of electrons than sigma's determinants (e.g.
    //"5b -> 6a" for an M_s = 1 determinant from a closed shell).
    std::string DescribeDeterminant(const FCISigma &sigma, Eigen::Index index, uint32_t nAlphaRef, uint32_t nBetaRef);
    //
    //
}
