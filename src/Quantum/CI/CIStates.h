#pragma once
#include <array>
#include <optional>
#include <sstream>
#include <Eigen/Core>
//
#include "CI.h"
#include "Quantum/Excited/ExcitedStates.h"


//Ground and excited states of the CI methods on a closed-shell RHF reference, with their one-particle densities and
//transition dipoles
namespace SCESS::CI {
    //
    struct CIStates {
        //Total ground state energy (with the nuclear repulsion) and its <S^2>
        double groundEnergy = 0.0;
        double groundSpinSquared = 0.0;
        //Spin-summed MO 1-RDM of the ground state (when densities are asked for)
        std::optional<Eigen::MatrixXd> groundGamma;
        //Leading determinants of the ground state
        std::vector<Excited::Configuration> groundDominant;
        Excited::ExcitedStateSet states;
        bool converged = true;
    };
    //
    /**
     * Full CI ground and excited states (string driven): singlets in the M_s = 0 determinants with a spin penalty
     * that raises the other spins, triplets in the M_s = 1 determinants (which have no singlets). The ground state is
     * always found; no excited states are found unless options asks for some.
     * @param dipole AO dipole integrals for the transition dipoles of the singlets (optional)
     * @param options With densities, every state's spin-summed MO 1-RDM (and the alpha - beta density of the
     *        M_s = 1 component of the triplets)
     */
    CIStates FullCIStates(const HFWfn &rhf,
                          const Integrals::MolInts &mints,
                          double Vnn,
                          const std::array<Eigen::MatrixXd, 3> *dipole,
                          const Excited::ExcitedStateOptions &options,
                          const DH::Thread *thread = nullptr,
                          std::stringstream *console = nullptr);
    //
    /**
     * Truncated CI (CISD for excitationLevel 2) ground and excited states over the M_s = 0 determinants within
     * excitationLevel of the RHF determinant. The space is spin complete (closed in S^2), so the states of one spin
     * are found exactly with the penalty shift (S^2 - S(S+1))^2: singlets and triplets separately.
     */
    CIStates TruncatedCIStates(const HFWfn &rhf,
                               const Integrals::MolInts &mints,
                               double Vnn,
                               int excitationLevel,
                               const std::array<Eigen::MatrixXd, 3> *dipole,
                               const Excited::ExcitedStateOptions &options,
                               const DH::Thread *thread = nullptr,
                               std::stringstream *console = nullptr);
    //
    //One-particle transition density <bra| a+_p a_q |ket> of each spin, for CI vectors over the determinants (in the
    //sign convention of CalculateHamiltonianElement: the alpha string, then the beta string)
    struct DeterminantRDM1 {
        Eigen::MatrixXd alpha, beta;

        [[nodiscard]] Eigen::MatrixXd Total() const { return alpha + beta; }
    };
    //
    DeterminantRDM1 ComputeDeterminantRDM1(const std::vector<SlaterDet> &determinants,
                                           const DeterminantIndex &index,
                                           const Eigen::VectorXd &bra,
                                           const Eigen::VectorXd &ket,
                                           uint32_t nOrbitals);
    //
    //<J|S^2|I> for determinants over nOrbitals spatial orbitals (same sign convention): the diagonal and every
    //determinant J reached from I by S_- S_+ with its coefficient
    double SpinSquaredDiagonal(SlaterDet det, uint32_t nOrbitals);
    std::vector<std::pair<SlaterDet, double> > SpinSquaredConnections(SlaterDet det, uint32_t nOrbitals);
    //
    //
}
