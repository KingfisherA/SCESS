#pragma once
#include <array>
#include <sstream>
#include <Eigen/Core>
#include <unsupported/Eigen/CXX11/Tensor>
//
#include "ExcitedStates.h"


namespace DH {
    class Thread;
}

namespace SCESS::HF {
    struct HF_Wfn;
}

namespace SCESS::Integrals {
    struct MolInts;
}

//Configuration interaction singles (the Tamm-Dancoff approximation to TDHF) on a closed-shell RHF reference, spin
//adapted: singlet and triplet excited states separately, with transition dipoles and state densities
namespace SCESS::Excited {
    //
    //The integrals of the CIS matrix A_ia,jb = delta_ij delta_ab (e_a - e_i) + 2 (ia|jb) - (ij|ab) (singlets) or
    //delta_ij delta_ab (e_a - e_i) - (ij|ab) (triplets)
    struct CIS_Integrals {
        Eigen::Index nOcc = 0, nVirt = 0;
        //(ia|jb) and (ij|ab), chemists' notation
        Eigen::Tensor<double, 4> ovov, oovv;
        //e_a - e_i
        Eigen::Tensor<double, 2> eia;
        //
        [[nodiscard]] Eigen::Index Dimension() const { return nOcc * nVirt; }
    };
    //
    CIS_Integrals MakeCISIntegrals(const Eigen::Tensor<double, 4> &aoERI, const Eigen::MatrixXd &C,
                                   const Eigen::VectorXd &orbitalEnergies, Eigen::Index nOcc);
    //
    //A R for a block of vectors, one per column: r(i, a) flattened with i fastest (index i + nOcc a)
    Eigen::MatrixXd CISSigma(const CIS_Integrals &ints, bool singlet, const Eigen::MatrixXd &R);
    //
    //The diagonal of A
    Eigen::VectorXd CISDiagonal(const CIS_Integrals &ints, bool singlet);
    //
    //The change of the spin-summed MO density (over the nOcc + nVirt orbitals) from the reference to the CIS state
    //with the normalised amplitudes r (flattened as for CISSigma): -sum_a r_ia r_ja (occupied block) and
    //sum_i r_ia r_ib (virtual block)
    Eigen::MatrixXd CISDensityChange(const Eigen::VectorXd &r, Eigen::Index nOcc, Eigen::Index nVirt);
    //
    /**
     * Singlet and/or triplet CIS excited states of a closed-shell RHF wavefunction
     * @param rhf Converged RHF wavefunction (E_HF includes the nuclear repulsion)
     * @param mints Its AO integrals
     * @param dipole AO dipole integrals for the transition dipoles and oscillator strengths (optional)
     * @param options The states to find (no states requested: the lowest 5 of each spin manifold asked for);
     *        densities sets every state's gammaMO over all the MOs of rhf
     */
    ExcitedStateSet CIS(const HF::HF_Wfn &rhf,
                        const Integrals::MolInts &mints,
                        const std::array<Eigen::MatrixXd, 3> *dipole,
                        const ExcitedStateOptions &options,
                        const DH::Thread *thread = nullptr,
                        std::stringstream *console = nullptr);
    //
    //
}
