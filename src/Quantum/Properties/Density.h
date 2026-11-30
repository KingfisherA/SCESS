#pragma once
#include <array>
#include <optional>
#include <string>
#include <Eigen/Core>


namespace SCESS {
    class Molecule;
}

namespace SCESS::HF {
    struct HF_Wfn;
}

namespace SCESS::DFT {
    struct KS_Wfn;
}

namespace SCESS::MCSCF {
    struct CAS_Wfn;
}

//One-particle density matrices of every method in one convention (the total AO density P with N = tr(P S)), with
//their natural orbitals, and the properties which follow from them
namespace SCESS::Properties {
    //
    struct NaturalOrbitals {
        //AO x NO coefficients (S-orthonormal), by descending occupation
        Eigen::MatrixXd C;
        //Spin-summed occupations, between 0 and 2
        Eigen::VectorXd occupations;
    };
    //
    //Solves S P S c = n S c for the natural orbitals c and occupations n of the AO density P
    NaturalOrbitals MakeNaturalOrbitals(const Eigen::MatrixXd &P, const Eigen::MatrixXd &S);
    //
    struct OneParticleDensity {
        //E.g. "RHF", "CCSD (unrelaxed)", "EOM-CCSD S1"
        std::string label;
        //Total (alpha + beta) AO density matrix
        Eigen::MatrixXd total;
        //alpha - beta AO density matrix (open shells and triplets)
        std::optional<Eigen::MatrixXd> spin;
        NaturalOrbitals natural;
        //||gamma - gamma^T|| of the MO density before it was symmetrised (non-zero for coupled cluster)
        double asymmetry = 0.0;
        //
        //tr(P S)
        [[nodiscard]] double Electrons(const Eigen::MatrixXd &S) const;
    };
    //
    //From a total AO density (and optionally the alpha - beta density)
    OneParticleDensity FromAO(std::string label, const Eigen::MatrixXd &P, const Eigen::MatrixXd &S,
                              const Eigen::MatrixXd *spinP = nullptr);
    //
    //From a spin-summed density gamma over the MOs C (AO x MO, as many columns as gamma has rows), symmetrised
    OneParticleDensity FromMO(std::string label, const Eigen::MatrixXd &gammaMO, const Eigen::MatrixXd &C,
                              const Eigen::MatrixXd &S, const Eigen::MatrixXd *spinGammaMO = nullptr);
    //
    //RHF (D_Alpha is already the total density), UHF (D_Alpha + D_Beta) and Kohn-Sham (D is half the total)
    OneParticleDensity FromRHF(const HF::HF_Wfn &rhf, const Eigen::MatrixXd &S, std::string label = "RHF");
    OneParticleDensity FromUHF(const HF::HF_Wfn &uhf, const Eigen::MatrixXd &S, std::string label = "UHF");
    OneParticleDensity FromKS(const DFT::KS_Wfn &ks, const Eigen::MatrixXd &S, std::string label = "DFT");
    //
    //CASCI/CASSCF: doubly occupied inactive orbitals and the active 1-RDM gammaActive (by default the wavefunction's
    //own, i.e. the target root or the state average)
    OneParticleDensity FromCAS(const MCSCF::CAS_Wfn &cas, const Eigen::MatrixXd &S, std::string label,
                               const Eigen::MatrixXd *gammaActive = nullptr);
    //
    //The spin-summed MO density gamma_pq = C^T S P S C of an AO density P (the inverse of FromMO for orthonormal C)
    Eigen::MatrixXd ToMO(const Eigen::MatrixXd &P, const Eigen::MatrixXd &C, const Eigen::MatrixXd &S);
    //
    //Electric dipole moment (au) about origin: the nuclear charges minus tr(P mu)
    Eigen::Vector3d DipoleMoment(const Eigen::MatrixXd &P, const std::array<Eigen::MatrixXd, 3> &mu,
                                 const Molecule &mol, const Eigen::Vector3d &origin = Eigen::Vector3d::Zero());
    //
    //
}
