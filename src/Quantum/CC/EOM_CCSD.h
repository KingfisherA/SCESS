#pragma once
#include <array>
#include <optional>
#include <sstream>
#include <vector>
#include <Eigen/Core>
//
#include "Quantum/CC/Generic/Diagrams.h"
#include "Quantum/CC/Generic/DynamicTensor.h"
#include "Quantum/CC/Generic/GenericCC.h"
#include "Quantum/Excited/ExcitedStates.h"


namespace DH {
    class Thread;
}

namespace SCESS::HF {
    struct HF_Wfn;
}

namespace SCESS::Integrals {
    struct MolInts;
}

//CCSD response quantities in spin orbitals on a closed-shell RHF reference: the Lambda equations, the unrelaxed
//one-particle densities, and EOM-EE-CCSD excited states (singlets and triplets) with their densities and oscillator
//strengths.
//
//Everything is built on the generated CCSD residual Omega(t) = <mu| e^-T H e^T |0> (Generic::GenerateTerms with
//explicit T1 and T2 vertices): its Jacobian J = dOmega/dt is the EOM-CCSD matrix (H-bar - E_CC over the singles and
//doubles), so J r replaces one cluster vertex of each term by r, and J^T l contracts l with the other factors of each
//term. Amplitude-like tensors are dense (o^k, v^k) and antisymmetric; vectors pair by the Euclidean product of the
//dense tensors, which is <L|R> for L = sum l1 i+a + sum l2 i+j+ba (dense) and R = sum r1 a+i + 1/4 sum r2 a+b+ji.
namespace SCESS::CC::EOM {
    //
    using Generic::DynamicTensor;
    //t1 and t2 (or r, l)
    using Amplitudes = std::vector<DynamicTensor>;
    //
    //The spin-orbital CCSD solution and the generated residual terms
    struct CCSDSystem {
        Generic::SpinOrbitalSystem system;
        //The bare normal-ordered Hamiltonian
        Generic::Detail::Blocks blocks;
        //The terms of the singles and doubles residuals with T1 and T2 vertices
        std::array<std::vector<Generic::Term>, 2> terms;
        Amplitudes t;
        //Correlation energy
        double E_CC = 0.0;
        bool converged = false;
        Eigen::Index o = 0, v = 0;
    };
    //
    //Solves spin-orbital CCSD (Generic::SolveCC) and generates the residual terms
    CCSDSystem PrepareCCSD(const HF::HF_Wfn &rhf, const Integrals::MolInts &mints,
                           const DH::Thread *thread = nullptr, std::stringstream *console = nullptr);
    //
    //Omega(t)
    Amplitudes Residual(const CCSDSystem &cc, const Amplitudes &t);
    //J r for antisymmetric r
    Amplitudes RightProduct(const CCSDSystem &cc, const Amplitudes &r);
    //J^T l (projected onto the antisymmetric tensors) for antisymmetric l
    Amplitudes LeftProduct(const CCSDSystem &cc, const Amplitudes &l);
    //dE/dt (antisymmetric)
    Amplitudes EnergyGradient(const CCSDSystem &cc);
    //
    //The Lambda amplitudes of J^T lambda = -dE/dt (dense convention: lambda2 is 1/4 of the usual lambda_ij^ab)
    Amplitudes SolveLambda(const CCSDSystem &cc, double tolerance = 1e-9, const DH::Thread *thread = nullptr,
                           std::stringstream *console = nullptr);
    //
    //The unrelaxed one-particle density functional <0|(lambda0 + Lambda) e^-T p+q e^T|0> over the spin orbitals
    //(symmetrised), for amplitudes t and de-excitation amplitudes l (dense convention)
    Eigen::MatrixXd DensityFunctional(const CCSDSystem &cc, const Amplitudes &t, double lambda0, const Amplitudes &l);
    //
    //The spin-summed and alpha - beta spatial densities of a spin-orbital density (orbitals 2p + spin)
    Eigen::MatrixXd SpinSummed(const Eigen::MatrixXd &gammaSO);
    Eigen::MatrixXd SpinDifference(const Eigen::MatrixXd &gammaSO);
    //
    //Projects amplitudes onto the antisymmetric, M_s = 0 tensors with spin-flip parity flip (+1 singlets,
    //-1 triplets, 0 none)
    void Project(Amplitudes &x, int flip);
    //
    struct CCSDStates {
        //Total CCSD energy (with the nuclear repulsion)
        double E_CCSD = 0.0;
        bool converged = false;
        //The spin-summed MO density of the ground state (Lambda), when densities are asked for
        std::optional<Eigen::MatrixXd> groundGamma;
        Excited::ExcitedStateSet states;
    };
    //
    /**
     * CCSD and its EOM-EE-CCSD excited states (singlets and/or triplets, as options asks)
     * @param dipole AO dipole integrals for the oscillator strengths (optional; needs the left vectors)
     * @param options densities: the Lambda ground state density and every state's density (left vectors)
     */
    CCSDStates EOM_EE_CCSD(const HF::HF_Wfn &rhf, const Integrals::MolInts &mints, double Vnn,
                           const std::array<Eigen::MatrixXd, 3> *dipole, const Excited::ExcitedStateOptions &options,
                           const DH::Thread *thread = nullptr, std::stringstream *console = nullptr);
    //
    //
}
