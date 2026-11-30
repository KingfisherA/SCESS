#pragma once
#include <array>
#include <cstdint>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
#include <Eigen/Core>
#include <unsupported/Eigen/CXX11/Tensor>
//
#include "Quantum/Excited/ExcitedStates.h"

//
//Complete active space methods: CASCI (configuration interaction in an active space of fixed orbitals) and
//state-specific CASSCF (the orbitals optimised as well) for any spin. The orbitals are partitioned into
//[inactive (doubly occupied) | active | virtual] columns; the active space is solved with the string-driven full CI
//of CI/StringCI.h in its high-spin M_s = S sector with a spin penalty.
//
namespace DH {
    class Thread;
}

namespace SCESS {
    class Molecule;
}

namespace SCESS::Integrals {
    struct MolInts;
}

namespace SCESS::HF {
    struct HF_Wfn;
}

namespace SCESS::MCSCF {
    //
    using TEITensor = Eigen::Tensor<double, 4>;
    //
    //The starting orbitals: Auto takes RHF orbitals for closed-shell singlets and UHF natural orbitals otherwise
    enum class Guess { Auto, RHF, UNO };
    //
    struct CASOptions {
        //The active space (electrons, orbitals); required
        int nActiveElectrons = -1;
        int nActiveOrbitals = -1;
        //0-based indices (in the order of the StartingOrbitals) of the active orbitals; empty for the orbitals
        //following the inactive ones
        std::vector<int> activeOrbitals;
        //The state of the requested spin (0 = the lowest)
        int root = 0;
        //Weights of the roots 0, 1, ... to average over (state averaging); empty for the single state root
        std::vector<double> stateWeights;
        //lambda of the penalty lambda (S^2 - S(S + 1)) that keeps the CI on the requested spin; 0 disables it
        double spinShift = 0.5;
        Guess guess = Guess::Auto;
        //Davidson convergence on the residual norms of the CI
        double ciResidualTolerance = 1e-8;
        //CASSCF convergence: the energy change and the norm of the orbital gradient
        double energyTolerance = 1e-8;
        double gradientTolerance = 1e-5;
        int maxMacroIterations = 100;
        //Number of L-BFGS step pairs kept
        int lbfgsMemory = 10;
        //Initial trust radius (the norm of the orbital rotation of a step)
        double maxStep = 0.5;
        //After convergence, look for a negative eigenvalue of the orbital Hessian and, at a saddle point (e.g. one
        //protected by the symmetry of the starting orbitals), continue the optimisation down it
        bool stabilityCheck = true;
        //SCF of the starting orbitals
        double scfConvergence = 1e-12;
        size_t scfMaxIterations = 200;
    };
    //
    //Columns [inactive | active | virtual] of the orbital coefficients
    struct OrbitalPartition {
        Eigen::Index nInactive = 0, nActive = 0, nVirtual = 0;
        //Active electrons of each spin (M_s = (nAlphaActive - nBetaActive) / 2)
        int nAlphaActive = 0, nBetaActive = 0;
        //Number of active space determinants
        double nDeterminants = 0.0;

        [[nodiscard]] Eigen::Index nOrbitals() const { return nInactive + nActive + nVirtual; }
        [[nodiscard]] int nActiveElectrons() const { return nAlphaActive + nBetaActive; }
        //S(S + 1) of the high-spin state of the active electrons
        [[nodiscard]] double TargetSpinSquared() const {
            const double S = 0.5 * (nAlphaActive - nBetaActive);
            return S * (S + 1.0);
        }
    };
    //
    //Largest active space and number of determinants accepted
    constexpr int MAX_ACTIVE_ORBITALS = 64;
    constexpr double MAX_DETERMINANTS = 5e7;
    //
    //The partition of the active space of options for nAlpha and nBeta electrons in nOrbitals orbitals. Throws
    //std::invalid_argument with a description of the problem when the active space is impossible.
    OrbitalPartition SelectActiveSpace(size_t nAlpha, size_t nBeta, Eigen::Index nOrbitals,
                                       const CASOptions &options);
    //
    //Parses "6,6" or "(6,6)" into (electrons, orbitals) and "1,2,5" (1-based) into 0-based indices; throws
    //std::invalid_argument on malformed input
    std::pair<int, int> ParseActiveSpace(const std::string &text);
    std::vector<int> ParseOrbitalList(const std::string &text);
    //
    //"CASSCF(6,6)" or "CASCI(4,4)"
    std::string MethodName(bool scf, int nActiveElectrons, int nActiveOrbitals);
    //
    struct StartingOrbitals {
        //AO x MO coefficients: the canonical RHF orbitals, or the UHF natural orbitals in blocks of the nBeta most
        //occupied, the nAlpha - nBeta singly occupied and the empty ones, each block quasi-canonical (in energy
        //order) on the spin-averaged UHF Fock matrix
        Eigen::MatrixXd C;
        //Orbital energies (quasi-canonical for the natural orbitals)
        Eigen::VectorXd values;
        //From UHF natural orbitals
        bool natural = false;
        //Energy of the SCF they come from
        double E_reference = 0.0;
        //"RHF" or "UHF"
        std::string referenceName;
    };
    //
    //RHF orbitals for closed-shell singlets (guess Auto or RHF) and UHF natural orbitals otherwise, from the SCF on
    //mints for the electrons (charge and multiplicity) of molecule
    StartingOrbitals MakeStartingOrbitals(const Integrals::MolInts &mints, const Molecule &molecule,
                                          const CASOptions &options, const DH::Thread *thread = nullptr,
                                          std::stringstream *console = nullptr);
    //The canonical orbitals of an RHF wavefunction
    StartingOrbitals StartingOrbitalsFromRHF(const HF::HF_Wfn &rhf);
    //Whether options select UHF natural orbitals for molecule
    bool UsesNaturalOrbitals(const Molecule &molecule, const CASOptions &options);
    //
    //The starting orbitals reordered into [inactive | active | virtual] columns
    Eigen::MatrixXd OrderColumns(const StartingOrbitals &start, const OrbitalPartition &partition,
                                 const CASOptions &options, std::stringstream *console = nullptr);
    //
    //The Hamiltonian of the active space: E_core + sum h_tu E_tu + 1/2 sum (tu|vw) e_tuvw over the active orbitals
    struct ActiveHamiltonian {
        //Nuclear repulsion and the energy of the inactive (core) electrons
        double E_core = 0.0;
        //Inactive Fock matrix h + 2 J[D_core] - K[D_core] (AO), with D_core = C_inactive C_inactive^T
        Eigen::MatrixXd FI_AO;
        //FI over the active orbitals
        Eigen::MatrixXd h;
        //(tu|vw) over the active orbitals
        TEITensor aaaa;
        //(pu|vw), p over every orbital and u, v, w over the active ones (only for CASSCF)
        TEITensor paaa;
    };
    //
    ActiveHamiltonian BuildActiveHamiltonian(const Integrals::MolInts &mints, const Eigen::MatrixXd &C,
                                             const OrbitalPartition &partition, double Vnn, bool withPaaa);
    //
    struct CAS_Wfn {
        bool converged = false;
        //CASSCF macro-iterations
        int iterations = 0;
        OrbitalPartition partition;
        //Total energy (with the nuclear repulsion) of the target root, or the state average
        double energy = 0.0;
        //Total energies and <S^2> of the roots found
        Eigen::VectorXd rootEnergies, rootSpinSquared;
        //The root the energy is of (it can differ from options.root after root tracking)
        int targetRoot = 0;
        //One column per root, C(I_beta, I_alpha) flattened, over the final orbitals
        Eigen::MatrixXd ciVectors;
        //Final AO x MO coefficients [inactive | active (natural orbitals) | virtual], with the inactive and virtual
        //orbitals canonical (diagonalising FI + FA)
        Eigen::MatrixXd C;
        //Orbital energies (pseudo-energies diag(FI + FA) for the active orbitals)
        Eigen::VectorXd orbitalEnergies;
        //2 (inactive), the natural occupations (active) and 0 (virtual)
        Eigen::VectorXd occupations;
        //Spin-summed active 1- and 2-RDMs over the final active orbitals
        Eigen::MatrixXd gamma;
        TEITensor Gamma;
        double spinSquared = 0.0;
        double E_core = 0.0;
        //CASCI energy on the starting orbitals (CASSCF)
        double E_startCASCI = 0.0;
        //Norm of the final orbital gradient (CASSCF)
        double gradientNorm = 0.0;
        //The largest determinants of the target root: coefficient and occupation of the active orbitals
        //(2, a, b or 0)
        std::vector<std::pair<double, std::string> > leadingDeterminants;
    };
    //
    //CASCI on the orbitals C ([inactive | active | virtual] columns)
    CAS_Wfn CASCI(const Integrals::MolInts &mints, const Eigen::MatrixXd &C, const OrbitalPartition &partition,
                  double Vnn, const CASOptions &options, const DH::Thread *thread = nullptr,
                  std::stringstream *console = nullptr);
    //
    //CASSCF from the orbitals C ([inactive | active | virtual] columns): two-step, the CI solved for every orbital
    //step and the orbitals optimised by L-BFGS on the exact orbital gradient in a trust region
    CAS_Wfn CASSCF(const Integrals::MolInts &mints, const Eigen::MatrixXd &C, const OrbitalPartition &partition,
                   double Vnn, const CASOptions &options, const DH::Thread *thread = nullptr,
                   std::stringstream *console = nullptr);
    //
    //CASCI or CASSCF for the electrons (charge and multiplicity) of molecule from the starting orbitals: selects and
    //validates the active space (std::invalid_argument when it is impossible), orders the orbitals and runs the
    //method
    CAS_Wfn RunCAS(bool scf, const Integrals::MolInts &mints, const Molecule &molecule,
                   const StartingOrbitals &start, const CASOptions &options, const DH::Thread *thread = nullptr,
                   std::stringstream *console = nullptr);
    //
    //The CASCI states of the multiplicity of wfn on its final orbitals
    struct CASStateSet {
        //Total energy of the lowest state
        double groundEnergy = 0.0;
        //Its spin-summed density over the inactive and active orbitals of wfn.C
        Eigen::MatrixXd groundGamma;
        //The excited states (gammaMO over the inactive and active orbitals of wfn.C)
        Excited::ExcitedStateSet states;
    };
    //
    //The lowest state and the excited states options asks for, as CASCI roots on the final orbitals of wfn (for
    //CASSCF the orbitals of its target root or state average), with densities and (given AO dipole integrals)
    //transition dipoles
    CASStateSet CASStates(const Integrals::MolInts &mints, const CAS_Wfn &wfn, double Vnn,
                          const std::array<Eigen::MatrixXd, 3> *dipole, const Excited::ExcitedStateOptions &options,
                          const CASOptions &casOptions, const DH::Thread *thread = nullptr,
                          std::stringstream *console = nullptr);
    //
    //The non-redundant rotations (p, q), p > q, of the partition: active-inactive, virtual-inactive and
    //virtual-active, in the order of OrbitalGradient
    std::vector<std::pair<Eigen::Index, Eigen::Index> > RotationPairs(const OrbitalPartition &partition);
    //
    //dE/dkappa_pq of the CASCI energy over the orbitals C exp(kappa), kappa antisymmetric with the independent
    //kappa_pq of RotationPairs, at kappa = 0. The CASCI energy is returned through energy.
    Eigen::VectorXd OrbitalGradient(const Integrals::MolInts &mints, const Eigen::MatrixXd &C,
                                    const OrbitalPartition &partition, double Vnn, const CASOptions &options,
                                    double *energy = nullptr);
    //
    //C exp(kappa), kappa from the packed rotations of RotationPairs, re-orthonormalised against the overlap S
    Eigen::MatrixXd RotateOrbitals(const Eigen::MatrixXd &C, const Eigen::MatrixXd &S,
                                   const OrbitalPartition &partition, const Eigen::VectorXd &kappa);
    //
    //
}
