#pragma once
#include <functional>
#include <optional>
#include <ostream>
#include <string>
#include <string_view>
#include <vector>
#include <Eigen/Core>


//Options and results shared by every excited state method (CIS, CISD, FCI, CASCI/CASSCF and EOM-CCSD): how many
//states to find, and the table of states they report
namespace SCESS::Excited {
    //
    constexpr double HARTREE_TO_EV = 27.211386245988;
    //
    //The spin manifolds to find states in (for a closed-shell singlet reference)
    enum class Spin { Singlet, Triplet, Both };
    //
    //"singlet", "triplet" or "both" (case insensitive)
    std::optional<Spin> ParseSpin(std::string_view text);
    //
    struct ExcitedStateOptions {
        //The number of excited states per spin manifold. With emax_eV as well, the lowest nRoots states that lie
        //below emax_eV. 0 with no emax_eV: the method's ground state only.
        int nRoots = 0;
        //Every state with an excitation energy up to this (in eV) above the ground state
        std::optional<double> emax_eV;
        Spin spin = Spin::Singlet;
        //Convergence on the residual norm of every state
        double residualTolerance = 1e-6;
        //Compute the one-particle density matrix of every state
        bool densities = false;
        //EOM-CC only: compute the left eigenvectors (implied by densities and oscillator strengths)
        bool leftVectors = false;
        //
        //Whether any excited states are requested
        [[nodiscard]] bool Requested() const { return nRoots > 0 || emax_eV.has_value(); }
        [[nodiscard]] bool Wants(Spin manifold) const { return spin == Spin::Both || spin == manifold; }
    };
    //
    //A configuration (determinant or spin-adapted excitation) contributing to a state
    struct Configuration {
        //Its weight in the state (squared coefficient)
        double weight = 0.0;
        //E.g. "5 -> 6 (H -> L)"
        std::string label;
    };
    //
    struct ExcitedState {
        //S1, S2, ... T1, ... (S0 for the ground state)
        std::string label;
        //2S + 1
        int multiplicity = 1;
        //Total energy (Eh)
        double energy = 0.0;
        //Excitation energy above the ground state (Eh)
        double omega = 0.0;
        //<S^2> where the method computes it (-1 otherwise)
        double spinSquared = -1.0;
        bool converged = true;
        std::optional<double> oscillatorStrength;
        //<0|mu|k> (length gauge, au)
        std::optional<Eigen::Vector3d> transitionDipole;
        //The largest contributions, descending
        std::vector<Configuration> dominant;
        //Spin-summed one-particle density matrix over the method's MOs, and alpha - beta
        std::optional<Eigen::MatrixXd> gammaMO;
        std::optional<Eigen::MatrixXd> spinGammaMO;
        //
        [[nodiscard]] double OmegaEV() const { return omega * HARTREE_TO_EV; }
    };
    //
    struct ExcitedStateSet {
        std::string method;
        //Total ground state energy (Eh)
        double groundEnergy = 0.0;
        //Ascending in excitation energy
        std::vector<ExcitedState> states;
        //
        //The state labelled label ("S1", "T2"; case insensitive), or nullptr
        [[nodiscard]] const ExcitedState *Find(std::string_view label) const;
        //Sorts the states by excitation energy and labels them S1, S2, ..., T1, ... by multiplicity
        void SortAndLabel();
    };
    //
    //"S" for singlets, "D" doublets, "T" triplets, "Q" quartets, "P" pentets
    std::string MultiplicityLetter(int multiplicity);
    //
    //The excitation energies and vectors of a set of roots from one eigensolve
    struct RootBatch {
        //Ascending excitation energies (Eh)
        Eigen::VectorXd omegas;
        //One column per root
        Eigen::MatrixXd vectors;
        std::vector<bool> converged;
    };
    //
    //Solves for nRoots roots, optionally starting from the vectors of a previous solve
    using RootSolve = std::function<RootBatch(Eigen::Index nRoots, const Eigen::MatrixXd *warmStart)>;
    //
    /**
     * Runs solve with the number of roots the options ask for and keeps the states within them.
     * - nRoots alone: the lowest nRoots.
     * - emax_eV alone: starting from initialEstimate roots, doubles the number (warm started) until the highest
     *   converged root lies above emax or the space is exhausted, then keeps every root up to emax, together with any
     *   root degenerate (within 1e-5 Eh) with the last one kept.
     * - Both: the lowest nRoots, then only those up to emax.
     * @param dimension The size of the space (the most roots there can be)
     * @param initialEstimate The first number of roots to try for emax, e.g. CountBelow(diagonal, emax) + 3
     */
    RootBatch SolveUpTo(const ExcitedStateOptions &options, Eigen::Index dimension, Eigen::Index initialEstimate,
                        const RootSolve &solve);
    //
    //The number of entries of the excitation-energy-like diagonal (Eh) up to emaxHartree
    Eigen::Index CountBelow(const Eigen::VectorXd &diagonalOmegas, double emaxHartree);
    //
    //Oscillator strength f = 2/3 omega <0|mu|k>.<k|mu|0> (length gauge; mu0k and muk0 differ for non-Hermitian
    //methods)
    double OscillatorStrength(double omega, const Eigen::Vector3d &mu0k, const Eigen::Vector3d &muk0);
    //
    //Names a spatial MO (0-based p, nOcc doubly occupied) as "5 (H)", "4 (H-1)", "6 (L)", "8 (L+2)"
    std::string DescribeOrbital(Eigen::Index p, Eigen::Index nOcc);
    //
    //The excited state table: label, <S^2> or multiplicity, total energy, excitation energy (Eh and eV), oscillator
    //strength and dominant configurations
    void Print(const ExcitedStateSet &set, std::ostream &out);
    //
    //
}
