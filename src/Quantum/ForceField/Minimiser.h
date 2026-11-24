#pragma once
#include <deque>
#include <functional>
#include <ostream>
#include <vector>
#include <Eigen/Core>
//
#include "Quantum/Molecule.h"
#include "Quantum/ForceField/UFF.h"

namespace DH {
    class Thread;
}

//Minimisation of a force field energy by L-BFGS (Nocedal, Math. Comp. 35, 773 (1980)) with a backtracking line search
//and a limit on how far any atom moves in one step. One iteration is taken at a time, so that a caller (the viewer)
//can show the geometry as it relaxes and move atoms between iterations.
namespace SCESS::ForceField {
    //
    //
    struct MinimiseSettings {
        //Converged when every component of the gradient on the free atoms is below this, in hartree / bohr
        //(1e-5 Eh/bohr is about 0.012 kcal/mol/angstrom)
        double maxForce = 1e-5;
        int maxIterations = 2000;
        //Furthest any atom moves in one iteration, in bohr
        double maxStep = 0.3;
        //Previous steps kept for the L-BFGS inverse Hessian
        int memory = 10;
    };
    //
    enum class MinimiseStatus {
        Running,
        Converged,
        //Stopped after MinimiseSettings::maxIterations iterations
        MaxIterations,
        //No step lowered the energy although the gradient is above the convergence limit
        Failed
    };
    //
    const char *MinimiseStatusName(MinimiseStatus status);
    //
    //The energy of the coordinates x, setting gradient to its derivative
    using Objective = std::function<double(const Eigen::VectorXd &x, Eigen::VectorXd &gradient)>;
    //
    //
    class Minimiser {
    public:
        //x: the starting coordinates, 3 per atom
        Minimiser(Objective objective, Eigen::VectorXd x, const MinimiseSettings &settings = {});

        //Takes one iteration; returns false (doing nothing) once the minimisation has finished
        bool Step();

        [[nodiscard]] MinimiseStatus GetStatus() const { return mStatus; }
        [[nodiscard]] bool IsRunning() const { return mStatus == MinimiseStatus::Running; }
        [[nodiscard]] const Eigen::VectorXd &Coordinates() const { return mX; }
        [[nodiscard]] double Energy() const { return mEnergy; }
        //The gradient, zero on the fixed atoms
        [[nodiscard]] const Eigen::VectorXd &Gradient() const { return mGradient; }
        [[nodiscard]] double MaxForce() const;
        [[nodiscard]] double RMSForce() const;
        [[nodiscard]] int Iterations() const { return mIterations; }
        [[nodiscard]] const MinimiseSettings &Settings() const { return mSettings; }

        //Holds atoms where they are (e.g. one being dragged); restarts a finished minimisation
        void SetFixedAtoms(std::vector<bool> fixed);
        //Moves to new coordinates, restarting a finished minimisation. The previous steps are forgotten unless
        //keepHistory, which is right when only fixed atoms moved (e.g. one being dragged): the curvature the history
        //holds is of the free atoms alone.
        void SetCoordinates(Eigen::VectorXd x, bool keepHistory = false);

    private:
        double Evaluate(const Eigen::VectorXd &x, Eigen::VectorXd &gradient) const;
        void UpdateStatus();
        void Restart();

        Objective mObjective;
        MinimiseSettings mSettings;
        MinimiseStatus mStatus = MinimiseStatus::Running;
        Eigen::VectorXd mX, mGradient;
        double mEnergy = 0.0;
        int mIterations = 0;
        std::vector<bool> mFixed;

        struct Correction {
            Eigen::VectorXd s, y;
            double rho;
        };
        std::deque<Correction> mHistory;
    };
    //
    //
    struct MinimiseResult {
        MinimiseStatus status = MinimiseStatus::Failed;
        Molecule geometry;
        //In hartrees
        double initialEnergy = 0.0, energy = 0.0;
        //Of the final geometry, in hartree / bohr
        double maxForce = 0.0;
        int iterations = 0;
        //UFF atom types
        std::vector<std::string> types;

        [[nodiscard]] bool Converged() const { return status == MinimiseStatus::Converged; }
    };
    //
    /**
     * Relaxes a geometry with UFF, e.g. to start a quantum chemical optimisation near a minimum
     * @param thread Stops the minimisation when asked to (status MaxIterations, at the last geometry)
     * @param console Optional summary output
     * @throws std::invalid_argument for an element UFF has no parameters for
     */
    MinimiseResult MinimiseUFF(const Molecule &molecule, const MinimiseSettings &settings = {},
                               std::ostream *console = nullptr, const DH::Thread *thread = nullptr);
    //
    /**
     * Relaxes a geometry with UFF using the given topology (e.g. from ForceField::BuildTopology) instead of
     * perceiving one, optionally holding some atoms fixed
     * @param fixed Empty, or one flag per atom: true atoms are not moved
     */
    MinimiseResult MinimiseUFF(const Molecule &molecule, Topology topology, const MinimiseSettings &settings,
                               const std::vector<bool> &fixed = {}, std::ostream *console = nullptr,
                               const DH::Thread *thread = nullptr);
    //
    //
}
