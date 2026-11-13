#pragma once
#include <functional>
#include <optional>
#include <ostream>
#include <string>
#include <vector>
#include <Eigen/Core>
//
#include "Quantum/Molecule.h"

namespace DH {
    class Thread;
}

//Geometry optimisation by the geometry direct inversion in the iterative subspace (GDIIS) method of Csaszar and Pulay
//(J. Mol. Struct. 114, 31 (1984)) in Cartesian coordinates, with the safeguards of Farkas and Schlegel (Phys. Chem.
//Chem. Phys. 4, 11 (2002)):
//  - each previous geometry x_i has the error vector e_i = -H^-1 g_i (its quasi-Newton step), and the coefficients
//    c (sum c = 1) minimising |sum c_i e_i| give the next geometry x = sum c_i (x_i + e_i)
//  - the GDIIS step is accepted only if it is close in direction and not much longer than the rational function
//    optimisation (RFO) step from the latest geometry; otherwise the oldest geometries are dropped until it is, and
//    with too few left the RFO step is taken instead
//  - the Hessian H starts as Lindh's model Hessian (Chem. Phys. Lett. 241, 423 (1995)) and is BFGS updated
//  - steps are limited by a trust radius which follows the ratio of the actual to the predicted energy change
//Rigid translations and rotations are projected out of the gradients and steps.
namespace SCESS::Optimise {
    //
    //
    //Convergence criteria in atomic units (Gaussian's): every force component and every predicted displacement
    //below its maximum and their RMS below the RMS limits. Converged too if the forces are 100 times below the limits.
    struct Criteria {
        //Hartree / bohr
        double maxForce = 4.5e-4;
        double rmsForce = 3.0e-4;
        //Bohr
        double maxStep = 1.8e-3;
        double rmsStep = 1.2e-3;
    };
    //
    enum class Convergence : int {
        Loose = 0,
        Normal,
        Tight,
        VeryTight
    };
    //
    const char *ConvergenceName(Convergence convergence);
    Criteria GetCriteria(Convergence convergence);
    //
    struct Settings {
        Criteria criteria;
        int maxIterations = 50;
        //Most previous geometries in the GDIIS subspace
        int maxSubspace = 6;
        //Trust radius on the length of each step, in bohr
        double trustRadius = 0.3;
        double minTrustRadius = 1e-3;
        double maxTrustRadius = 1.0;
    };
    //
    //The energy and gradient (3 x nAtoms, hartree / bohr) of a geometry
    struct Point {
        double energy = 0.0;
        Eigen::Matrix3Xd gradient;
    };
    //
    //Evaluates a geometry; nothing if it could not be (e.g. the calculation was stopped)
    using PointFunction = std::function<std::optional<Point>(const Molecule &)>;
    //
    //One geometry of the optimisation
    struct Step {
        //From 1
        int iteration = 0;
        double energy = 0.0;
        double maxForce = 0.0, rmsForce = 0.0;
        //Of the step taken from this geometry (zero at the last geometry of a converged optimisation)
        double maxStep = 0.0, rmsStep = 0.0;
        //"GDIIS(n)" with the number of geometries combined, "RFO" or "" at the converged geometry
        std::string stepType;
        bool converged = false;
    };
    //
    enum class Status {
        Converged,
        //Stopped after Settings::maxIterations geometries
        MaxIterations,
        //A geometry could not be evaluated
        Failed
    };
    //
    struct Result {
        Status status = Status::Failed;
        //The last geometry evaluated (the optimised geometry when converged) and its energy and gradient
        Molecule geometry;
        double energy = 0.0;
        Eigen::Matrix3Xd gradient;
        std::vector<Step> history;

        [[nodiscard]] bool Converged() const { return status == Status::Converged; }
    };
    //
    //Called after each geometry is evaluated (on the calling thread), with that geometry and its step
    using StepCallback = std::function<void(const Molecule &, const Step &)>;
    //
    /**
     * Minimises the energy over the nuclear positions with GDIIS
     * @param start The initial geometry; the optimised one keeps its atoms and bonds
     * @param evaluate The energy and gradient of a geometry
     * @param thread Stops the optimisation when asked to (the last evaluated geometry is returned, status Failed)
     * @param console Optional progress output
     */
    Result GDIIS(const Molecule &start, const PointFunction &evaluate, const Settings &settings = {},
                 const DH::Thread *thread = nullptr, std::ostream *console = nullptr,
                 const StepCallback &onStep = {});
    //
    //Lindh's model Hessian in Cartesian coordinates (hartree / bohr^2), from stretches, bends and torsions between
    //every pair, triple and quadruple of atoms weighted by how close they are
    Eigen::MatrixXd ModelHessian(const Molecule &molecule);
    //
    //Writes the geometry in XYZ format (angstrom)
    void WriteXYZ(std::ostream &out, const Molecule &molecule, const std::string &comment = "");
    //
    //
}
