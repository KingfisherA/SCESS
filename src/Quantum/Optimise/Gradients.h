#pragma once
#include <functional>
#include <optional>
#include <ostream>
#include <Eigen/Core>

namespace SCESS {
    class BasisSet;
    class Molecule;
}

namespace SCESS::HF {
    struct HF_Wfn;
}

namespace DH {
    class Thread;
}

//Nuclear gradients of the energy. A gradient is a 3 x nAtoms matrix in hartree / bohr whose column a is dE/dR_a.
namespace SCESS::Gradients {
    //
    //
    using Gradient = Eigen::Matrix3Xd;
    //
    //dVnn/dR of the nuclear repulsion energy
    Gradient NuclearRepulsion(const Molecule &molecule);
    //
    /**
     * Analytic gradient of a converged RHF or UHF wavefunction (wfn.isUHF selects which), including the nuclear
     * repulsion. Uses the first derivative integrals of libint2:
     *   dE/dx = sum D (dh/dx) + 1/2 sum Gamma (d(mn|ls)/dx) - sum W (dS/dx) + dVnn/dx
     * with the total density D, the two-particle density Gamma of the determinant and the energy-weighted density W.
     * The two-electron derivatives are contracted shell quartet by shell quartet, so no derivative tensor is stored.
     * @param basis A basis set loaded by name (with libint2 shells) on the same molecule as the wavefunction
     * @return An empty optional if the calculation was stopped
     */
    std::optional<Gradient> SCF(const Molecule &molecule, const BasisSet &basis, const HF::HF_Wfn &wfn,
                                const DH::Thread *thread = nullptr);
    //
    //The energy of a geometry, or nothing if it could not be evaluated (e.g. the calculation was stopped)
    using EnergyFunction = std::function<std::optional<double>(const Molecule &)>;
    //
    //The displacement of each Cartesian coordinate in the central differences, in bohr. The truncation error is
    //O(h^2) (about 1e-6 Eh/bohr) while the noise of an energy converged to 1e-10 is about 1e-10 / h.
    inline constexpr double FINITE_DIFFERENCE_STEP = 0.005;
    //
    /**
     * Central finite-difference gradient, dE/dx = (E(x + h) - E(x - h)) / 2h, for any method with an energy.
     * Costs 6 nAtoms energy evaluations. Not suitable for the stochastic (QMC) methods.
     * @param console Optional progress output (one line per atom)
     * @return An empty optional if any energy could not be evaluated
     */
    std::optional<Gradient> FiniteDifference(const Molecule &molecule, const EnergyFunction &energy,
                                             double step = FINITE_DIFFERENCE_STEP,
                                             const DH::Thread *thread = nullptr, std::ostream *console = nullptr);
    //
    //
}
