#pragma once
#include <memory>
#include <sstream>
#include <Eigen/Core>
//
#include "Quantum/Integrals/IntegralsLibCint.h"

//
//
//Effective QED potentials for four component Dirac-Hartree-Fock: one electron operators added to the Dirac-Coulomb
//core Hamiltonian, which include the leading (one loop) QED effects on the electrons of heavy atoms.
//
//Vacuum polarisation (VP):
//  Uehling         the Uehling potential of each nucleus (convolved with the Gaussian charge distribution for a
//                  Gaussian nucleus)
//  + Wichmann-Kroll  the simple Wichmann-Kroll potential of Flambaum and Ginges, PRA 72, 052115 (2005), Eq. (12),
//                  with their factor 2/3
//Self-energy (SE), one of:
//  Flambaum-Ginges   the radiative potential of Flambaum and Ginges (2005): the high- and low-frequency electric
//                  form factor terms and the magnetic form factor term i/(4 pi c^2) gamma.grad G(r), which couples the
//                  large and small components
//  Model operator    the model QED operator of Shabaev, Tupitsyn and Yerokhin, PRA 88, 012513 (2013): a semilocal
//                  potential plus a nonlocal part built from projectors on hydrogen-like states of each nucleus,
//                  which reproduces their tabulated SE matrix elements of the hydrogen-like ns (n <= 3), np and nd
//                  (n <= 4) states
//
//The SE terms are applied to the nuclei with 10 <= Z (and Z <= 120 for the model operator), the range they were
//fitted to; lighter atoms contribute negligibly. The VP terms are applied to every nucleus.
//
//The matrices are integrated on a grid of spheres around the nuclei (logarithmic radial grids and Lebedev angular
//grids, with Becke's partition between atoms).
namespace SCESS::HF {
    //
    //
    enum class QEDVacuumPolarisation { None, Uehling, UehlingWichmannKroll };
    enum class QEDSelfEnergy { None, FlambaumGinges, ModelOperator };
    const char *QEDName(QEDVacuumPolarisation vp);
    const char *QEDName(QEDSelfEnergy se);
    //
    struct QEDOptions {
        QEDVacuumPolarisation vacuumPolarisation = QEDVacuumPolarisation::None;
        QEDSelfEnergy selfEnergy = QEDSelfEnergy::None;
        //Converge DHF, then add the QED potentials to the Fock matrix and converge again (relaxing the spinors). If
        //false, the QED energy is the first order (perturbative) one of the DHF density.
        bool relax = true;
        //Project the QED potentials onto the electronic (positive energy) spinors of the DHF Fock matrix without
        //QED, V -> S C+ (C+^dagger V C+) C+^dagger S: the effective QED Hamiltonian acts in the no-pair space (STY
        //Eqs. 8 and 10). It leaves the first order energy unchanged; without it the relaxation includes the mixing
        //of the occupied spinors with the negative energy ones, which raises the energy (the DHF minimax) and is
        //large for the model operator, whose small component projectors couple strongly to the positronic states.
        bool positiveProjection = true;
        //Radial points per atom (the angular grid is Lebedev's 194 point one)
        int radialPoints = 200;

        [[nodiscard]] bool Any() const {
            return vacuumPolarisation != QEDVacuumPolarisation::None || selfEnergy != QEDSelfEnergy::None;
        }
    };
    //
    //The n4c x n4c matrices (large then small component basis, as DiracInts) of the VP and SE operators, and the WK
    //part of VP alone (included in VP), each Hermitian
    struct QEDOperator {
        Eigen::MatrixXcd VP, SE, WK;
    };
    //
    QEDOperator BuildQEDOperator(std::shared_ptr<const Integrals::LibCint::CintBasis> basis,
                                 const QEDOptions &options, std::stringstream *console = nullptr);
    //
    //The matrix of the nuclear attraction (of the basis' nuclear model) integrated on the same grid as the QED
    //operators, n4c x n4c. Compared with libcint's integrals it tests the grid and the assembly of the blocks.
    Eigen::MatrixXcd GridNuclearAttraction(std::shared_ptr<const Integrals::LibCint::CintBasis> basis,
                                           int radialPoints = 200);
    //
    //
}
