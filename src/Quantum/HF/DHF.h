#pragma once
#include <memory>
#include <sstream>
#include <Eigen/Dense>
//
#include "Quantum/Integrals/IntegralsLibCint.h"

namespace SCESS {
    class BasisSet;
    class Molecule;
}

namespace DH {
    class Thread;
}

//
//
//Four component Dirac-Hartree-Fock with the Dirac-Coulomb Hamiltonian, in a restricted kinetically balanced basis:
//the small component functions are sigma.p chi for each large component (spinor) function chi. Kramers unrestricted
//(every spinor is occupied individually), as PySCF's scf.DHF, whose conventions it follows.
namespace SCESS::HF {
    //
    //
    //The speed of light in atomic units used by PySCF (pyscf.data.nist.LIGHT_SPEED)
    constexpr double SPEED_OF_LIGHT = 137.03599967994;
    //
    struct DHFOptions {
        //Include the (SS|SS) integrals. Without them the two electron interaction is (LL|LL) + (SS|LL) only.
        bool includeSSSS = true;
        Integrals::LibCint::NuclearModel nuclearModel = Integrals::LibCint::NuclearModel::Point;
        double convergeLimit = 1e-8;
        size_t maxIterations = 100;
    };
    //
    //The integrals of the four component basis: the first n2c functions are the large component ones, the rest the
    //small component ones (sigma.p chi, the factor 1/2c is in the integrals)
    struct DiracInts {
        //n4c x n4c overlap and core Hamiltonian
        Eigen::MatrixXcd S, H;
        //(LL|LL), (SS|LL) and (SS|SS) (the last empty when it is left out), each n2c^4 and including its factors of
        //1/2c
        Integrals::LibCint::ComplexTEI LLLL, SSLL, SSSS;
        Eigen::Index n2c = 0;
    };
    //
    //Memory of the in-core two electron integrals for n2c spinor functions per component
    double DiracIntegralBytes(size_t n2c, bool includeSSSS);
    //Most memory the two electron integrals may use: 16 GB, or SCESS_DHF_MAX_GB
    double DiracIntegralMemoryLimit();
    //
    //Throws if the two electron integrals would not fit in the memory limit (DiracIntegralMemoryLimit)
    DiracInts EvaluateDiracIntegrals(const Integrals::LibCint::CintBasis &basis, bool includeSSSS,
                                     const DH::Thread *thread = nullptr, std::stringstream *console = nullptr);
    //
    struct DHF_Wfn {
        //Total energy including the nuclear repulsion
        double E_DHF = 0.0;
        //One and two electron parts of the electronic energy, and the nuclear repulsion
        double E1 = 0.0, E2 = 0.0, Vnn = 0.0;
        bool converged = false;
        //Whether the (SS|SS) integrals were included
        bool includeSSSS = true;
        //n4c x n4c Fock and density matrices in the four component basis
        Eigen::MatrixXcd F, D;
        //One column of four component coefficients per spinor (large then small component), ordered by energy. The
        //first nNegative are the negative energy (positronic) solutions.
        Eigen::MatrixXcd C;
        Eigen::VectorXd energies;
        //1 for the occupied spinors
        Eigen::VectorXi occupation;
        Eigen::Index n2c = 0, nNegative = 0;
        //The basis the coefficients are expanded in (for plotting the spinors)
        std::shared_ptr<const Integrals::LibCint::CintBasis> basis;
    };
    //
    //intsOut, if given, receives the integrals (for the correlated Dirac-Coulomb methods)
    DHF_Wfn DHF(const Molecule &molecule, const BasisSet &basisSet, const DHFOptions &options = {},
                const DH::Thread *thread = nullptr, std::stringstream *console = nullptr,
                DiracInts *intsOut = nullptr);
    //
    DHF_Wfn DHF(const DiracInts &ints, std::shared_ptr<const Integrals::LibCint::CintBasis> basis,
                size_t nElectrons, double Vnn, const DHFOptions &options = {},
                const DH::Thread *thread = nullptr, std::stringstream *console = nullptr);
    //
    //
}
