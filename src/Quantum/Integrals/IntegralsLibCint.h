#pragma once
#include <complex>
#include <vector>
#include <Eigen/Core>
#include <unsupported/Eigen/CXX11/Tensor>

namespace DH {
    class Thread;
}

namespace libint2 {
    struct Shell;
}

namespace SCESS {
    class BasisSet;
    class Molecule;
}

//
//
//Spinor (two component) integrals from libcint, for Dirac-Hartree-Fock. libcint's own header is only included by
//the implementation: it defines function-like macros (atm(), bas()) that would leak into other code.
namespace SCESS::Integrals::LibCint {
    //
    //
    using Complex = std::complex<double>;
    //Chemists' notation, spinor functions
    using ComplexTEI = Eigen::Tensor<Complex, 4>;
    //
    enum class NuclearModel {
        Point,
        //The Gaussian nuclear charge distribution of Visscher and Dyall, At. Data Nucl. Data Tables 67, 207 (1997)
        Gaussian
    };
    //
    //A basis set (and the nuclei) in libcint's atm/bas/env format. Every shell has kappa = 0, so a shell of angular
    //momentum l holds 4l + 2 spinor functions: the 2l functions of j = l - 1/2 followed by the 2l + 2 of j = l + 1/2.
    struct CintBasis {
        std::vector<int> atm, bas;
        std::vector<double> env;
        //First spinor function of each shell, with the total number of spinor functions at the end
        std::vector<int> shellOffsets;
        int nAtoms = 0, nShells = 0;
        //Number of spinor functions (the size of each of the large and small component bases)
        int n2c = 0;
        NuclearModel nuclearModel = NuclearModel::Point;

        [[nodiscard]] int ShellSize(int shell) const { return shellOffsets[shell + 1] - shellOffsets[shell]; }
        [[nodiscard]] int AngularMomentum(int shell) const;
        [[nodiscard]] int NumPrimitives(int shell) const;
        [[nodiscard]] int ShellAtom(int shell) const;
        [[nodiscard]] Eigen::Vector3d Centre(int shell) const;
        //libcint's normalised contraction coefficients (primitive normalisation included) and the exponents
        [[nodiscard]] const double *Exponents(int shell) const;
        [[nodiscard]] const double *Coefficients(int shell) const;
        //The nuclear charge, position and Gaussian nucleus exponent (0 for a point nucleus) of an atom
        [[nodiscard]] int AtomCharge(int atom) const;
        [[nodiscard]] Eigen::Vector3d AtomCentre(int atom) const;
        [[nodiscard]] double AtomNuclearExponent(int atom) const;
    };
    //
    //The shells of the basis set (contracted as in the basis set file), renormalised in libcint's convention. The
    //spinor functions are always built from pure angular functions, even where the basis set uses Cartesian shells.
    CintBasis BuildCintBasis(const BasisSet &basisSet, const Molecule &mol, NuclearModel nuclearModel);
    //The same from libint2 shells (each centred on an atom of mol, with one contraction)
    CintBasis BuildCintBasis(const std::vector<libint2::Shell> &shells, const Molecule &mol,
                             NuclearModel nuclearModel);
    //
    enum class OneElectron {
        //<i|j>
        Overlap,
        //<i|V_nuc|j>
        Nuclear,
        //<sigma.p i|sigma.p j>
        SpSp,
        //<sigma.p i|V_nuc|sigma.p j>
        SpNucSp
    };
    //The (Hermitian) n2c x n2c matrix of a spinor one electron operator
    Eigen::MatrixXcd SpinorOneElectron(const CintBasis &basis, OneElectron op);
    //
    enum class TwoElectron {
        //(ij|kl)
        LLLL,
        //(sigma.p i sigma.p j|kl)
        SSLL,
        //(sigma.p i sigma.p j|sigma.p k sigma.p l)
        SSSS
    };
    //The n2c^4 tensor of a spinor two electron integral (chemists' notation) multiplied by scale. Empty if the
    //thread was asked to stop.
    ComplexTEI SpinorTwoElectron(const CintBasis &basis, TwoElectron op, double scale,
                                 const DH::Thread *thread = nullptr);
    //
    //The transformation from the Cartesian functions of a shell of angular momentum l (in libcint's order: x
    //descending, then y descending, each with the same radial normalisation) to its 4l + 2 spinor functions (kappa
    //0): spinor function m = sum_c alpha(c, m) g_c |alpha> + beta(c, m) g_c |beta>. Includes libcint's common
    //normalisation factor of s and p shells, so it applies to the Cartesian functions built from Coefficients().
    void CartesianToSpinor(int l, Eigen::MatrixXcd &alpha, Eigen::MatrixXcd &beta);
    //
    //The exponent zeta of the Visscher-Dyall Gaussian nucleus rho(r) ~ exp(-zeta r^2) (in bohr^-2), from the mass
    //number of the most abundant isotope
    double GaussianNucleusExponent(int Z);
    //
    //
}
