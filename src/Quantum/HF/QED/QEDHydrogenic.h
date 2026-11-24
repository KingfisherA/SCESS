#pragma once
#include <memory>
#include <vector>
#include <Eigen/Core>
//
#include "QEDRadial.h"
#include "QEDSTYData.h"

//
//
//Hydrogen-like (one electron) Dirac states of a single nucleus, and the model self-energy operator of Shabaev,
//Tupitsyn and Yerokhin, PRA 88, 012513 (2013), built from them.
//
//The four component state is psi = (P(r)/r Omega_{kappa m}, i Q(r)/r Omega_{-kappa m}).
namespace SCESS::HF::QED {
    //
    //
    //Orbital angular momentum l of the large component of kappa, and that of the small component (of -kappa)
    inline int KappaL(int kappa) { return kappa > 0 ? kappa : -kappa - 1; }
    //
    //The exact Dirac-Coulomb (point nucleus) energy without the rest mass
    double DiracCoulombEnergy(int Z, int n, int kappa);
    //
    struct HydrogenicState {
        int n = 0, kappa = 0;
        //Energy without the rest mass
        double energy = 0.0;
        //Coefficients of the large and small component radial basis functions
        Eigen::VectorXd a, b;
        std::shared_ptr<const std::vector<double> > exponents;

        [[nodiscard]] double P(double r) const;
        [[nodiscard]] double Q(double r) const;
    };
    //
    //The lowest nStates bound states of one kappa, from a radial even-tempered Gaussian basis with restricted
    //kinetic balance (the small component basis is (d/dr + kappa/r) of the large one / 2c). The phase makes P
    //positive at small r.
    std::vector<HydrogenicState> SolveHydrogenic(const Nucleus &nucleus, int kappa, int nStates);
    //
    //int_0^inf f(r) dr for the radial functions of the hydrogenic states of a nucleus
    double RadialIntegral(const Nucleus &nucleus, const std::function<double(double)> &f);
    //
    //
    //The model SE operator of one nucleus:
    //   h_SE = sum_kappa A_kappa exp(-c r) P_kappa + sum_{i,k} |phi_i> B_ik <phi_k|
    //P_kappa projects onto the angular symmetry kappa; the projector functions
    //   phi_i = (1/2)(I - (-1)^{n_i - l} beta) exp(-2 Z r/(1 + l)) psi_i
    //keep only the large (n_i - l odd) or the small component of the H-like states ns (n <= 3), np and nd (n <= 4).
    //A_kappa reproduces the SE of the lowest state of each kappa, and B reproduces all the tabulated matrix elements
    //between the projector states (STY Eqs. 14-22).
    class STYModel {
    public:
        //Needs 10 <= Z <= 120. The tables of the extended nucleus are used for a Gaussian nucleus.
        explicit STYModel(const Nucleus &nucleus);

        struct Symmetry {
            int kappa = 0, l = 0;
            STYSymmetry table = STYSymmetry::S;
            double A = 0.0;
            //The H-like states of the projectors, and whether each projector is the large component
            std::vector<HydrogenicState> states;
            std::vector<bool> large;
            Eigen::MatrixXd B;
        };

        [[nodiscard]] const Nucleus &GetNucleus() const { return mNucleus; }
        [[nodiscard]] const std::vector<Symmetry> &Symmetries() const { return mSymmetries; }
        //The radial factor of projector i of a symmetry: rho_l(r) P_i(r)/r (large) or rho_l(r) Q_i(r)/r (small)
        [[nodiscard]] double Projector(const Symmetry &symmetry, size_t i, double r) const;
        //The tabulated SE matrix element <psi_i|Sigma|psi_k> of H-like states n and n' of a symmetry (in hartree)
        [[nodiscard]] double ExactMatrixElement(const Symmetry &symmetry, int n, int nPrime) const;
        //<psi|h_SE|psi> of an H-like state of one of the symmetries (and the local part alone, if asked)
        [[nodiscard]] double Expectation(const HydrogenicState &state, double *local = nullptr) const;

    private:
        Nucleus mNucleus;
        std::vector<Symmetry> mSymmetries;
    };
    //
    //(alpha/pi)(alpha Z)^4/(n n')^(3/2) mc^2 in hartree, the unit of the functions F(Z)
    double SelfEnergyUnit(int Z, int n, int nPrime);
    //
    //
}
