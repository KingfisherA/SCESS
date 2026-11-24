#pragma once
#include <functional>
#include <vector>
#include <Eigen/Core>

//
//
//The radial functions of the effective QED potentials of one nucleus, in atomic units (alpha = 1/c, and the reduced
//Compton wavelength of the electron is 1/c bohr). Every potential is the potential energy of an electron, so the
//nuclear attraction V_nuc(r) is negative.
//
//Vacuum polarisation: the Uehling potential (convolved with the nuclear charge distribution for a finite nucleus)
//and the simple Wichmann-Kroll potential of Flambaum and Ginges, PRA 72, 052115 (2005), Eq. (12), with the factor 2/3
//of their Eq. (11).
//Self-energy: the radiative potential of Flambaum and Ginges, Eqs. (7), (9) and (10): the high-frequency electric
//form factor term V_f, the low-frequency term V_l and the magnetic form factor term (i/(4 pi c^2)) gamma.grad G(r).
namespace SCESS::HF::QED {
    //
    //
    struct Nucleus {
        int Z = 0;
        Eigen::Vector3d centre = Eigen::Vector3d::Zero();
        //Exponent of the Gaussian charge distribution rho(r) ~ exp(-zeta r^2); 0 for a point nucleus
        double zeta = 0.0;

        [[nodiscard]] bool IsPoint() const { return zeta == 0.0; }
        //-Z/r, or -Z erf(sqrt(zeta) r)/r
        [[nodiscard]] double Potential(double r) const;
        [[nodiscard]] double PotentialDerivative(double r) const;
        //The charge distribution normalised to 1 (Gaussian nuclei only)
        [[nodiscard]] double Density(double r) const;
    };
    //
    //Gauss-Legendre nodes and weights on [a, b]
    void GaussLegendre(int n, double a, double b, std::vector<double> &x, std::vector<double> &w);
    //
    //n radial points, Gauss-Legendre in ln r on [rMin, rMax]; the weights are those of dr (without r^2)
    struct RadialGrid {
        std::vector<double> r, w;
    };
    RadialGrid LogRadialGrid(int n, double rMin, double rMax);
    //
    //The integrals over t of the potentials (t = cosh u removes their square root singularities at t = 1), for
    //x = 2 c r > 0:
    //K_U(x) = int_1^inf dt sqrt(t^2-1)/t^2 (1 + 1/(2t^2)) e^{-xt}                        (point Uehling)
    //K_1(x) = int_1^inf dt sqrt(t^2-1) (1/t^3 + 1/(2t^5)) e^{-xt}                        (finite nucleus Uehling)
    //I_g(x) = int_1^inf dt e^{-xt} / (t^2 sqrt(t^2-1)),  dI_g/dx                         (magnetic form factor)
    //I_f(x) = int_1^inf dt/sqrt(t^2-1) [(1 - 1/(2t^2))(ln(t^2-1) + L) - 3/2 + 1/t^2] e^{-xt}  (electric form factor)
    double UehlingKernel(double x);
    double UehlingFiniteKernel(double x);
    double MagneticIntegral(double x);
    double MagneticIntegralDerivative(double x);
    double ElectricIntegral(double x, double L);
    //
    //The potentials of one nucleus at distance r
    double Uehling(const Nucleus &nucleus, double r);
    double WichmannKroll(const Nucleus &nucleus, double r);
    double FlambaumGingesElectric(const Nucleus &nucleus, double r);
    double FlambaumGingesLowFrequency(const Nucleus &nucleus, double r);
    //G(r) = V_nuc(r) (I_g(2cr) - 1) / (4 pi c^2) and dG/dr: the magnetic term is i gamma.grad G
    double FlambaumGingesMagnetic(const Nucleus &nucleus, double r);
    double FlambaumGingesMagneticDerivative(const Nucleus &nucleus, double r);
    //
    //
    //A function tabulated on a grid uniform in ln x, interpolated through the four nearest points
    class LogTable {
    public:
        LogTable() = default;
        LogTable(double xMin, double xMax, double step, const std::function<double(double)> &f);
        //f(xMin) below the table and 0 above it
        [[nodiscard]] double operator()(double x) const;

    private:
        double mS0 = 0.0, mStep = 1.0;
        std::vector<double> mValues;
    };
    //
    //The same potentials as above, evaluated from tables (accurate to about 1e-9 relative), for evaluating them at
    //every point of a molecular grid. The tables of t are built once and shared; the finite nucleus Uehling
    //potential is tabulated per nucleus.
    class NucleusPotentials {
    public:
        explicit NucleusPotentials(const Nucleus &nucleus);

        [[nodiscard]] const Nucleus &GetNucleus() const { return mNucleus; }
        [[nodiscard]] double Uehling(double r) const;
        [[nodiscard]] double WichmannKroll(double r) const;
        //V_f + V_l
        [[nodiscard]] double FlambaumGingesLocal(double r) const;
        [[nodiscard]] double FlambaumGingesMagneticDerivative(double r) const;

    private:
        Nucleus mNucleus;
        //r V_U(r) of a finite nucleus
        LogTable mFiniteUehling;
    };
    //
    //
}
