#include <Quantum/Q_PCH.h>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <boost/math/quadrature/exp_sinh.hpp>
#include <boost/math/quadrature/gauss.hpp>
//
#include "QEDRadial.h"
#include "Quantum/HF/DHF.h"

//
//
namespace SCESS::HF::QED {
    //
    //
    namespace {
        constexpr double c = SPEED_OF_LIGHT;
        constexpr double pi = std::numbers::pi;
        constexpr double sqrtPi = 1.7724538509055160273;
        //
        //int_0^inf f(u) du. The integrands decay at least as e^{-u}, so exp-sinh quadrature converges quickly; one
        //integrator per thread, as it caches its abscissas.
        template<class F>
        double HalfInfinite(F &&f) {
            thread_local boost::math::quadrature::exp_sinh<double> integrator;
            return integrator.integrate(f, 0.0, std::numeric_limits<double>::infinity(), 1e-13);
        }
        //
        //The 64-point Gauss-Legendre rule on [a, b]
        template<class F>
        double FiniteInterval(F &&f, double a, double b) {
            return boost::math::quadrature::gauss<double, 64>::integrate(f, a, b);
        }
    }
    //
    //
    double Nucleus::Potential(double r) const {
        if (IsPoint())
            return -Z / r;
        const double a = std::sqrt(zeta), x = a * r;
        if (x < 1e-4)
            return -Z * 2.0 * a / sqrtPi * (1.0 - x * x / 3.0);
        return -Z * std::erf(x) / r;
    }
    //
    double Nucleus::PotentialDerivative(double r) const {
        if (IsPoint())
            return Z / (r * r);
        const double a = std::sqrt(zeta), x = a * r;
        //erf(x) - 2x e^{-x^2}/sqrt(pi) = (2/sqrt(pi)) (2x^3/3 - 2x^5/5 + ...)
        if (x < 1e-3)
            return Z * 2.0 / sqrtPi * (2.0 * a * a * a * r / 3.0) * (1.0 - 0.6 * x * x);
        return Z * (std::erf(x) - 2.0 * x / sqrtPi * std::exp(-x * x)) / (r * r);
    }
    //
    double Nucleus::Density(double r) const {
        if (IsPoint())
            throw std::logic_error("A point nucleus has no charge density function");
        return std::pow(zeta / pi, 1.5) * std::exp(-zeta * r * r);
    }
    //
    //
    void GaussLegendre(int n, double a, double b, std::vector<double> &x, std::vector<double> &w) {
        x.resize(n);
        w.resize(n);
        const double mid = 0.5 * (a + b), half = 0.5 * (b - a);
        for (int i = 0; i < (n + 1) / 2; i++) {
            //Newton's method from the Tricomi estimate of the root
            double z = std::cos(pi * (i + 0.75) / (n + 0.5)), dp = 0.0;
            for (int iteration = 0; iteration < 100; iteration++) {
                double p0 = 1.0, p1 = 0.0;
                for (int k = 1; k <= n; k++) {
                    const double p2 = p1;
                    p1 = p0;
                    p0 = ((2.0 * k - 1.0) * z * p1 - (k - 1.0) * p2) / k;
                }
                dp = n * (z * p0 - p1) / (z * z - 1.0);
                const double dz = p0 / dp;
                z -= dz;
                if (std::abs(dz) < 1e-15)
                    break;
            }
            //Recompute the derivative at the converged root
            double p0 = 1.0, p1 = 0.0;
            for (int k = 1; k <= n; k++) {
                const double p2 = p1;
                p1 = p0;
                p0 = ((2.0 * k - 1.0) * z * p1 - (k - 1.0) * p2) / k;
            }
            dp = n * (z * p0 - p1) / (z * z - 1.0);
            x[i] = mid - half * z;
            x[n - 1 - i] = mid + half * z;
            w[i] = w[n - 1 - i] = 2.0 * half / ((1.0 - z * z) * dp * dp);
        }
    }
    //
    RadialGrid LogRadialGrid(int n, double rMin, double rMax) {
        RadialGrid grid;
        std::vector<double> s, ws;
        GaussLegendre(n, std::log(rMin), std::log(rMax), s, ws);
        grid.r.resize(n);
        grid.w.resize(n);
        for (int i = 0; i < n; i++) {
            grid.r[i] = std::exp(s[i]);
            grid.w[i] = ws[i] * grid.r[i];
        }
        return grid;
    }
    //
    //
    double UehlingKernel(double x) {
        return HalfInfinite([x](double u) {
            const double ch = std::cosh(u), th = std::tanh(u);
            return th * th * (1.0 + 0.5 / (ch * ch)) * std::exp(-x * ch);
        });
    }
    //
    double UehlingFiniteKernel(double x) {
        return HalfInfinite([x](double u) {
            const double ch = std::cosh(u), sh = std::sinh(u);
            const double ch2 = ch * ch;
            return sh * sh / (ch2 * ch) * (1.0 + 0.5 / ch2) * std::exp(-x * ch);
        });
    }
    //
    double MagneticIntegral(double x) {
        return HalfInfinite([x](double u) {
            const double ch = std::cosh(u);
            return std::exp(-x * ch) / (ch * ch);
        });
    }
    //
    double MagneticIntegralDerivative(double x) {
        return -HalfInfinite([x](double u) {
            const double ch = std::cosh(u);
            return std::exp(-x * ch) / ch;
        });
    }
    //
    double ElectricIntegral(double x, double L) {
        return HalfInfinite([x, L](double u) {
            if (u == 0.0)
                return 0.0;
            const double ch = std::cosh(u), ch2 = ch * ch;
            //ln(t^2 - 1) = 2 ln sinh u
            const double lnT = 2.0 * (u < 1e-3 ? std::log(u) + u * u / 6.0 : std::log(std::sinh(u)));
            return ((1.0 - 0.5 / ch2) * (lnT + L) - 1.5 + 1.0 / ch2) * std::exp(-x * ch);
        });
    }
    //
    //
    double Uehling(const Nucleus &nucleus, double r) {
        const double Z = nucleus.Z;
        if (nucleus.IsPoint())
            return -2.0 * Z / (3.0 * pi * c * r) * UehlingKernel(2.0 * c * r);

        //Convolution with the charge distribution, int_0^inf dr' r' rho(r') [K_1(2c|r-r'|) - K_1(2c(r+r'))]; the
        //integrand has a kink at r' = r, so the interval is split there
        const double rMax = 7.0 / std::sqrt(nucleus.zeta);
        auto integrand = [&](double rp) {
            return rp * nucleus.Density(rp) *
                   (UehlingFiniteKernel(2.0 * c * std::abs(r - rp)) - UehlingFiniteKernel(2.0 * c * (r + rp)));
        };
        double integral;
        if (r < rMax)
            integral = FiniteInterval(integrand, 0.0, r) + FiniteInterval(integrand, r, rMax);
        else
            integral = FiniteInterval(integrand, 0.0, rMax);
        return -2.0 * Z / (3.0 * c * c * r) * integral;
    }
    //
    double WichmannKroll(const Nucleus &nucleus, double r) {
        const double Z = nucleus.Z, cr = 1.62 * c * r;
        const double simple = -2.0 / (3.0 * pi * c) * nucleus.Potential(r) * 0.092 * Z * Z / (c * c) /
                              (1.0 + cr * cr * cr * cr);
        return 2.0 / 3.0 * simple;
    }
    //
    double FlambaumGingesElectric(const Nucleus &nucleus, double r) {
        const double Z = nucleus.Z, x = (Z - 80.0) / c, x2 = x * x;
        const double A = (1.071 - 1.976 * x2 - 2.128 * x2 * x + 0.169 * x2 * x2) * c * r /
                         (c * r + 0.07 * Z * Z / (c * c));
        const double L = 4.0 * std::log(c / Z + 0.5);
        return -A / (pi * c) * nucleus.Potential(r) * ElectricIntegral(2.0 * c * r, L);
    }
    //
    double FlambaumGingesLowFrequency(const Nucleus &nucleus, double r) {
        const double Z = nucleus.Z, B = 0.074 + 0.35 * Z / c;
        return B * Z * Z * Z * Z / (c * c * c) * std::exp(-Z * r);
    }
    //
    double FlambaumGingesMagnetic(const Nucleus &nucleus, double r) {
        return nucleus.Potential(r) * (MagneticIntegral(2.0 * c * r) - 1.0) / (4.0 * pi * c * c);
    }
    //
    double FlambaumGingesMagneticDerivative(const Nucleus &nucleus, double r) {
        const double x = 2.0 * c * r;
        return (nucleus.PotentialDerivative(r) * (MagneticIntegral(x) - 1.0) +
                nucleus.Potential(r) * 2.0 * c * MagneticIntegralDerivative(x)) / (4.0 * pi * c * c);
    }
    //
    //
    LogTable::LogTable(double xMin, double xMax, double step, const std::function<double(double)> &f) {
        mS0 = std::log(xMin);
        mStep = step;
        const int n = (int) std::ceil((std::log(xMax) - mS0) / step) + 1;
        mValues.resize(n);
        for (int i = 0; i < n; i++)
            mValues[i] = f(std::exp(mS0 + i * step));
    }
    //
    double LogTable::operator()(double x) const {
        const double position = (std::log(x) - mS0) / mStep;
        const int n = (int) mValues.size();
        if (position <= 0.0)
            return mValues.front();
        if (position >= n - 1)
            return 0.0;
        const int i0 = std::clamp((int) position - 1, 0, n - 4);
        const double t = position - i0;
        //Lagrange interpolation through i0, ..., i0 + 3 (t is measured from i0)
        const double l0 = -(t - 1.0) * (t - 2.0) * (t - 3.0) / 6.0;
        const double l1 = t * (t - 2.0) * (t - 3.0) / 2.0;
        const double l2 = -t * (t - 1.0) * (t - 3.0) / 2.0;
        const double l3 = t * (t - 1.0) * (t - 2.0) / 6.0;
        return l0 * mValues[i0] + l1 * mValues[i0 + 1] + l2 * mValues[i0 + 2] + l3 * mValues[i0 + 3];
    }
    //
    //
    namespace {
        //The integrals over t as functions of x = 2cr, for 1e-10 < x < 60 (they fall off as e^{-x})
        constexpr double TABLE_X_MIN = 1e-10, TABLE_X_MAX = 60.0, TABLE_STEP = 0.005;
        //
        struct TTables {
            LogTable uehling, uehlingFinite, magnetic, magneticDerivative, electricL, electric0;
        };
        //
        const TTables &GetTTables() {
            static const TTables tables = [] {
                TTables t;
                t.uehling = LogTable(TABLE_X_MIN, TABLE_X_MAX, TABLE_STEP, UehlingKernel);
                t.uehlingFinite = LogTable(TABLE_X_MIN, TABLE_X_MAX, TABLE_STEP, UehlingFiniteKernel);
                t.magnetic = LogTable(TABLE_X_MIN, TABLE_X_MAX, TABLE_STEP, MagneticIntegral);
                t.magneticDerivative = LogTable(TABLE_X_MIN, TABLE_X_MAX, TABLE_STEP, MagneticIntegralDerivative);
                //I_f(x, L) = L I_f(x, 1) + (1 - L) I_f(x, 0) is linear in L
                t.electricL = LogTable(TABLE_X_MIN, TABLE_X_MAX, TABLE_STEP, [](double x) {
                    return ElectricIntegral(x, 1.0) - ElectricIntegral(x, 0.0);
                });
                t.electric0 = LogTable(TABLE_X_MIN, TABLE_X_MAX, TABLE_STEP, [](double x) {
                    return ElectricIntegral(x, 0.0);
                });
                return t;
            }();
            return tables;
        }
    }
    //
    //
    NucleusPotentials::NucleusPotentials(const Nucleus &nucleus) : mNucleus(nucleus) {
        const TTables &t = GetTTables();
        if (nucleus.IsPoint())
            return;
        //r V_U(r), as in Uehling() but with the tabulated kernel
        const double rMaxNucleus = 7.0 / std::sqrt(nucleus.zeta);
        mFiniteUehling = LogTable(TABLE_X_MIN / (2.0 * c), TABLE_X_MAX / (2.0 * c), TABLE_STEP, [&](double r) {
            auto integrand = [&](double rp) {
                return rp * nucleus.Density(rp) *
                       (t.uehlingFinite(2.0 * c * std::abs(r - rp)) - t.uehlingFinite(2.0 * c * (r + rp)));
            };
            const double integral = r < rMaxNucleus
                                        ? FiniteInterval(integrand, 0.0, r) + FiniteInterval(integrand, r, rMaxNucleus)
                                        : FiniteInterval(integrand, 0.0, rMaxNucleus);
            return -2.0 * nucleus.Z / (3.0 * c * c) * integral;
        });
    }
    //
    double NucleusPotentials::Uehling(double r) const {
        if (mNucleus.IsPoint())
            return -2.0 * mNucleus.Z / (3.0 * pi * c * r) * GetTTables().uehling(2.0 * c * r);
        return mFiniteUehling(r) / r;
    }
    //
    double NucleusPotentials::WichmannKroll(double r) const {
        return QED::WichmannKroll(mNucleus, r);
    }
    //
    double NucleusPotentials::FlambaumGingesLocal(double r) const {
        const TTables &t = GetTTables();
        const double Z = mNucleus.Z, x = (Z - 80.0) / c, x2 = x * x;
        const double A = (1.071 - 1.976 * x2 - 2.128 * x2 * x + 0.169 * x2 * x2) * c * r /
                         (c * r + 0.07 * Z * Z / (c * c));
        const double L = 4.0 * std::log(c / Z + 0.5);
        const double X = 2.0 * c * r;
        const double electric = -A / (pi * c) * mNucleus.Potential(r) * (L * t.electricL(X) + t.electric0(X));
        return electric + FlambaumGingesLowFrequency(mNucleus, r);
    }
    //
    double NucleusPotentials::FlambaumGingesMagneticDerivative(double r) const {
        const TTables &t = GetTTables();
        const double X = 2.0 * c * r;
        return (mNucleus.PotentialDerivative(r) * (t.magnetic(X) - 1.0) +
                mNucleus.Potential(r) * 2.0 * c * t.magneticDerivative(X)) / (4.0 * pi * c * c);
    }
    //
    //
}
