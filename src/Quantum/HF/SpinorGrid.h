#pragma once
#include <array>
#include <functional>
#include <memory>
#include <vector>
#include <Eigen/Core>
//
#include "Quantum/Integrals/IntegralsLibCint.h"

//
//
//Evaluates the four component spinors of Dirac-Hartree-Fock in space, for plotting them. The large component
//basis functions are libcint's spinor functions; the small component ones are (1/2c) sigma.p of them, with
//p = -i grad, as in the four component basis of DHF.
namespace SCESS::HF {
    //
    //
    //The scalar field of a spinor that is plotted
    enum class SpinorComponent : int {
        //|psi| = sqrt of the density of the spinor (all four components). Unchanged by mixing the two spinors of a
        //Kramers pair, so it is the same whichever of a degenerate pair the SCF returned.
        Magnitude = 0,
        //Real and imaginary parts of the large component, spin up and down (they depend on the phase of the spinor)
        LargeAlphaReal,
        LargeAlphaImag,
        LargeBetaReal,
        LargeBetaImag,
        //|psi_S|, the magnitude of the small component alone
        SmallMagnitude
    };
    //
    inline constexpr int SPINOR_COMPONENT_COUNT = 6;
    const char *SpinorComponentName(SpinorComponent component);
    //Whether the field can be negative (so the surface has two lobes)
    bool IsSigned(SpinorComponent component);
    //
    //
    class SpinorEvaluator {
    public:
        using Complex = Integrals::LibCint::Complex;

        explicit SpinorEvaluator(std::shared_ptr<const Integrals::LibCint::CintBasis> basis);

        [[nodiscard]] const Integrals::LibCint::CintBasis &Basis() const { return *mBasis; }

        //The basis functions at r: the up and down parts of the large component (spinor) functions and of their
        //sigma.p (without the 1/2c of the small component basis), each with n2c values
        void EvaluateBasis(const Eigen::Vector3d &r, Eigen::VectorXcd &largeAlpha, Eigen::VectorXcd &largeBeta,
                           Eigen::VectorXcd &spAlpha, Eigen::VectorXcd &spBeta) const;

        //The field of the spinor with four component coefficients c (large then small, 2 n2c values). The
        //coefficients are contracted with the basis once, so each point only sums over the Cartesian functions.
        //The function is safe to call from several threads; it keeps the evaluator alive.
        [[nodiscard]] static std::function<float(float, float, float)> Field(
            std::shared_ptr<const SpinorEvaluator> evaluator, const Eigen::VectorXcd &c, SpinorComponent component,
            double speedOfLight);

    private:
        struct Shell {
            int l = 0, offset = 0, size = 0;
            Eigen::Vector3d centre;
            std::vector<double> alpha, coeff;
            //x, y and z powers of each Cartesian function, in libcint's order
            std::vector<std::array<int, 3> > powers;
            //Cartesian to spinor transformation, spin up and down (nCart x size)
            Eigen::MatrixXcd up, down;
            //Squared distance beyond which every primitive is negligible
            double cutoff2 = 0.0;
        };

        //Values and gradients of the Cartesian functions of a shell at r (each nCart long). False when the shell is
        //negligible at r.
        static bool Cartesians(const Shell &shell, const Eigen::Vector3d &r, double *g, double *gx, double *gy,
                               double *gz);

        std::shared_ptr<const Integrals::LibCint::CintBasis> mBasis;
        std::vector<Shell> mShells;
        int mMaxCart = 1;
    };
    //
    //
}
