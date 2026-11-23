#include<Quantum/Q_PCH.h>
//
#include "SpinorGrid.h"

//
//
namespace SCESS::HF {
    //
    //
    using namespace Eigen;
    using namespace Integrals::LibCint;
    //
    //
    namespace {
        //exp(-x) below this is negligible
        constexpr double EXPONENT_CUTOFF = 50.0;
        //Most Cartesian functions of a shell (l = 6)
        constexpr int MAX_CART = 28;

        double Power(double x, int n) {
            double result = 1.0;
            for (int i = 0; i < n; i++)
                result *= x;
            return result;
        }
    }
    //
    //
    const char *SpinorComponentName(SpinorComponent component) {
        switch (component) {
            case SpinorComponent::Magnitude: return "|psi| (all four components)";
            case SpinorComponent::LargeAlphaReal: return "Re psi(L, spin up)";
            case SpinorComponent::LargeAlphaImag: return "Im psi(L, spin up)";
            case SpinorComponent::LargeBetaReal: return "Re psi(L, spin down)";
            case SpinorComponent::LargeBetaImag: return "Im psi(L, spin down)";
            case SpinorComponent::SmallMagnitude: return "|psi(S)| (small component)";
        }
        return "";
    }

    bool IsSigned(SpinorComponent component) {
        return component != SpinorComponent::Magnitude && component != SpinorComponent::SmallMagnitude;
    }
    //
    //
    SpinorEvaluator::SpinorEvaluator(std::shared_ptr<const CintBasis> basis) : mBasis(std::move(basis)) {
        for (int s = 0; s < mBasis->nShells; s++) {
            Shell shell;
            shell.l = mBasis->AngularMomentum(s);
            shell.offset = mBasis->shellOffsets[s];
            shell.size = mBasis->ShellSize(s);
            shell.centre = mBasis->Centre(s);
            const int nPrim = mBasis->NumPrimitives(s);
            shell.alpha.assign(mBasis->Exponents(s), mBasis->Exponents(s) + nPrim);
            shell.coeff.assign(mBasis->Coefficients(s), mBasis->Coefficients(s) + nPrim);
            //libcint's Cartesian order: x descending, then y descending
            for (int lx = shell.l; lx >= 0; lx--)
                for (int ly = shell.l - lx; ly >= 0; ly--)
                    shell.powers.push_back({lx, ly, shell.l - lx - ly});
            if ((int) shell.powers.size() > MAX_CART)
                throw std::invalid_argument("Spinor plots support shells up to l = 6");
            CartesianToSpinor(shell.l, shell.up, shell.down);
            shell.cutoff2 = EXPONENT_CUTOFF / *std::min_element(shell.alpha.begin(), shell.alpha.end());
            mMaxCart = std::max(mMaxCart, (int) shell.powers.size());
            mShells.push_back(std::move(shell));
        }
    }
    //
    bool SpinorEvaluator::Cartesians(const Shell &shell, const Vector3d &r, double *g, double *gx, double *gy,
                                     double *gz) {
        const Vector3d d = r - shell.centre;
        const double r2 = d.squaredNorm();
        if (r2 > shell.cutoff2)
            return false;

        const size_t nCart = shell.powers.size();
        std::fill(g, g + nCart, 0.0);
        std::fill(gx, gx + nCart, 0.0);
        std::fill(gy, gy + nCart, 0.0);
        std::fill(gz, gz + nCart, 0.0);
        for (size_t p = 0; p < shell.alpha.size(); p++) {
            const double a = shell.alpha[p];
            if (a * r2 > EXPONENT_CUTOFF)
                continue;
            const double e = shell.coeff[p] * std::exp(-a * r2);
            for (size_t c = 0; c < nCart; c++) {
                const auto [i, j, k] = shell.powers[c];
                const double xi = Power(d.x(), i), yj = Power(d.y(), j), zk = Power(d.z(), k);
                //d/dx x^i e^{-a r^2} = (i x^{i-1} - 2a x^{i+1}) e^{-a r^2}
                const double dx = (i > 0 ? i * Power(d.x(), i - 1) : 0.0) - 2.0 * a * xi * d.x();
                const double dy = (j > 0 ? j * Power(d.y(), j - 1) : 0.0) - 2.0 * a * yj * d.y();
                const double dz = (k > 0 ? k * Power(d.z(), k - 1) : 0.0) - 2.0 * a * zk * d.z();
                g[c] += e * xi * yj * zk;
                gx[c] += e * dx * yj * zk;
                gy[c] += e * xi * dy * zk;
                gz[c] += e * xi * yj * dz;
            }
        }
        return true;
    }
    //
    void SpinorEvaluator::EvaluateBasis(const Vector3d &r, VectorXcd &largeAlpha, VectorXcd &largeBeta,
                                        VectorXcd &spAlpha, VectorXcd &spBeta) const {
        const Index n = mBasis->n2c;
        largeAlpha = largeBeta = spAlpha = spBeta = VectorXcd::Zero(n);
        const Complex i(0.0, 1.0);
        double g[MAX_CART], gx[MAX_CART], gy[MAX_CART], gz[MAX_CART];

        for (const Shell &shell: mShells) {
            if (!Cartesians(shell, r, g, gx, gy, gz))
                continue;
            const Index nCart = (Index) shell.powers.size();
            const Map<const VectorXd> G(g, nCart), Gx(gx, nCart), Gy(gy, nCart), Gz(gz, nCart);
            const auto upT = shell.up.transpose();
            const auto downT = shell.down.transpose();

            largeAlpha.segment(shell.offset, shell.size) = upT * G.cast<Complex>();
            largeBeta.segment(shell.offset, shell.size) = downT * G.cast<Complex>();
            //sigma.p = -i sigma.grad acting on the two component function (up, down)
            const VectorXcd ax = upT * Gx.cast<Complex>(), ay = upT * Gy.cast<Complex>(),
                    az = upT * Gz.cast<Complex>();
            const VectorXcd bx = downT * Gx.cast<Complex>(), by = downT * Gy.cast<Complex>(),
                    bz = downT * Gz.cast<Complex>();
            spAlpha.segment(shell.offset, shell.size) = -i * (az + bx - i * by);
            spBeta.segment(shell.offset, shell.size) = -i * (ax + i * ay - bz);
        }
    }
    //
    std::function<float(float, float, float)> SpinorEvaluator::Field(
        std::shared_ptr<const SpinorEvaluator> evaluator, const VectorXcd &c, SpinorComponent component,
        double speedOfLight) {
        const Index n2c = evaluator->mBasis->n2c;
        if (c.size() != 2 * n2c)
            throw std::invalid_argument("The spinor coefficients do not match the basis");

        //Per shell, the coefficients of the Cartesian functions in each part of the spinor:
        //psi_L,up = sum_c largeUp_c g_c and so on
        struct Contracted {
            VectorXcd largeUp, largeDown, smallUp, smallDown;
        };
        std::vector<Contracted> contracted;
        for (const Shell &shell: evaluator->mShells) {
            const VectorXcd cL = c.segment(shell.offset, shell.size);
            const VectorXcd cS = c.segment(n2c + shell.offset, shell.size);
            contracted.push_back({shell.up * cL, shell.down * cL, shell.up * cS, shell.down * cS});
        }

        const double smallScale = 0.5 / speedOfLight;
        return [evaluator = std::move(evaluator), contracted = std::move(contracted), component, smallScale](
            float x, float y, float z) -> float {
            const Vector3d r(x, y, z);
            const Complex i(0.0, 1.0);
            double g[MAX_CART], gx[MAX_CART], gy[MAX_CART], gz[MAX_CART];
            Complex lUp = 0.0, lDown = 0.0;
            //Gradients of the small component's up and down scalar functions
            Complex sUp[3] = {}, sDown[3] = {};
            const bool needSmall = component == SpinorComponent::Magnitude ||
                                   component == SpinorComponent::SmallMagnitude;

            for (size_t s = 0; s < evaluator->mShells.size(); s++) {
                const Shell &shell = evaluator->mShells[s];
                if (!Cartesians(shell, r, g, gx, gy, gz))
                    continue;
                const Contracted &k = contracted[s];
                for (Index cart = 0; cart < (Index) shell.powers.size(); cart++) {
                    lUp += k.largeUp(cart) * g[cart];
                    lDown += k.largeDown(cart) * g[cart];
                    if (needSmall) {
                        sUp[0] += k.smallUp(cart) * gx[cart];
                        sUp[1] += k.smallUp(cart) * gy[cart];
                        sUp[2] += k.smallUp(cart) * gz[cart];
                        sDown[0] += k.smallDown(cart) * gx[cart];
                        sDown[1] += k.smallDown(cart) * gy[cart];
                        sDown[2] += k.smallDown(cart) * gz[cart];
                    }
                }
            }

            switch (component) {
                case SpinorComponent::LargeAlphaReal: return (float) lUp.real();
                case SpinorComponent::LargeAlphaImag: return (float) lUp.imag();
                case SpinorComponent::LargeBetaReal: return (float) lDown.real();
                case SpinorComponent::LargeBetaImag: return (float) lDown.imag();
                default: break;
            }
            //The small component is (1/2c) sigma.p of the up/down functions, sigma.p = -i sigma.grad
            const Complex psiSUp = -i * smallScale * (sUp[2] + sDown[0] - i * sDown[1]);
            const Complex psiSDown = -i * smallScale * (sUp[0] + i * sUp[1] - sDown[2]);
            const double small2 = std::norm(psiSUp) + std::norm(psiSDown);
            if (component == SpinorComponent::SmallMagnitude)
                return (float) std::sqrt(small2);
            return (float) std::sqrt(std::norm(lUp) + std::norm(lDown) + small2);
        };
    }
    //
    //
}
