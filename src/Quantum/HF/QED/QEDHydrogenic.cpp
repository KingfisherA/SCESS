#include <Quantum/Q_PCH.h>
#include <cmath>
#include <stdexcept>
#include <fmt/format.h>
//
#include "QEDHydrogenic.h"
#include "Quantum/HF/DHF.h"

//
//
namespace SCESS::HF::QED {
    //
    //
    using namespace Eigen;
    //
    namespace {
        constexpr double c = SPEED_OF_LIGHT;
        //
        //The radial quadrature of the hydrogenic states: Gauss-Legendre in ln r, from well inside the tightest
        //basis function to well outside the most diffuse one
        //(the most diffuse exponent is 1e-5 Z^2, so exp(-zeta r^2) is negligible beyond about 3500/Z)
        RadialGrid HydrogenicGrid(const Nucleus &nucleus) {
            return LogRadialGrid(1500, 1e-10 / nucleus.Z, 3500.0 / nucleus.Z);
        }
        //
        std::vector<double> EvenTemperedExponents(const Nucleus &nucleus) {
            const double Z = nucleus.Z;
            //The most diffuse functions describe n = 5 (<r> ~ 37/Z); the tightest the cusp of a point nucleus, or
            //the interior of a Gaussian one
            const double zetaMin = 1e-5 * Z * Z;
            const double zetaMax = nucleus.IsPoint() ? 1e10 * Z * Z : 1e3 * nucleus.zeta;
            const double beta = 1.6;
            std::vector<double> exponents;
            for (double zeta = zetaMin; zeta < zetaMax * beta; zeta *= beta)
                exponents.push_back(zeta);
            return exponents;
        }
        //
        //X with X^T S X = 1, dropping the near linear dependencies of the even-tempered set
        MatrixXd Orthogonaliser(const MatrixXd &S) {
            SelfAdjointEigenSolver<MatrixXd> eig(S);
            const double threshold = 1e-12 * eig.eigenvalues().maxCoeff();
            std::vector<Index> kept;
            for (Index i = 0; i < S.rows(); i++)
                if (eig.eigenvalues()(i) > threshold)
                    kept.push_back(i);
            MatrixXd X(S.rows(), (Index) kept.size());
            for (size_t k = 0; k < kept.size(); k++)
                X.col((Index) k) = eig.eigenvectors().col(kept[k]) / std::sqrt(eig.eigenvalues()(kept[k]));
            return X;
        }
        //
        STYSymmetry TableOf(int kappa) {
            switch (kappa) {
                case -1: return STYSymmetry::S;
                case 1: return STYSymmetry::P1;
                case -2: return STYSymmetry::P3;
                case 2: return STYSymmetry::D3;
                case -3: return STYSymmetry::D5;
                default: throw std::logic_error("No model SE tables for this kappa");
            }
        }
    }
    //
    //
    double DiracCoulombEnergy(int Z, int n, int kappa) {
        const double aZ = Z / c;
        const double gamma = std::sqrt(kappa * kappa - aZ * aZ);
        const double nr = n - std::abs(kappa);
        return c * c / std::sqrt(1.0 + aZ * aZ / ((nr + gamma) * (nr + gamma))) - c * c;
    }
    //
    double SelfEnergyUnit(int Z, int n, int nPrime) {
        const double Z2 = (double) Z * Z;
        return Z2 * Z2 / (std::numbers::pi * c * c * c * std::pow((double) n * nPrime, 1.5));
    }
    //
    //
    double HydrogenicState::P(double r) const {
        const int l = KappaL(kappa);
        const double rl1 = std::pow(r, l + 1);
        double value = 0.0;
        for (Index k = 0; k < a.size(); k++)
            value += a(k) * rl1 * std::exp(-(*exponents)[k] * r * r);
        return value;
    }
    //
    double HydrogenicState::Q(double r) const {
        const int l = KappaL(kappa);
        const double rl1 = std::pow(r, l + 1);
        double value = 0.0;
        for (Index k = 0; k < b.size(); k++) {
            const double zeta = (*exponents)[k];
            value += b(k) * ((l + 1 + kappa) / r - 2.0 * zeta * r) * rl1 * std::exp(-zeta * r * r);
        }
        return value / (2.0 * c);
    }
    //
    //
    double RadialIntegral(const Nucleus &nucleus, const std::function<double(double)> &f) {
        thread_local int cachedZ = -1;
        thread_local RadialGrid grid;
        if (cachedZ != nucleus.Z) {
            grid = HydrogenicGrid(nucleus);
            cachedZ = nucleus.Z;
        }
        double sum = 0.0;
        for (size_t i = 0; i < grid.r.size(); i++)
            sum += grid.w[i] * f(grid.r[i]);
        return sum;
    }
    //
    //
    std::vector<HydrogenicState> SolveHydrogenic(const Nucleus &nucleus, int kappa, int nStates) {
        if (kappa == 0 || nucleus.Z < 1)
            throw std::invalid_argument("SolveHydrogenic needs kappa != 0 and Z >= 1");
        const int l = KappaL(kappa);
        auto exponents = std::make_shared<const std::vector<double> >(EvenTemperedExponents(nucleus));
        const Index N = (Index) exponents->size();

        //The norms of u_k = r^{l+1} exp(-zeta_k r^2) and of v_k = (d/dr + kappa/r) u_k / 2c. The functions vary in
        //size by many orders of magnitude over the exponents, so they are normalised before the linear dependencies
        //are removed. G(n, a) = int_0^inf r^n e^{-a r^2} dr.
        auto G = [](int n, double a) { return std::tgamma((n + 1) * 0.5) / (2.0 * std::pow(a, (n + 1) * 0.5)); };
        const double A = l + 1 + kappa;
        VectorXd normU(N), normV(N);
        for (Index k = 0; k < N; k++) {
            const double zeta = (*exponents)[k], a2 = 2.0 * zeta;
            normU(k) = std::sqrt(G(2 * l + 2, a2));
            double vv = -4.0 * A * zeta * G(2 * l + 2, a2) + 4.0 * zeta * zeta * G(2 * l + 4, a2);
            if (A != 0.0)
                vv += A * A * G(2 * l, a2);
            normV(k) = std::sqrt(vv) / (2.0 * c);
        }

        //S_LL = <u|u>, S_SS = <v|v>, <u|V|u>, <v|V|v> of the normalised functions
        MatrixXd S_LL = MatrixXd::Zero(N, N), S_SS = MatrixXd::Zero(N, N);
        MatrixXd V_LL = MatrixXd::Zero(N, N), V_SS = MatrixXd::Zero(N, N);
        const RadialGrid grid = HydrogenicGrid(nucleus);
        VectorXd u(N), v(N);
        for (size_t p = 0; p < grid.r.size(); p++) {
            const double r = grid.r[p], w = grid.w[p];
            const double rl1 = std::pow(r, l + 1);
            for (Index k = 0; k < N; k++) {
                const double zeta = (*exponents)[k];
                const double raw = rl1 * std::exp(-zeta * r * r);
                u(k) = raw / normU(k);
                v(k) = (A / r - 2.0 * zeta * r) * raw / (2.0 * c * normV(k));
            }
            const double V = nucleus.Potential(r);
            S_LL.noalias() += w * u * u.transpose();
            S_SS.noalias() += w * v * v.transpose();
            V_LL.noalias() += (w * V) * u * u.transpose();
            V_SS.noalias() += (w * V) * v * v.transpose();
        }

        //H = [[V, -c(d/dr - kappa/r)], [c(d/dr + kappa/r), V - 2c^2]]. With kinetic balance the off-diagonal block
        //is c <(d/dr + kappa/r) u_i|v_j> = 2c^2 (normV_i / normU_i) <v_i|v_j> for the normalised functions.
        const MatrixXd X_L = Orthogonaliser(S_LL), X_S = Orthogonaliser(S_SS);
        const Index nL = X_L.cols(), nS = X_S.cols();
        MatrixXd X = MatrixXd::Zero(2 * N, nL + nS);
        X.topLeftCorner(N, nL) = X_L;
        X.bottomRightCorner(N, nS) = X_S;
        const MatrixXd H_LS = 2.0 * c * c * (normV.cwiseQuotient(normU)).asDiagonal() * S_SS;
        MatrixXd H(2 * N, 2 * N);
        H.topLeftCorner(N, N) = V_LL;
        H.topRightCorner(N, N) = H_LS;
        H.bottomLeftCorner(N, N) = H_LS.transpose();
        H.bottomRightCorner(N, N) = V_SS - 2.0 * c * c * S_SS;

        const MatrixXd H_Prime = X.transpose() * H * X;
        SelfAdjointEigenSolver<MatrixXd> eig((H_Prime + H_Prime.transpose()) * 0.5);
        const MatrixXd C = X * eig.eigenvectors();

        std::vector<HydrogenicState> states;
        for (Index i = 0; i < eig.eigenvalues().size() && (int) states.size() < nStates; i++) {
            const double E = eig.eigenvalues()(i);
            //Skip the negative energy continuum (below -2c^2)
            if (E < -c * c)
                continue;
            if (E >= 0.0)
                break;
            HydrogenicState state;
            state.n = l + 1 + (int) states.size();
            state.kappa = kappa;
            state.energy = E;
            //Back to coefficients of the unnormalised functions, which P() and Q() evaluate
            state.a = C.col(i).head(N).cwiseQuotient(normU);
            state.b = C.col(i).tail(N).cwiseQuotient(normV);
            state.exponents = exponents;
            //P > 0 inside the first node (which is beyond about 0.5/Z for every n <= 5). The coefficients of the
            //tightest functions are noise for l > 0, so the sign is taken from P itself rather than from them.
            if (state.P(0.05 / nucleus.Z) < 0.0) {
                state.a = -state.a;
                state.b = -state.b;
            }
            states.push_back(std::move(state));
        }
        if ((int) states.size() < nStates)
            throw std::runtime_error(fmt::format("Found only {} bound hydrogenic states for Z = {}, kappa = {}",
                                                 states.size(), nucleus.Z, kappa));
        return states;
    }
    //
    //
    STYModel::STYModel(const Nucleus &nucleus) : mNucleus(nucleus) {
        if (nucleus.Z < STY_Z_MIN || nucleus.Z > STY_Z_MAX)
            throw std::out_of_range(fmt::format("The model QED operator is defined for {} <= Z <= {}", STY_Z_MIN,
                                                STY_Z_MAX));
        const bool extended = !nucleus.IsPoint();
        const double Z = nucleus.Z;
        //kappa and the number of projector states: ns with n <= 3, np and nd with n <= 4
        const std::pair<int, int> symmetries[] = {{-1, 3}, {1, 3}, {-2, 3}, {2, 2}, {-3, 2}};
        for (const auto &[kappa, count]: symmetries) {
            Symmetry s;
            s.kappa = kappa;
            s.l = KappaL(kappa);
            s.table = TableOf(kappa);
            s.states = SolveHydrogenic(nucleus, kappa, count);
            const Index n = count;
            const double l1 = 1.0 + s.l;
            auto rho = [Z, l1](double r) { return std::exp(-2.0 * Z * r / l1); };
            for (const HydrogenicState &state: s.states)
                s.large.push_back((state.n - s.l) % 2 == 1);

            //M_ij = <psi_i|phi_j>, the local part <psi_i|exp(-c r)|psi_k>, and the exact matrix elements
            MatrixXd M(n, n), local(n, n), exact(n, n);
            for (Index i = 0; i < n; i++)
                for (Index j = 0; j < n; j++) {
                    const HydrogenicState &a = s.states[i], &b = s.states[j];
                    const bool large = s.large[j];
                    M(i, j) = RadialIntegral(nucleus, [&](double r) {
                        return rho(r) * (large ? a.P(r) * b.P(r) : a.Q(r) * b.Q(r));
                    });
                    local(i, j) = RadialIntegral(nucleus, [&](double r) {
                        return std::exp(-c * r) * (a.P(r) * b.P(r) + a.Q(r) * b.Q(r));
                    });
                    exact(i, j) = SelfEnergyUnit(nucleus.Z, a.n, b.n) *
                                  STYSelfEnergyF(s.table, a.n, b.n, Z, extended);
                }
            local = (local + local.transpose()).eval() * 0.5;
            //A_kappa reproduces the SE of the lowest state
            s.A = exact(0, 0) / local(0, 0);
            //M B M^T = exact - A local
            const MatrixXd Minv = M.inverse();
            s.B = Minv * (exact - s.A * local) * Minv.transpose();
            s.B = (s.B + s.B.transpose()).eval() * 0.5;
            mSymmetries.push_back(std::move(s));
        }
    }
    //
    double STYModel::Projector(const Symmetry &symmetry, size_t i, double r) const {
        const HydrogenicState &state = symmetry.states[i];
        const double rho = std::exp(-2.0 * mNucleus.Z * r / (1.0 + symmetry.l));
        return rho * (symmetry.large[i] ? state.P(r) : state.Q(r)) / r;
    }
    //
    double STYModel::ExactMatrixElement(const Symmetry &symmetry, int n, int nPrime) const {
        return SelfEnergyUnit(mNucleus.Z, n, nPrime) *
               STYSelfEnergyF(symmetry.table, n, nPrime, mNucleus.Z, !mNucleus.IsPoint());
    }
    //
    double STYModel::Expectation(const HydrogenicState &state, double *local) const {
        for (const Symmetry &s: mSymmetries) {
            if (s.kappa != state.kappa)
                continue;
            const double loc = s.A * RadialIntegral(mNucleus, [&](double r) {
                const double P = state.P(r), Q = state.Q(r);
                return std::exp(-c * r) * (P * P + Q * Q);
            });
            const Index n = (Index) s.states.size();
            VectorXd m(n);
            for (Index j = 0; j < n; j++) {
                const HydrogenicState &b = s.states[j];
                const bool large = s.large[j];
                m(j) = RadialIntegral(mNucleus, [&](double r) {
                    const double rho = std::exp(-2.0 * mNucleus.Z * r / (1.0 + s.l));
                    return rho * (large ? state.P(r) * b.P(r) : state.Q(r) * b.Q(r));
                });
            }
            if (local)
                *local = loc;
            return loc + m.dot(s.B * m);
        }
        if (local)
            *local = 0.0;
        return 0.0;
    }
    //
    //
}
