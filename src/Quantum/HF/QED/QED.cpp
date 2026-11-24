#include <Quantum/Q_PCH.h>
#include <cmath>
#include <map>
#include <mutex>
#include <boost/math/special_functions/spherical_harmonic.hpp>
#include <fmt/format.h>
//
#include "QED.h"
#include "QEDHydrogenic.h"
#include "QEDRadial.h"
#include "Quantum/HF/DHF.h"
#include "Quantum/HF/SpinorGrid.h"
#include "Quantum/Integrals/Grid/Quadrature.h"
#include "Tensor/TensorParallel.h"
#include "Utilities/Profiler.h"

//
//
namespace SCESS::HF {
    //
    //
    using namespace Eigen;
    using namespace QED;
    using Integrals::LibCint::CintBasis;
    using Complex = std::complex<double>;
    //
    //
    const char *QEDName(QEDVacuumPolarisation vp) {
        switch (vp) {
            case QEDVacuumPolarisation::None: return "none";
            case QEDVacuumPolarisation::Uehling: return "Uehling";
            case QEDVacuumPolarisation::UehlingWichmannKroll: return "Uehling + Wichmann-Kroll";
        }
        return "";
    }
    //
    const char *QEDName(QEDSelfEnergy se) {
        switch (se) {
            case QEDSelfEnergy::None: return "none";
            case QEDSelfEnergy::FlambaumGinges: return "Flambaum-Ginges radiative potential";
            case QEDSelfEnergy::ModelOperator: return "Shabaev-Tupitsyn-Yerokhin model operator";
        }
        return "";
    }
    //
    //
    namespace {
        constexpr double c = SPEED_OF_LIGHT;
        //The 194 point Lebedev grid follows the ten smaller ones in the table
        constexpr int LEBEDEV_OFFSET = 720, LEBEDEV_POINTS = 194;
        //The radial grids of every atom (the potentials and the projectors are negligible beyond 30 bohr)
        constexpr double GRID_R_MIN = 1e-8, GRID_R_MAX = 30.0;
        //The STY projectors and the semilocal potential decay faster than exp(-Z r): they are integrated within
        //this many bohr / Z of their nucleus
        constexpr double STY_RANGE = 30.0;
        //The SE terms are fitted for Z >= 10
        constexpr int SE_Z_MIN = 10;
        //Contracted basis sets on atoms from here on make the QED corrections unreliable (prolapse)
        constexpr int CONTRACTED_WARNING_Z = 20;
        //
        struct Angular {
            std::vector<Vector3d> n;
            //Weights including 4 pi
            VectorXd w;
        };
        //
        const Angular &Lebedev() {
            static const Angular grid = [] {
                Angular a;
                a.w.resize(LEBEDEV_POINTS);
                for (int i = 0; i < LEBEDEV_POINTS; i++) {
                    const double *p = Quadrature::LEBEDEV_COEFFICIENTS[LEBEDEV_OFFSET + i];
                    a.n.emplace_back(p[0], p[1], p[2]);
                    a.n.back().normalize();
                    a.w(i) = 4.0 * std::numbers::pi * p[3];
                }
                return a;
            }();
            return grid;
        }
        //
        //The spinor spherical harmonic Omega_{kappa, m} (m = m2/2) at the unit vector n, and the small component
        //angular function -sigma.n Omega_{kappa m} (= Omega_{-kappa m}), with which psi = (P/r Omega_{kappa m},
        //i Q/r (-sigma.n Omega_{kappa m})) satisfies the radial Dirac equations of QEDHydrogenic
        struct SpinorHarmonic {
            Complex up, down, smallUp, smallDown;
        };
        //
        SpinorHarmonic Omega(int kappa, int m2, const Vector3d &n) {
            const int l = KappaL(kappa);
            const double m = 0.5 * m2;
            const double theta = std::acos(std::clamp(n.z(), -1.0, 1.0)), phi = std::atan2(n.y(), n.x());
            auto Y = [&](int ml) {
                if (std::abs(ml) > l)
                    return Complex(0.0);
                return boost::math::spherical_harmonic<double>(l, ml, theta, phi);
            };
            const int mDown = (m2 - 1) / 2, mUp = (m2 + 1) / 2;
            SpinorHarmonic o;
            if (kappa < 0) {
                o.up = std::sqrt((l + m + 0.5) / (2 * l + 1)) * Y(mDown);
                o.down = std::sqrt((l - m + 0.5) / (2 * l + 1)) * Y(mUp);
            } else {
                o.up = -std::sqrt((l - m + 0.5) / (2 * l + 1)) * Y(mDown);
                o.down = std::sqrt((l + m + 0.5) / (2 * l + 1)) * Y(mUp);
            }
            //-sigma.n = -[[nz, nx - i ny], [nx + i ny, -nz]]
            const Complex nMinus(n.x(), -n.y()), nPlus(n.x(), n.y());
            o.smallUp = -(n.z() * o.up + nMinus * o.down);
            o.smallDown = -(nPlus * o.up - n.z() * o.down);
            return o;
        }
        //
        //Becke's fuzzy cell weight of atom a at point p (Becke, J. Chem. Phys. 88, 2547 (1988), three iterations)
        double BeckeWeight(const std::vector<Vector3d> &centres, const MatrixXd &inverseDistance, int a,
                           const Vector3d &p) {
            const int nAtoms = (int) centres.size();
            if (nAtoms == 1)
                return 1.0;
            std::vector<double> distance(nAtoms);
            for (int A = 0; A < nAtoms; A++)
                distance[A] = (p - centres[A]).norm();
            auto s = [](double mu) {
                for (int k = 0; k < 3; k++)
                    mu = 1.5 * mu - 0.5 * mu * mu * mu;
                return 0.5 * (1.0 - mu);
            };
            double total = 0.0, own = 0.0;
            for (int A = 0; A < nAtoms; A++) {
                double P = 1.0;
                for (int B = 0; B < nAtoms && P > 0.0; B++)
                    if (B != A)
                        P *= s((distance[A] - distance[B]) * inverseDistance(A, B));
                total += P;
                if (A == a)
                    own = P;
            }
            return total > 0.0 ? own / total : 0.0;
        }
        //
        //The potentials of each (Z, nuclear exponent) and the model operators, kept between calls (they do not
        //depend on the geometry)
        template<class T>
        std::shared_ptr<const T> Cached(const Nucleus &nucleus) {
            static std::mutex mutex;
            static std::map<std::pair<int, double>, std::shared_ptr<const T> > cache;
            std::lock_guard lock(mutex);
            auto &entry = cache[{nucleus.Z, nucleus.zeta}];
            if (!entry) {
                Nucleus centred = nucleus;
                centred.centre.setZero();
                entry = std::make_shared<const T>(centred);
            }
            return entry;
        }
        //
        //
        //The basis functions on one radial shell (one radius r around one atom, all angular points)
        struct Shell {
            //n2c x nPoints: large component up and down, small component (sigma.p / 2c) up and down
            MatrixXcd La, Lb, Sa, Sb;
            std::vector<Vector3d> points;
            //Quadrature weight of each point (radial x angular, without the Becke weight) and the Becke weight
            VectorXd w, becke;
        };
        //
        void EvaluateShell(const SpinorEvaluator &evaluator, const Vector3d &centre, double r, double wr,
                           const std::vector<Vector3d> &centres, const MatrixXd &inverseDistance, int atom,
                           Shell &shell) {
            const Angular &angular = Lebedev();
            const Index n = evaluator.Basis().n2c;
            shell.La.resize(n, LEBEDEV_POINTS);
            shell.Lb.resize(n, LEBEDEV_POINTS);
            shell.Sa.resize(n, LEBEDEV_POINTS);
            shell.Sb.resize(n, LEBEDEV_POINTS);
            shell.points.resize(LEBEDEV_POINTS);
            shell.w.resize(LEBEDEV_POINTS);
            shell.becke.resize(LEBEDEV_POINTS);
            VectorXcd la, lb, sa, sb;
            for (int g = 0; g < LEBEDEV_POINTS; g++) {
                const Vector3d p = centre + r * angular.n[g];
                shell.points[g] = p;
                shell.w(g) = wr * r * r * angular.w(g);
                shell.becke(g) = BeckeWeight(centres, inverseDistance, atom, p);
                evaluator.EvaluateBasis(p, la, lb, sa, sb);
                shell.La.col(g) = la;
                shell.Lb.col(g) = lb;
                shell.Sa.col(g) = sa / (2.0 * c);
                shell.Sb.col(g) = sb / (2.0 * c);
            }
        }
        //
        //M += <chi|V|chi> over the shell for a local potential with weighted values wV at the points (LL and SS)
        void AddLocal(const Shell &shell, const VectorXd &wV, MatrixXcd &M) {
            const Index n = shell.La.rows();
            const MatrixXcd La = shell.La * wV.asDiagonal(), Lb = shell.Lb * wV.asDiagonal();
            const MatrixXcd Sa = shell.Sa * wV.asDiagonal(), Sb = shell.Sb * wV.asDiagonal();
            M.topLeftCorner(n, n).noalias() += shell.La.conjugate() * La.transpose();
            M.topLeftCorner(n, n).noalias() += shell.Lb.conjugate() * Lb.transpose();
            M.bottomRightCorner(n, n).noalias() += shell.Sa.conjugate() * Sa.transpose();
            M.bottomRightCorner(n, n).noalias() += shell.Sb.conjugate() * Sb.transpose();
        }
        //
        //The LS block of i gamma.grad G = [[0, i sigma.E], [-i sigma.E, 0]] with E = grad G at the points (already
        //weighted); the SL block is added as its adjoint at the end
        void AddMagnetic(const Shell &shell, const std::vector<Vector3d> &wE, MatrixXcd &LS) {
            const Index nPoints = (Index) wE.size();
            MatrixXcd Xa(shell.Sa.rows(), nPoints), Xb(shell.Sa.rows(), nPoints);
            const Complex i(0.0, 1.0);
            for (Index g = 0; g < nPoints; g++) {
                const Vector3d &E = wE[g];
                const Complex eMinus(E.x(), -E.y()), ePlus(E.x(), E.y());
                Xa.col(g) = i * (E.z() * shell.Sa.col(g) + eMinus * shell.Sb.col(g));
                Xb.col(g) = i * (ePlus * shell.Sa.col(g) - E.z() * shell.Sb.col(g));
            }
            LS.noalias() += shell.La.conjugate() * Xa.transpose();
            LS.noalias() += shell.Lb.conjugate() * Xb.transpose();
        }
        //
        //
        //The angular functions of the model operator's symmetries at the Lebedev points, weighted and conjugated:
        //row (m) of each gives c_{mu m} = int dOmega Omega_m^dagger chi_mu as a matrix product with the values
        struct SymmetryAngular {
            int kappa = 0;
            //(2j+1) x nPoints
            MatrixXcd up, down, smallUp, smallDown;
        };
        //
        const std::vector<SymmetryAngular> &STYAngular() {
            static const std::vector<SymmetryAngular> table = [] {
                const Angular &angular = Lebedev();
                std::vector<SymmetryAngular> result;
                for (int kappa: {-1, 1, -2, 2, -3}) {
                    SymmetryAngular s;
                    s.kappa = kappa;
                    const int twoJ = 2 * std::abs(kappa) - 1;
                    s.up.resize(twoJ + 1, LEBEDEV_POINTS);
                    s.down.resize(twoJ + 1, LEBEDEV_POINTS);
                    s.smallUp.resize(twoJ + 1, LEBEDEV_POINTS);
                    s.smallDown.resize(twoJ + 1, LEBEDEV_POINTS);
                    for (int k = 0; k <= twoJ; k++) {
                        const int m2 = -twoJ + 2 * k;
                        for (int g = 0; g < LEBEDEV_POINTS; g++) {
                            const SpinorHarmonic o = Omega(kappa, m2, angular.n[g]);
                            const double w = angular.w(g);
                            s.up(k, g) = w * std::conj(o.up);
                            s.down(k, g) = w * std::conj(o.down);
                            s.smallUp(k, g) = w * std::conj(o.smallUp);
                            s.smallDown(k, g) = w * std::conj(o.smallDown);
                        }
                    }
                    result.push_back(std::move(s));
                }
                return result;
            }();
            return table;
        }
        //
        //The number of columns of the projector matrix O of one model operator: one per projector and m
        Index ProjectorColumns(const STYModel &model) {
            Index count = 0;
            for (const STYModel::Symmetry &s: model.Symmetries())
                count += (Index) s.states.size() * (2 * std::abs(s.kappa));
            return count;
        }
        //
        //Adds one radial shell of the model operator of an atom: the semilocal part to SE, and <chi|phi_{i m}> to O
        void AddModelOperator(const Shell &shell, const STYModel &model, double r, double wr, MatrixXcd &SE,
                              MatrixXcd &O) {
            const Index n = shell.La.rows();
            const auto &angular = STYAngular();
            Index column = 0;
            for (size_t k = 0; k < model.Symmetries().size(); k++) {
                const STYModel::Symmetry &s = model.Symmetries()[k];
                const SymmetryAngular &a = angular[k];
                //n2c x (2j+1): c_{mu m}(r) of the large and small components
                const MatrixXcd cL = shell.La * a.up.transpose() + shell.Lb * a.down.transpose();
                const MatrixXcd cS = shell.Sa * a.smallUp.transpose() + shell.Sb * a.smallDown.transpose();
                const Index nm = cL.cols();

                const double local = wr * r * r * s.A * std::exp(-c * r);
                SE.topLeftCorner(n, n).noalias() += local * cL.conjugate() * cL.transpose();
                SE.bottomRightCorner(n, n).noalias() += local * cS.conjugate() * cS.transpose();

                for (size_t i = 0; i < s.states.size(); i++) {
                    const double f = wr * r * r * model.Projector(s, i, r);
                    if (s.large[i])
                        O.block(0, column, n, nm) += f * cL.conjugate();
                    else
                        O.block(n, column, n, nm) += Complex(0.0, f) * cS.conjugate();
                    column += nm;
                }
            }
        }
        //
        //The blocks of B for the columns of O (B_ik for each m of a symmetry)
        MatrixXcd ProjectorCoupling(const STYModel &model) {
            const Index nCols = ProjectorColumns(model);
            MatrixXcd B = MatrixXcd::Zero(nCols, nCols);
            Index offset = 0;
            for (const STYModel::Symmetry &s: model.Symmetries()) {
                const Index nm = 2 * std::abs(s.kappa), ns = (Index) s.states.size();
                for (Index i = 0; i < ns; i++)
                    for (Index k = 0; k < ns; k++)
                        for (Index m = 0; m < nm; m++)
                            B(offset + i * nm + m, offset + k * nm + m) = s.B(i, k);
                offset += ns * nm;
            }
            return B;
        }
        //
        //
        struct Nuclei {
            std::vector<Nucleus> nuclei;
            std::vector<Vector3d> centres;
            MatrixXd inverseDistance;
        };
        //
        Nuclei GetNuclei(const CintBasis &basis) {
            Nuclei result;
            for (int a = 0; a < basis.nAtoms; a++) {
                Nucleus nucleus;
                nucleus.Z = basis.AtomCharge(a);
                nucleus.centre = basis.AtomCentre(a);
                nucleus.zeta = basis.AtomNuclearExponent(a);
                result.nuclei.push_back(nucleus);
                result.centres.push_back(nucleus.centre);
            }
            const int nAtoms = basis.nAtoms;
            result.inverseDistance = MatrixXd::Zero(nAtoms, nAtoms);
            for (int A = 0; A < nAtoms; A++)
                for (int B = 0; B < nAtoms; B++)
                    if (A != B)
                        result.inverseDistance(A, B) = 1.0 / (result.centres[A] - result.centres[B]).norm();
            return result;
        }
        //
        MatrixXcd Hermitian(const MatrixXcd &M, const char *name) {
            const double asymmetry = (M - M.adjoint()).cwiseAbs().maxCoeff();
            if (asymmetry > 1e-8 * std::max(1.0, M.cwiseAbs().maxCoeff()))
                throw std::logic_error(fmt::format("The {} matrix is not Hermitian ({:.3e})", name, asymmetry));
            return (M + M.adjoint()) * 0.5;
        }
    }
    //
    //
    QEDOperator BuildQEDOperator(std::shared_ptr<const CintBasis> basis, const QEDOptions &options,
                                 std::stringstream *console) {
        SCESS_PROFILE_SCOPE("DHF/QED operator");
        const Index n2c = basis->n2c, n4c = 2 * n2c;
        const Nuclei nuclei = GetNuclei(*basis);
        const int nAtoms = basis->nAtoms;
        const bool vp = options.vacuumPolarisation != QEDVacuumPolarisation::None;
        const bool wk = options.vacuumPolarisation == QEDVacuumPolarisation::UehlingWichmannKroll;
        const bool fg = options.selfEnergy == QEDSelfEnergy::FlambaumGinges;
        const bool sty = options.selfEnergy == QEDSelfEnergy::ModelOperator;

        //Which nuclei the SE terms apply to
        std::vector<std::shared_ptr<const NucleusPotentials> > potentials(nAtoms);
        std::vector<std::shared_ptr<const STYModel> > models(nAtoms);
        std::vector<bool> hasSE(nAtoms, false);
        std::vector<int> skipped;
        for (int a = 0; a < nAtoms; a++) {
            const Nucleus &nucleus = nuclei.nuclei[a];
            if (nucleus.Z < 1)
                continue;
            potentials[a] = Cached<NucleusPotentials>(nucleus);
            if (options.selfEnergy == QEDSelfEnergy::None)
                continue;
            if (nucleus.Z < SE_Z_MIN || (sty && nucleus.Z > STY_Z_MAX)) {
                skipped.push_back(a);
                continue;
            }
            hasSE[a] = true;
            if (sty)
                models[a] = Cached<STYModel>(nucleus);
        }
        if (console) {
            *console << fmt::format("QED: vacuum polarisation {}, self-energy {}\n",
                                    QEDName(options.vacuumPolarisation), QEDName(options.selfEnergy));
            if (!skipped.empty())
                *console << fmt::format("QED: no self-energy for {} atom(s) with Z < {}{} (negligible)\n",
                                        skipped.size(), SE_Z_MIN, sty ? " or Z > 120" : "");
            //The QED potentials sample the core spinors within ~1/Z bohr of the nucleus, which a contracted basis
            //set describes badly in four component DHF (its small component is contracted too: variational prolapse)
            bool contracted = false;
            for (int shell = 0; shell < basis->nShells; shell++)
                if (basis->NumPrimitives(shell) > 1 && nuclei.nuclei[basis->ShellAtom(shell)].Z >= CONTRACTED_WARNING_Z)
                    contracted = true;
            if (contracted)
                *console << fmt::format("QED: warning: the basis set is contracted on atoms with Z >= {}. The QED "
                                        "corrections come from the core spinors close to the nucleus, which a "
                                        "contracted basis set describes poorly in four component DHF (variational "
                                        "prolapse); use an uncontracted basis set for quantitative QED energies.\n",
                                        CONTRACTED_WARNING_Z);
        }

        const RadialGrid radial = LogRadialGrid(options.radialPoints, GRID_R_MIN, GRID_R_MAX);
        const int nRadial = (int) radial.r.size();
        const SpinorEvaluator evaluator(basis);

        //Per thread accumulators
        struct Accumulator {
            MatrixXcd VP, WK, SE, LS;
            std::vector<MatrixXcd> O;
        };
        const int nThreads = NumComputeThreads();
        std::vector<Accumulator> acc(nThreads);
        for (Accumulator &a: acc) {
            a.VP = a.WK = a.SE = MatrixXcd::Zero(n4c, n4c);
            a.LS = MatrixXcd::Zero(n2c, n2c);
            a.O.resize(nAtoms);
            for (int atom = 0; atom < nAtoms; atom++)
                if (models[atom])
                    a.O[atom] = MatrixXcd::Zero(n4c, ProjectorColumns(*models[atom]));
        }

        ParallelForDynamic((size_t) nAtoms * nRadial, [&](size_t item, int thread) {
            const int atom = (int) (item / nRadial), ri = (int) (item % nRadial);
            if (nuclei.nuclei[atom].Z < 1)
                return;
            const double r = radial.r[ri], wr = radial.w[ri];
            Accumulator &a = acc[thread];
            Shell shell;
            EvaluateShell(evaluator, nuclei.centres[atom], r, wr, nuclei.centres, nuclei.inverseDistance, atom, shell);

            //The local potentials of every nucleus at the points, with the full (Becke) weights
            VectorXd wVP = VectorXd::Zero(LEBEDEV_POINTS), wWK = VectorXd::Zero(LEBEDEV_POINTS);
            VectorXd wSE = VectorXd::Zero(LEBEDEV_POINTS);
            std::vector<Vector3d> wE(LEBEDEV_POINTS, Vector3d::Zero());
            for (int g = 0; g < LEBEDEV_POINTS; g++) {
                const double w = shell.w(g) * shell.becke(g);
                if (w == 0.0)
                    continue;
                for (int A = 0; A < nAtoms; A++) {
                    if (!potentials[A])
                        continue;
                    const Vector3d d = shell.points[g] - nuclei.centres[A];
                    const double rA = d.norm();
                    if (vp)
                        wVP(g) += w * potentials[A]->Uehling(rA);
                    if (wk)
                        wWK(g) += w * potentials[A]->WichmannKroll(rA);
                    if (fg && hasSE[A]) {
                        wSE(g) += w * potentials[A]->FlambaumGingesLocal(rA);
                        wE[g] += (w * potentials[A]->FlambaumGingesMagneticDerivative(rA) / rA) * d;
                    }
                }
            }
            if (vp)
                AddLocal(shell, wVP, a.VP);
            if (wk)
                AddLocal(shell, wWK, a.WK);
            if (fg) {
                AddLocal(shell, wSE, a.SE);
                AddMagnetic(shell, wE, a.LS);
            }
            if (models[atom] && r < STY_RANGE / nuclei.nuclei[atom].Z)
                AddModelOperator(shell, *models[atom], r, wr, a.SE, a.O[atom]);
        });

        QEDOperator result;
        result.VP = result.WK = result.SE = MatrixXcd::Zero(n4c, n4c);
        MatrixXcd LS = MatrixXcd::Zero(n2c, n2c);
        for (const Accumulator &a: acc) {
            result.VP += a.VP;
            result.WK += a.WK;
            result.SE += a.SE;
            LS += a.LS;
        }
        result.SE.topRightCorner(n2c, n2c) += LS;
        result.SE.bottomLeftCorner(n2c, n2c) += LS.adjoint();
        for (int atom = 0; atom < nAtoms; atom++) {
            if (!models[atom])
                continue;
            MatrixXcd O = MatrixXcd::Zero(n4c, ProjectorColumns(*models[atom]));
            for (const Accumulator &a: acc)
                O += a.O[atom];
            result.SE.noalias() += O * ProjectorCoupling(*models[atom]) * O.adjoint();
        }
        result.VP += result.WK;
        result.VP = Hermitian(result.VP, "vacuum polarisation");
        result.WK = Hermitian(result.WK, "Wichmann-Kroll");
        result.SE = Hermitian(result.SE, "self-energy");
        return result;
    }
    //
    //
    MatrixXcd GridNuclearAttraction(std::shared_ptr<const CintBasis> basis, int radialPoints) {
        const Index n2c = basis->n2c, n4c = 2 * n2c;
        const Nuclei nuclei = GetNuclei(*basis);
        const int nAtoms = basis->nAtoms;
        const RadialGrid radial = LogRadialGrid(radialPoints, GRID_R_MIN, GRID_R_MAX);
        const int nRadial = (int) radial.r.size();
        const SpinorEvaluator evaluator(basis);
        std::vector<MatrixXcd> acc(NumComputeThreads(), MatrixXcd::Zero(n4c, n4c));
        ParallelForDynamic((size_t) nAtoms * nRadial, [&](size_t item, int thread) {
            const int atom = (int) (item / nRadial), ri = (int) (item % nRadial);
            Shell shell;
            EvaluateShell(evaluator, nuclei.centres[atom], radial.r[ri], radial.w[ri], nuclei.centres,
                          nuclei.inverseDistance, atom, shell);
            VectorXd wV = VectorXd::Zero(LEBEDEV_POINTS);
            for (int g = 0; g < LEBEDEV_POINTS; g++)
                for (int A = 0; A < nAtoms; A++)
                    wV(g) += shell.w(g) * shell.becke(g) *
                            nuclei.nuclei[A].Potential((shell.points[g] - nuclei.centres[A]).norm());
            AddLocal(shell, wV, acc[thread]);
        });
        MatrixXcd M = MatrixXcd::Zero(n4c, n4c);
        for (const MatrixXcd &a: acc)
            M += a;
        return Hermitian(M, "grid nuclear attraction");
    }
    //
    //
}
