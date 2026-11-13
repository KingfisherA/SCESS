#include <Quantum/Q_PCH.h>
//
#include "GDIIS.h"
//
#include <cmath>
#include <deque>
#include <iomanip>
//
#include "Dahlia/Tools/Threading.h"
#include "Utilities/Profiler.h"

//
//
namespace SCESS::Optimise {
    //
    //
    using namespace Eigen;
    //
    //
    namespace {
        //Smallest Hessian eigenvalue used for the quasi-Newton (GDIIS error vector) steps, in hartree / bohr^2, so
        //that a soft or missing mode of the model Hessian cannot give an enormous step
        constexpr double MIN_HESSIAN_EIGENVALUE = 5e-3;
        //A GDIIS step is rejected if it is this many times longer than the RFO step
        constexpr double MAX_GDIIS_STEP_RATIO = 10.0;
        //or if the coefficients are this large in total (the geometries are then nearly linearly dependent)
        constexpr double MAX_GDIIS_COEFFICIENTS = 10.0;
        //
        //The smallest cosine between the GDIIS and RFO steps for a GDIIS step over n geometries (Farkas and Schlegel)
        double MinCosine(size_t n) {
            constexpr double COSINES[] = {1.0, 1.0, 0.97, 0.84, 0.71, 0.67, 0.62, 0.56, 0.49, 0.41};
            return n < std::size(COSINES) ? COSINES[n] : 0.0;
        }
        //
        VectorXd Coordinates(const Molecule &molecule) {
            VectorXd x(3 * (Index) molecule.GetNoAtoms());
            for (size_t a = 0; a < molecule.GetNoAtoms(); a++)
                x.segment<3>(3 * (Index) a) = molecule.GetAtom(a).GetPos();
            return x;
        }
        //
        Molecule WithCoordinates(const Molecule &molecule, const VectorXd &x) {
            Molecule result = molecule;
            for (size_t a = 0; a < result.GetNoAtoms(); a++)
                result.GetAtom(a).SetPos(x.segment<3>(3 * (Index) a));
            return result;
        }
        //
        VectorXd Flatten(const Matrix3Xd &gradient) {
            return Map<const VectorXd>(gradient.data(), gradient.size());
        }
        //
        //An orthonormal basis (3N x m) of the displacements which are not rigid translations or rotations of the
        //geometry: m = 3N - 6, or 3N - 5 for a linear molecule (and 0 for an atom)
        MatrixXd InternalBasis(const VectorXd &x) {
            const Index n = x.size(), nAtoms = n / 3;
            Vector3d centre = Vector3d::Zero();
            for (Index a = 0; a < nAtoms; a++)
                centre += x.segment<3>(3 * a);
            centre /= (double) std::max<Index>(nAtoms, 1);

            MatrixXd rigid = MatrixXd::Zero(n, 6);
            for (Index a = 0; a < nAtoms; a++) {
                const Vector3d r = x.segment<3>(3 * a) - centre;
                for (int k = 0; k < 3; k++) {
                    rigid(3 * a + k, k) = 1.0;
                    rigid.block<3, 1>(3 * a, 3 + k) = Vector3d::Unit(k).cross(r);
                }
            }
            //The projector onto the rigid motions has eigenvalue 1 on them and 0 on the internal displacements; a
            //linear molecule has one rotation fewer, which shows up as a zero singular value
            const JacobiSVD<MatrixXd> svd(rigid, ComputeThinU);
            const VectorXd &sigma = svd.singularValues();
            Index rank = 0;
            for (Index i = 0; i < sigma.size(); i++)
                if (sigma[i] > 1e-6 * std::max(1.0, sigma[0]))
                    rank++;
            const MatrixXd R = svd.matrixU().leftCols(rank);

            const MatrixXd P = MatrixXd::Identity(n, n) - R * R.transpose();
            const SelfAdjointEigenSolver<MatrixXd> eigen(P);
            //Eigenvalues are in increasing order, the internal displacements (eigenvalue 1) last
            return eigen.eigenvectors().rightCols(n - rank);
        }
        //
        //Rows of the periodic table for Lindh's parameters: H-He, Li-Ne, then everything heavier
        int LindhRow(int charge) {
            return charge <= 2 ? 0 : charge <= 10 ? 1 : 2;
        }
        //
        void AddOuter(MatrixXd &H, double k, const std::vector<std::pair<Index, Vector3d> > &derivatives) {
            for (const auto &[a, da]: derivatives)
                for (const auto &[b, db]: derivatives)
                    H.block<3, 3>(3 * a, 3 * b) += k * da * db.transpose();
        }
        //
        //The trust radius update from the ratio of the actual to the predicted energy change
        double UpdateTrustRadius(const Settings &settings, double trust, double stepLength, double actual,
                                 double predicted) {
            //Changes this small are dominated by noise in the energies
            if (std::abs(actual) < 1e-8)
                return trust;
            if (predicted >= 0.0)
                return actual > 0.0 ? std::max(settings.minTrustRadius, 0.5 * stepLength) : trust;
            const double ratio = actual / predicted;
            if (ratio < 0.25)
                return std::max(settings.minTrustRadius, 0.5 * std::min(trust, stepLength));
            if (ratio > 0.75 && stepLength > 0.8 * trust)
                return std::min(settings.maxTrustRadius, 2.0 * trust);
            return trust;
        }
        //
        struct Geometry {
            VectorXd x, g;
            double energy = 0.0;
        };
    }
    //
    //
    const char *ConvergenceName(Convergence convergence) {
        switch (convergence) {
            case Convergence::Loose: return "Loose";
            default:
            case Convergence::Normal: return "Normal";
            case Convergence::Tight: return "Tight";
            case Convergence::VeryTight: return "Very tight";
        }
    }
    //
    Criteria GetCriteria(Convergence convergence) {
        switch (convergence) {
            case Convergence::Loose: return {2.5e-3, 1.7e-3, 1.0e-2, 6.7e-3};
            default:
            case Convergence::Normal: return {4.5e-4, 3.0e-4, 1.8e-3, 1.2e-3};
            case Convergence::Tight: return {1.5e-5, 1.0e-5, 6.0e-5, 4.0e-5};
            case Convergence::VeryTight: return {2.0e-6, 1.0e-6, 6.0e-6, 4.0e-6};
        }
    }
    //
    MatrixXd ModelHessian(const Molecule &molecule) {
        //Lindh's parameters: alpha (bohr^-2) and the reference distances (bohr) by pair of rows, and the force
        //constants of the stretches, bends and torsions
        constexpr double ALPHA[3][3] = {{1.0000, 0.3949, 0.3949}, {0.3949, 0.2800, 0.2800}, {0.3949, 0.2800, 0.2800}};
        constexpr double R_REF[3][3] = {{1.35, 2.10, 2.53}, {2.10, 2.87, 3.40}, {2.53, 3.40, 3.40}};
        constexpr double K_STRETCH = 0.45, K_BEND = 0.15, K_TORSION = 0.005;
        //Contributions below this are left out
        constexpr double NEGLIGIBLE = 1e-8;

        const auto n = (Index) molecule.GetNoAtoms();
        MatrixXd H = MatrixXd::Zero(3 * n, 3 * n);
        auto Pos = [&](Index a) -> const Vector3d & { return molecule.GetAtom((size_t) a).GetPos(); };

        MatrixXd rho = MatrixXd::Zero(n, n);
        for (Index a = 0; a < n; a++)
            for (Index b = 0; b < n; b++) {
                if (a == b)
                    continue;
                const int ra = LindhRow(molecule.GetAtom((size_t) a).GetCharge());
                const int rb = LindhRow(molecule.GetAtom((size_t) b).GetCharge());
                rho(a, b) = std::exp(ALPHA[ra][rb] * (R_REF[ra][rb] * R_REF[ra][rb] - (Pos(a) - Pos(b)).squaredNorm()));
            }

        //Stretches: dr/dR_a = (R_a - R_b) / r
        for (Index a = 0; a < n; a++)
            for (Index b = a + 1; b < n; b++) {
                const double k = K_STRETCH * rho(a, b);
                const Vector3d u = Pos(a) - Pos(b);
                if (k < NEGLIGIBLE || u.norm() < 1e-8)
                    continue;
                const Vector3d d = u.normalized();
                AddOuter(H, k, {{a, d}, {b, -d}});
            }

        //Bends a-j-b about the central atom j
        for (Index j = 0; j < n; j++)
            for (Index a = 0; a < n; a++)
                for (Index b = a + 1; b < n; b++) {
                    if (a == j || b == j)
                        continue;
                    const double k = K_BEND * rho(a, j) * rho(j, b);
                    if (k < NEGLIGIBLE)
                        continue;
                    const Vector3d u = Pos(a) - Pos(j), v = Pos(b) - Pos(j);
                    const double lu = u.norm(), lv = v.norm();
                    const Vector3d uh = u / lu, vh = v / lv;
                    const double cosine = std::clamp(uh.dot(vh), -1.0, 1.0);
                    const double sine = std::sqrt(1.0 - cosine * cosine);
                    //The bend of a (nearly) linear angle is ill-defined
                    if (sine < 1e-3)
                        continue;
                    const Vector3d da = (cosine * uh - vh) / (lu * sine);
                    const Vector3d db = (cosine * vh - uh) / (lv * sine);
                    AddOuter(H, k, {{a, da}, {b, db}, {j, -(da + db)}});
                }

        //Torsions a-b-c-d about the bond b-c (Blondel and Karplus' derivatives)
        for (Index b = 0; b < n; b++)
            for (Index c = 0; c < n; c++) {
                if (b == c)
                    continue;
                for (Index a = 0; a < n; a++) {
                    if (a == b || a == c)
                        continue;
                    for (Index d = 0; d < n; d++) {
                        //Each torsion once: a-b-c-d and d-c-b-a are the same
                        if (d == a || d == b || d == c || b > c)
                            continue;
                        const double k = K_TORSION * rho(a, b) * rho(b, c) * rho(c, d);
                        if (k < NEGLIGIBLE)
                            continue;
                        const Vector3d F = Pos(a) - Pos(b), G = Pos(b) - Pos(c), Hv = Pos(d) - Pos(c);
                        const Vector3d A = F.cross(G), B = Hv.cross(G);
                        const double A2 = A.squaredNorm(), B2 = B.squaredNorm(), lg = G.norm();
                        //Undefined when either three atoms are (nearly) collinear
                        if (A2 < 1e-6 * F.squaredNorm() * G.squaredNorm() ||
                            B2 < 1e-6 * Hv.squaredNorm() * G.squaredNorm())
                            continue;
                        const Vector3d dA = -lg / A2 * A;
                        const Vector3d dD = lg / B2 * B;
                        const Vector3d dB = lg / A2 * A + F.dot(G) / (A2 * lg) * A - Hv.dot(G) / (B2 * lg) * B;
                        const Vector3d dC = Hv.dot(G) / (B2 * lg) * B - F.dot(G) / (A2 * lg) * A - lg / B2 * B;
                        AddOuter(H, k, {{a, dA}, {b, dB}, {c, dC}, {d, dD}});
                    }
                }
            }

        return 0.5 * (H + H.transpose());
    }
    //
    void WriteXYZ(std::ostream &out, const Molecule &molecule, const std::string &comment) {
        const auto flags = out.flags();
        const auto precision = out.precision();
        out << molecule.GetNoAtoms() << '\n' << comment << '\n' << std::fixed << std::setprecision(10);
        for (const Atom &atom: molecule.GetAtoms()) {
            const Vector3d r = atom.GetPos() / ANGSTROM_2_BOHR;
            out << std::left << std::setw(3) << atom.GetAtomSymbol() << std::right << std::setw(18) << r.x()
                    << std::setw(18) << r.y() << std::setw(18) << r.z() << '\n';
        }
        out.flags(flags);
        out.precision(precision);
    }
    //
    Result GDIIS(const Molecule &start, const PointFunction &evaluate, const Settings &settings,
                 const DH::Thread *thread, std::ostream *console, const StepCallback &onStep) {
        SCESS_PROFILE_SCOPE("Optimise/GDIIS");
        Result result;
        result.geometry = start;

        auto Stopped = [thread] { return thread && thread->ShouldStop(); };
        //Formatted in a stream of its own so the console's precision and flags are left as they were
        auto Log = [console](auto &&... parts) {
            if (!console)
                return;
            std::ostringstream line;
            ((line << parts), ...);
            *console << line.str();
        };

        const auto nCoords = (Index) (3 * start.GetNoAtoms());
        const Criteria &criteria = settings.criteria;
        MatrixXd H = ModelHessian(start);
        double trust = settings.trustRadius;

        Log("--- GDIIS geometry optimisation ---\n", start.GetNoAtoms(), " atoms; convergence: max force ",
            criteria.maxForce, ", RMS force ", criteria.rmsForce, " Eh/bohr, max step ", criteria.maxStep,
            ", RMS step ", criteria.rmsStep, " bohr\n");

        std::deque<Geometry> history;
        VectorXd x = Coordinates(start);
        Molecule molecule = start;

        std::optional<Point> point = evaluate(molecule);
        if (!point || Stopped())
            return result;

        for (int iteration = 1;; iteration++) {
            MatrixXd U = InternalBasis(x);
            //Projector onto the internal displacements
            const MatrixXd P = U * U.transpose();
            const VectorXd g = P * Flatten(point->gradient);

            result.geometry = molecule;
            result.energy = point->energy;
            result.gradient = point->gradient;

            history.push_back({x, g, point->energy});
            while ((int) history.size() > std::max(settings.maxSubspace, 2))
                history.pop_front();

            Step step;
            step.iteration = iteration;
            step.energy = point->energy;
            step.maxForce = g.size() ? g.cwiseAbs().maxCoeff() : 0.0;
            step.rmsForce = g.size() ? std::sqrt(g.squaredNorm() / (double) g.size()) : 0.0;

            //An atom (or a geometry with no internal coordinates) is already optimised
            VectorXd s = VectorXd::Zero(nCoords);
            if (U.cols() > 0) {
                const MatrixXd Hint = U.transpose() * H * U;
                const VectorXd gint = U.transpose() * g;
                const SelfAdjointEigenSolver<MatrixXd> eigen(Hint);
                const VectorXd lambda = eigen.eigenvalues().cwiseMax(MIN_HESSIAN_EIGENVALUE);
                const MatrixXd Hinv = U * eigen.eigenvectors() * lambda.cwiseInverse().asDiagonal() *
                                      eigen.eigenvectors().transpose() * U.transpose();

                //RFO step from the latest geometry: the lowest eigenvector of the augmented Hessian
                const Index m = U.cols();
                MatrixXd augmented = MatrixXd::Zero(m + 1, m + 1);
                augmented.topLeftCorner(m, m) = Hint;
                augmented.topRightCorner(m, 1) = gint;
                augmented.bottomLeftCorner(1, m) = gint.transpose();
                const SelfAdjointEigenSolver<MatrixXd> rfoEigen(augmented);
                const VectorXd v = rfoEigen.eigenvectors().col(0);
                VectorXd rfo = std::abs(v[m]) > 1e-10 ? VectorXd(U * (v.head(m) / v[m])) : VectorXd(-g);
                if (rfo.norm() > trust)
                    rfo *= trust / rfo.norm();

                s = rfo;
                step.stepType = "RFO";

                //GDIIS over the latest n geometries, dropping the oldest while the step is not acceptable
                for (size_t n = history.size(); n >= 2; n--) {
                    const size_t first = history.size() - n;
                    MatrixXd errors(nCoords, (Index) n);
                    for (size_t i = 0; i < n; i++)
                        errors.col((Index) i) = -Hinv * history[first + i].g;

                    //min |sum c_i e_i|^2 with sum c_i = 1, from the Lagrangian; B is scaled for conditioning
                    MatrixXd B = errors.transpose() * errors;
                    const double scale = B.diagonal().maxCoeff();
                    if (!(scale > 0.0))
                        continue;
                    MatrixXd A = MatrixXd::Ones((Index) n + 1, (Index) n + 1);
                    A.topLeftCorner((Index) n, (Index) n) = B / scale;
                    A((Index) n, (Index) n) = 0.0;
                    VectorXd rhs = VectorXd::Zero((Index) n + 1);
                    rhs[(Index) n] = 1.0;
                    const FullPivLU<MatrixXd> lu(A);
                    if (!lu.isInvertible())
                        continue;
                    const VectorXd c = lu.solve(rhs).head((Index) n);
                    if (!c.allFinite() || c.cwiseAbs().sum() > MAX_GDIIS_COEFFICIENTS)
                        continue;

                    VectorXd target = VectorXd::Zero(nCoords);
                    for (size_t i = 0; i < n; i++)
                        target += c[(Index) i] * (history[first + i].x + errors.col((Index) i));
                    const VectorXd diis = P * (target - x);

                    const double cosine = diis.dot(rfo) / (diis.norm() * rfo.norm() + 1e-300);
                    if (cosine < MinCosine(n) || diis.norm() > MAX_GDIIS_STEP_RATIO * rfo.norm())
                        continue;

                    s = diis;
                    if (s.norm() > trust)
                        s *= trust / s.norm();
                    step.stepType = "GDIIS(" + std::to_string(n) + ")";
                    //The older geometries were inconsistent with this one
                    while (history.size() > n)
                        history.pop_front();
                    break;
                }
            }

            step.maxStep = s.size() ? s.cwiseAbs().maxCoeff() : 0.0;
            step.rmsStep = s.size() ? std::sqrt(s.squaredNorm() / (double) s.size()) : 0.0;

            const bool forcesConverged = step.maxForce < criteria.maxForce && step.rmsForce < criteria.rmsForce;
            const bool stepConverged = step.maxStep < criteria.maxStep && step.rmsStep < criteria.rmsStep;
            step.converged = (forcesConverged && stepConverged) || step.maxForce < 0.01 * criteria.maxForce;

            auto Mark = [](bool ok) { return ok ? " *" : "  "; };
            Log(std::setprecision(10), "Geometry ", iteration, ": E = ", step.energy, " Eh\n", std::setprecision(3),
                std::scientific, "    max force ", step.maxForce, Mark(step.maxForce < criteria.maxForce),
                "  RMS force ", step.rmsForce, Mark(step.rmsForce < criteria.rmsForce),
                "  max step ", step.maxStep, Mark(step.maxStep < criteria.maxStep),
                "  RMS step ", step.rmsStep, Mark(step.rmsStep < criteria.rmsStep), std::defaultfloat,
                step.converged ? "" : "  " + step.stepType, "\n");

            if (step.converged) {
                step.maxStep = step.rmsStep = 0.0;
                step.stepType.clear();
            }
            result.history.push_back(step);
            if (onStep)
                onStep(molecule, step);

            if (step.converged) {
                result.status = Status::Converged;
                Log(std::setprecision(10), "---- Geometry optimisation converged after ", iteration,
                    " geometries ----\nE = ", step.energy, " Eh\n");
                if (console)
                    WriteXYZ(*console, molecule, "Optimised geometry (angstrom)");
                Log("\n");
                return result;
            }
            if (iteration >= settings.maxIterations) {
                result.status = Status::MaxIterations;
                Log("!!! Geometry optimisation did not converge in ", settings.maxIterations, " geometries !!!\n\n");
                return result;
            }
            if (Stopped())
                return result;

            //Predicted energy change of the quadratic model
            const double predicted = g.dot(s) + 0.5 * s.dot(H * s);

            const VectorXd xNew = x + s;
            const Molecule next = WithCoordinates(molecule, xNew);
            std::optional<Point> nextPoint = evaluate(next);
            if (!nextPoint || Stopped() || !std::isfinite(nextPoint->energy) || !nextPoint->gradient.allFinite()) {
                result.status = Status::Failed;
                return result;
            }

            const double actual = nextPoint->energy - point->energy;
            trust = UpdateTrustRadius(settings, trust, s.norm(), actual, predicted);

            //BFGS update, skipped unless the curvature along the step is positive so H stays positive definite
            const MatrixXd Unew = InternalBasis(xNew);
            const VectorXd gNew = Unew * (Unew.transpose() * Flatten(nextPoint->gradient));
            const VectorXd dx = xNew - x, dg = gNew - g;
            const double dxdg = dx.dot(dg);
            if (dxdg > 1e-8 * dx.norm() * dg.norm() && dxdg > 1e-12) {
                const VectorXd Hdx = H * dx;
                H += dg * dg.transpose() / dxdg - Hdx * Hdx.transpose() / dx.dot(Hdx);
                H = 0.5 * (H + H.transpose());
            }

            //After an uphill step only the latest geometries are kept, as the older ones led there
            if (actual > 1e-6)
                while (history.size() > 1)
                    history.pop_front();

            x = xNew;
            molecule = next;
            point = std::move(nextPoint);
        }
    }
    //
    //
}
