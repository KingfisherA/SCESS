#include <Quantum/Q_PCH.h>
//
#include "Minimiser.h"
//
#include <cmath>
#include <iomanip>
//
#include "Dahlia/Tools/Threading.h"
#include "Quantum/ForceField/UFF.h"
#include "Utilities/Profiler.h"

//
//
namespace SCESS::ForceField {
    //
    //
    using namespace Eigen;
    //
    //
    namespace {
        //Sufficient decrease (Armijo) parameter of the line search
        constexpr double ARMIJO = 1e-4;
        constexpr int MAX_LINE_SEARCH = 30;
        //Length of the first step (steepest descent, before there is any curvature), in bohr
        constexpr double FIRST_STEP = 0.05;
        //
        //The largest displacement of any atom
        double LargestAtomMove(const VectorXd &p) {
            double largest = 0.0;
            for (Index a = 0; a + 2 < p.size(); a += 3)
                largest = std::max(largest, p.segment<3>(a).norm());
            return largest;
        }
    }
    //
    //
    const char *MinimiseStatusName(MinimiseStatus status) {
        switch (status) {
            case MinimiseStatus::Running: return "Running";
            case MinimiseStatus::Converged: return "Converged";
            case MinimiseStatus::MaxIterations: return "Not converged";
            default:
            case MinimiseStatus::Failed: return "Stalled";
        }
    }
    //
    Minimiser::Minimiser(Objective objective, VectorXd x, const MinimiseSettings &settings)
        : mObjective(std::move(objective)), mSettings(settings), mX(std::move(x)) {
        mFixed.assign((size_t) mX.size() / 3, false);
        mEnergy = Evaluate(mX, mGradient);
        UpdateStatus();
    }
    //
    double Minimiser::Evaluate(const VectorXd &x, VectorXd &gradient) const {
        const double energy = mObjective(x, gradient);
        for (size_t a = 0; a < mFixed.size(); a++)
            if (mFixed[a])
                gradient.segment<3>(3 * (Index) a).setZero();
        return energy;
    }
    //
    double Minimiser::MaxForce() const {
        return mGradient.size() ? mGradient.cwiseAbs().maxCoeff() : 0.0;
    }
    //
    double Minimiser::RMSForce() const {
        return mGradient.size() ? std::sqrt(mGradient.squaredNorm() / (double) mGradient.size()) : 0.0;
    }
    //
    void Minimiser::UpdateStatus() {
        if (!std::isfinite(mEnergy) || !mGradient.allFinite())
            mStatus = MinimiseStatus::Failed;
        else if (MaxForce() < mSettings.maxForce)
            mStatus = MinimiseStatus::Converged;
        else if (mIterations >= mSettings.maxIterations)
            mStatus = MinimiseStatus::MaxIterations;
        else
            mStatus = MinimiseStatus::Running;
    }
    //
    void Minimiser::Restart() {
        mHistory.clear();
        mIterations = 0;
        mEnergy = Evaluate(mX, mGradient);
        UpdateStatus();
    }
    //
    void Minimiser::SetFixedAtoms(std::vector<bool> fixed) {
        fixed.resize(mFixed.size(), false);
        if (fixed == mFixed)
            return;
        mFixed = std::move(fixed);
        Restart();
    }
    //
    void Minimiser::SetCoordinates(VectorXd x, bool keepHistory) {
        mX = std::move(x);
        if (!keepHistory) {
            Restart();
            return;
        }
        mEnergy = Evaluate(mX, mGradient);
        mIterations = 0;
        UpdateStatus();
    }
    //
    bool Minimiser::Step() {
        if (mStatus != MinimiseStatus::Running)
            return false;

        //The L-BFGS direction from the two-loop recursion; steepest descent while there is no history
        VectorXd p = -mGradient;
        if (!mHistory.empty()) {
            std::vector<double> alpha(mHistory.size());
            for (size_t i = mHistory.size(); i-- > 0;) {
                alpha[i] = mHistory[i].rho * mHistory[i].s.dot(p);
                p -= alpha[i] * mHistory[i].y;
            }
            const Correction &last = mHistory.back();
            p *= last.s.dot(last.y) / last.y.squaredNorm();
            for (size_t i = 0; i < mHistory.size(); i++) {
                const double beta = mHistory[i].rho * mHistory[i].y.dot(p);
                p += (alpha[i] - beta) * mHistory[i].s;
            }
            if (p.dot(mGradient) >= 0.0) {
                mHistory.clear();
                p = -mGradient;
            }
        }
        if (mHistory.empty()) {
            const double largest = LargestAtomMove(p);
            if (largest > 0.0)
                p *= std::min(FIRST_STEP, mSettings.maxStep) / largest;
        }
        const double largest = LargestAtomMove(p);
        if (largest > mSettings.maxStep)
            p *= mSettings.maxStep / largest;

        //Backtracking line search for a sufficient decrease, by quadratic interpolation
        const double slope = mGradient.dot(p);
        double step = 1.0;
        VectorXd x, g;
        double energy = 0.0;
        bool accepted = false;
        for (int attempt = 0; attempt < MAX_LINE_SEARCH; attempt++) {
            x = mX + step * p;
            energy = Evaluate(x, g);
            if (std::isfinite(energy) && energy <= mEnergy + ARMIJO * step * slope) {
                accepted = true;
                break;
            }
            const double curvature = std::isfinite(energy) ? energy - mEnergy - slope * step : 0.0;
            const double next = curvature > 0.0 ? -slope * step * step / (2.0 * curvature) : 0.5 * step;
            step = std::clamp(next, 0.1 * step, 0.5 * step);
        }

        if (!accepted) {
            //Start again from steepest descent before giving up
            if (!mHistory.empty()) {
                mHistory.clear();
                return true;
            }
            mStatus = MinimiseStatus::Failed;
            return false;
        }

        const VectorXd s = x - mX, y = g - mGradient;
        const double sy = s.dot(y);
        if (sy > 1e-12 * s.norm() * y.norm() && sy > 0.0) {
            mHistory.push_back({s, y, 1.0 / sy});
            while ((int) mHistory.size() > std::max(mSettings.memory, 1))
                mHistory.pop_front();
        }
        mX = std::move(x);
        mGradient = std::move(g);
        mEnergy = energy;
        mIterations++;
        UpdateStatus();
        return mStatus == MinimiseStatus::Running;
    }
    //
    //
    MinimiseResult MinimiseUFF(const Molecule &molecule, const MinimiseSettings &settings, std::ostream *console,
                               const DH::Thread *thread) {
        return MinimiseUFF(molecule, PerceiveTopology(molecule), settings, {}, console, thread);
    }
    //
    MinimiseResult MinimiseUFF(const Molecule &molecule, Topology topology, const MinimiseSettings &settings,
                               const std::vector<bool> &fixed, std::ostream *console, const DH::Thread *thread) {
        SCESS_PROFILE_SCOPE("ForceField/MinimiseUFF");
        const UFF uff(molecule, std::move(topology));
        Minimiser minimiser([&uff](const VectorXd &x, VectorXd &gradient) {
            return uff.Energy(x, &gradient);
        }, UFF::Coordinates(molecule), settings);
        if (!fixed.empty())
            minimiser.SetFixedAtoms(fixed);

        MinimiseResult result;
        result.initialEnergy = minimiser.Energy();
        result.types = uff.GetTopology().types;
        while (minimiser.Step())
            if (thread && thread->ShouldStop())
                break;

        result.status = minimiser.IsRunning() ? MinimiseStatus::MaxIterations : minimiser.GetStatus();
        result.geometry = UFF::WithCoordinates(molecule, minimiser.Coordinates());
        result.energy = minimiser.Energy();
        result.maxForce = minimiser.MaxForce();
        result.iterations = minimiser.Iterations();

        if (console) {
            std::ostringstream out;
            const UFF::TermCounts terms = uff.GetTermCounts();
            out << "--- UFF force field relaxation ---\n" << molecule.GetNoAtoms() << " atoms, "
                    << uff.GetTopology().bonds.size() << " bonds; atom types:";
            for (size_t a = 0; a < result.types.size(); a++)
                out << ' ' << molecule.GetAtom(a).GetAtomSymbol() << a + 1 << '=' << result.types[a];
            out << "\n" << terms.angles << " angles, " << terms.torsions << " torsions, " << terms.inversions
                    << " inversions, " << terms.vdw << " van der Waals pairs\n" << std::fixed << std::setprecision(4)
                    << MinimiseStatusName(result.status) << " after " << result.iterations << " iterations: E(UFF) = "
                    << result.energy * KCAL_PER_MOL_PER_HARTREE << " kcal/mol (from "
                    << result.initialEnergy * KCAL_PER_MOL_PER_HARTREE << "), max force " << std::scientific
                    << std::setprecision(2) << result.maxForce << " Eh/bohr\n";
            *console << out.str();
        }
        return result;
    }
    //
    //
}
