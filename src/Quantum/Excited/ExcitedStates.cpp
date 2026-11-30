#include "ExcitedStates.h"
//
#include <algorithm>
#include <cctype>
#include <map>
#include <fmt/format.h>


//
//
namespace SCESS::Excited {
    //
    using namespace Eigen;
    //
    namespace {
        std::string Lower(std::string_view text) {
            std::string lower(text);
            std::ranges::transform(lower, lower.begin(), [](unsigned char c) { return (char) std::tolower(c); });
            return lower;
        }
    }
    //
    //
    std::optional<Spin> ParseSpin(const std::string_view text) {
        const std::string lower = Lower(text);
        if (lower == "singlet" || lower == "singlets" || lower == "s")
            return Spin::Singlet;
        if (lower == "triplet" || lower == "triplets" || lower == "t")
            return Spin::Triplet;
        if (lower == "both" || lower == "all")
            return Spin::Both;
        return std::nullopt;
    }
    //
    std::string MultiplicityLetter(const int multiplicity) {
        switch (multiplicity) {
            case 1: return "S";
            case 2: return "D";
            case 3: return "T";
            case 4: return "Q";
            case 5: return "P";
            default: return fmt::format("M{}-", multiplicity);
        }
    }
    //
    //
    const ExcitedState *ExcitedStateSet::Find(const std::string_view label) const {
        const std::string wanted = Lower(label);
        for (const ExcitedState &state: states)
            if (Lower(state.label) == wanted)
                return &state;
        return nullptr;
    }
    //
    void ExcitedStateSet::SortAndLabel() {
        std::ranges::stable_sort(states, [](const ExcitedState &a, const ExcitedState &b) {
            return a.omega < b.omega;
        });
        std::map<int, int> counts;
        for (ExcitedState &state: states)
            state.label = MultiplicityLetter(state.multiplicity) + std::to_string(++counts[state.multiplicity]);
    }
    //
    //
    Index CountBelow(const VectorXd &diagonalOmegas, const double emaxHartree) {
        return (Index) std::ranges::count_if(diagonalOmegas, [emaxHartree](double w) { return w <= emaxHartree; });
    }
    //
    RootBatch SolveUpTo(const ExcitedStateOptions &options, const Index dimension, const Index initialEstimate,
                        const RootSolve &solve) {
        if (dimension <= 0)
            return {};

        auto Truncate = [](RootBatch batch, Index keep) {
            keep = std::min<Index>(keep, batch.omegas.size());
            batch.omegas.conservativeResize(keep);
            batch.vectors.conservativeResize(Eigen::NoChange, keep);
            batch.converged.resize((size_t) keep);
            return batch;
        };

        if (!options.emax_eV) {
            const Index n = std::min<Index>(std::max(options.nRoots, 1), dimension);
            return Truncate(solve(n, nullptr), n);
        }

        const double emax = *options.emax_eV / HARTREE_TO_EV;
        RootBatch batch;
        if (options.nRoots > 0) {
            const Index n = std::min<Index>(options.nRoots, dimension);
            batch = Truncate(solve(n, nullptr), n);
        } else {
            Index n = std::min<Index>(std::max<Index>(initialEstimate, 1), dimension);
            std::optional<MatrixXd> warm;
            while (true) {
                batch = solve(n, warm ? &*warm : nullptr);
                const Index found = batch.omegas.size();
                //Done once the highest converged root lies above emax, the space is exhausted, or the solver could
                //not find as many roots as asked for
                bool above = false;
                for (Index k = found - 1; k >= 0; k--)
                    if (batch.converged[(size_t) k]) {
                        above = batch.omegas(k) > emax;
                        break;
                    }
                if (above || n >= dimension || found < n)
                    break;
                warm = batch.vectors;
                n = std::min<Index>(2 * n, dimension);
            }
        }

        //Every root up to emax, and any root degenerate with the last one kept
        Index keep = 0;
        while (keep < batch.omegas.size() && batch.omegas(keep) <= emax)
            keep++;
        while (keep > 0 && keep < batch.omegas.size() && batch.omegas(keep) - batch.omegas(keep - 1) < 1e-5)
            keep++;
        return Truncate(std::move(batch), keep);
    }
    //
    double OscillatorStrength(const double omega, const Vector3d &mu0k, const Vector3d &muk0) {
        return 2.0 / 3.0 * omega * mu0k.dot(muk0);
    }
    //
    std::string DescribeOrbital(const Index p, const Index nOcc) {
        std::string frontier;
        if (p < nOcc)
            frontier = p == nOcc - 1 ? "H" : fmt::format("H-{}", nOcc - 1 - p);
        else
            frontier = p == nOcc ? "L" : fmt::format("L+{}", p - nOcc);
        return fmt::format("{} ({})", p + 1, frontier);
    }
    //
    void Print(const ExcitedStateSet &set, std::ostream &out) {
        out << fmt::format("\n  {} excited states (ground state E = {:.10f} Eh)\n", set.method, set.groundEnergy);
        if (set.states.empty()) {
            out << "   No excited states found\n";
            return;
        }
        //<S^2> is -1 where the method does not compute it (and can be -1e-16 where it does)
        auto HasSpinSquared = [](const ExcitedState &s) { return s.spinSquared > -0.5; };
        const bool anySpinSquared = std::ranges::any_of(set.states, HasSpinSquared);
        out << fmt::format("  {:<6} {:>7} {:>18} {:>14} {:>10} {:>9}   {}\n", "State", anySpinSquared ? "<S^2>" : "2S+1",
                           "E (Eh)", "omega (Eh)", "omega (eV)", "f", "Dominant configurations");
        for (const ExcitedState &state: set.states) {
            const std::string spin = HasSpinSquared(state)
                                         ? fmt::format("{:.4f}", std::max(0.0, state.spinSquared))
                                         : std::to_string(state.multiplicity);
            const std::string f = state.oscillatorStrength ? fmt::format("{:.5f}", *state.oscillatorStrength) : "-";
            std::string configurations;
            for (const Configuration &c: state.dominant) {
                if (!configurations.empty())
                    configurations += ", ";
                configurations += fmt::format("{} ({:.3f})", c.label, c.weight);
            }
            out << fmt::format("  {:<6} {:>7} {:>18.10f} {:>14.8f} {:>10.4f} {:>9}   {}{}\n", state.label, spin,
                               state.energy, state.omega, state.OmegaEV(), f, configurations,
                               state.converged ? "" : "  (not converged)");
        }
    }
    //
    //
}
