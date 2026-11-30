#pragma once
//
#include <chrono>
#include <memory>
#include <optional>
#include <string>
#include <vector>
#include <Eigen/Core>
//
#include "Quantum/Basis/BasisSet.h"
#include "Quantum/Excited/ExcitedStates.h"
#include "Quantum/Molecule.h"
#include "Quantum/Optimise/GDIIS.h"
#include "Viewer/Session/Methods.h"

namespace SCESS::HF {
    class SpinorEvaluator;
}

namespace SCESS::Viewer {
    //
    //
    //The molecular orbitals of one spin, ordered by energy
    struct OrbitalSpin {
        //"" for restricted orbitals, otherwise "Alpha" or "Beta"
        std::string label;
        Eigen::VectorXd energies;
        //Electrons in each orbital (0-2 for restricted orbitals, 0-1 for alpha or beta; fractional for natural
        //orbitals)
        Eigen::VectorXd occupation;
        //One column of AO coefficients per orbital (empty for the spinors of DHF, see SpinorOrbitals)
        Eigen::MatrixXd coefficients;
        //Natural orbitals: ordered by occupation, and energies has no meaning
        bool natural = false;

        //Index of the highest occupied orbital (more than half filled), or -1
        [[nodiscard]] Eigen::Index Homo() const {
            const double half = label.empty() ? 1.0 : 0.5;
            for (Eigen::Index i = occupation.size() - 1; i >= 0; i--)
                if (occupation(i) > half - 1e-6)
                    return i;
            return -1;
        }

        //Index of the lowest unoccupied orbital, or -1
        [[nodiscard]] Eigen::Index Lumo() const {
            const Eigen::Index homo = Homo();
            return homo + 1 < occupation.size() ? homo + 1 : -1;
        }
    };
    //
    //The four component spinors of a Dirac-Hartree-Fock solution
    struct SpinorOrbitals {
        std::shared_ptr<const HF::SpinorEvaluator> evaluator;
        //One column of four component coefficients per positive energy spinor, in the order of the OrbitalSpin
        Eigen::MatrixXcd coefficients;
    };
    //
    //The orbitals of an SCF solution together with the basis set (and so geometry) they are expanded in
    struct OrbitalSet {
        std::vector<OrbitalSpin> spins;
        BasisSet basis;
        //Set for DHF: the orbitals are then plotted from these
        std::shared_ptr<const SpinorOrbitals> spinors;
    };
    //
    //A one-particle density of a calculation (the ground state, or an excited state)
    struct DensityRecord {
        //"S0" for the ground state, otherwise the state's label ("S1", "T1", ...)
        std::string key;
        //E.g. "CCSD (Lambda, unrelaxed)"
        std::string label;
        //Total and alpha - beta AO density matrices
        Eigen::MatrixXd total;
        std::optional<Eigen::MatrixXd> spin;
        //Its natural orbitals (occupations in OrbitalSpin::occupation)
        std::shared_ptr<const OrbitalSet> natural;
    };
    //
    enum class RecordStatus {
        Succeeded,
        NotConverged,
        Failed,
        Cancelled
    };
    //
    const char *RecordStatusName(RecordStatus status);
    //
    struct EnergyComponent {
        std::string label;
        //In hartrees
        double value = 0.0;
        //Shown for information (e.g. a part of another component, or the MP2 energy of a CCSD-F12b calculation)
        //rather than summed into the total
        bool partOfTotal = true;
    };
    //
    //The course of a geometry optimisation
    struct OptimisationSummary {
        bool converged = false;
        //Analytic gradients, or central finite differences of the energy
        bool analyticGradient = false;
        Optimise::Convergence convergence = Optimise::Convergence::Normal;
        //One step per geometry evaluated, the last being the record's geometry
        std::vector<Optimise::Step> steps;
        std::shared_ptr<const Molecule> initialGeometry;
        //Set when the geometry was first relaxed with the UFF force field: the geometry the quantum optimisation
        //started from
        std::shared_ptr<const Molecule> forceFieldGeometry;
        int forceFieldIterations = 0;
        bool forceFieldConverged = false;
    };
    //
    //One finished (or failed, or cancelled) calculation in the results history
    struct CalculationRecord {
        uint32_t id = 0;
        std::string moleculeName;
        std::string formula;
        //The geometry the calculation was run on
        std::shared_ptr<const Molecule> geometry;
        uint64_t moleculeVersion = 0;

        Reference reference = Reference::RHF;
        Method method = Method::None;
        std::string basis;
        //F12 methods only
        std::string cabs;
        std::optional<uint64_t> seed;
        //CC(n) only
        int ccLevel = 0;
        bool ccPerturbative = false;
        //CASCI / CASSCF only
        int casElectrons = 0, casOrbitals = 0, casRoot = 0;
        //Net charge and multiplicity (0 = the lowest) the calculation was run with
        int charge = 0, multiplicity = 0;

        RecordStatus status = RecordStatus::Succeeded;
        //Why the calculation failed, or any other note
        std::string message;

        //The parts of the energy in the order they are shown
        std::vector<EnergyComponent> components;
        //Total energy including the nuclear repulsion, in hartrees
        std::optional<double> total;
        //Energy of the reference determinant the correlation energy is measured from
        std::optional<double> referenceEnergy;

        double seconds = 0.0;
        std::chrono::system_clock::time_point finishedAt;

        std::shared_ptr<const OrbitalSet> orbitals;
        //One-particle densities: the ground state first, then the excited states that have one
        std::vector<DensityRecord> densities;
        //Excited states of the excited state methods
        std::optional<Excited::ExcitedStateSet> states;

        //Set for a geometry optimisation; the energies, orbitals and geometry are then those of its last geometry
        std::optional<OptimisationSummary> optimisation;

        [[nodiscard]] std::string Name() const {
            std::string name = CalculationName(reference, method, ccLevel, ccPerturbative, casElectrons, casOrbitals,
                                               casRoot);
            if (charge != 0)
                name += " q=" + std::string(charge > 0 ? "+" : "") + std::to_string(charge);
            if (multiplicity > 0)
                name += " M=" + std::to_string(multiplicity);
            return name + (optimisation ? " opt" : "");
        }

        [[nodiscard]] std::optional<double> CorrelationEnergy() const {
            if (method == Method::None || !total || !referenceEnergy)
                return std::nullopt;
            return *total - *referenceEnergy;
        }
    };
    //
    //
}
