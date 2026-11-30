// Excited state drivers of the command line: CIS (and the shared reporting of
// excited state tables and densities)
#include "Driver.h"
//
#include <iostream>
#include <memory>
#include <sstream>
#include <fmt/color.h>
#include <fmt/format.h>
//
#include "Quantum/Basis/BasisSet.h"
#include "Quantum/CC/EOM_CCSD.h"
#include "Quantum/CI/CIStates.h"
#include "Quantum/Excited/CIS.h"
#include "Quantum/HF/HF.h"
#include "Quantum/Integrals/Integrals.h"
#include "Quantum/Molecule.h"

//
//
namespace SCESS::Driver {
//
namespace {
// The excited states asked for, or the lowest 5 of each spin
Excited::ExcitedStateOptions StateOptions(const PropertyOptions &properties) {
  Excited::ExcitedStateOptions options = properties.excited;
  if (!options.Requested())
    options.nRoots = 5;
  options.densities = properties.WantsDensities();
  return options;
}
//
// The states' densities (keyed by their labels) from their MO densities over
// the orbitals C
void AddStateDensities(Outcome &outcome, const Excited::ExcitedStateSet &set,
                       const Eigen::MatrixXd &C) {
  for (const Excited::ExcitedState &state : set.states)
    if (state.gammaMO)
      outcome.densities.emplace(
          state.label,
          Properties::FromMO(fmt::format("{} {}", set.method, state.label),
                             *state.gammaMO, C, outcome.S,
                             state.spinGammaMO ? &*state.spinGammaMO
                                               : nullptr));
}
//
std::optional<std::array<Eigen::MatrixXd, 3>>
TryDipoleIntegrals(const BasisSet &basis) {
  if (!basis.HasShells())
    return std::nullopt;
  return Integrals::DipoleIntegrals(basis);
}
//
//
} // namespace
//
//
Outcome CIS(const char *basisSetName, const Molecule &mol,
            const char *moleculeName, const PropertyOptions &properties) {
  fmt::print(fmt::emphasis::bold, "--- Performing CIS calculation on {} ---\n",
             moleculeName ? moleculeName : "unknown");

  auto basis = std::make_shared<BasisSet>(basisSetName, mol);
  std::stringstream console;
  Integrals::MolInts mints;
  const HF::HF_Wfn rhf =
      HF::RHF(mol, *basis, 1E-8, 100, &mints, nullptr, &console);
  const auto dipole = TryDipoleIntegrals(*basis);
  const Excited::ExcitedStateSet set =
      Excited::CIS(rhf, mints, dipole ? &*dipole : nullptr,
                   StateOptions(properties), nullptr, &console);
  fmt::print("{}\n", console.str());

  fmt::print("\n\n--- Configuration Interaction Singles ---\n");
  fmt::print("  Molecule = {}\n", moleculeName ? moleculeName : "unknown");
  fmt::print("  E(RHF) = {} hartrees\n", rhf.E_HF);
  Excited::Print(set, std::cout);

  Outcome outcome;
  outcome.basis = basis;
  outcome.S = mints.S;
  outcome.C = rhf.C_Alpha;
  outcome.orbitalEnergies = rhf.Ep_Alpha;
  outcome.occupations = (rhf.Occ_Alpha + rhf.Occ_Beta).cast<double>();
  if (properties.WantsDensities()) {
    outcome.densities.emplace("S0", Properties::FromRHF(rhf, mints.S));
    AddStateDensities(outcome, set, rhf.C_Alpha);
  }
  outcome.states = set;
  return outcome;
}
//
Outcome CISD(const char *basisSetName, const Molecule &mol,
             const char *moleculeName, const PropertyOptions &properties) {
  fmt::print(fmt::emphasis::bold, "--- Performing CISD calculation on {} ---\n",
             moleculeName ? moleculeName : "unknown");

  auto basis = std::make_shared<BasisSet>(basisSetName, mol);
  std::stringstream console;
  Integrals::MolInts mints;
  const HF::HF_Wfn rhf =
      HF::RHF(mol, *basis, 1E-8, 100, &mints, nullptr, &console);
  Excited::ExcitedStateOptions options = properties.excited;
  options.densities = properties.WantsDensities();
  const auto dipole = TryDipoleIntegrals(*basis);
  const CI::CIStates states = CI::TruncatedCIStates(
      rhf, mints, mol.CalculateVnn(), 2, dipole ? &*dipole : nullptr, options,
      nullptr, &console);
  fmt::print("{}\n", console.str());

  fmt::print("\n\n--- Configuration Interaction Singles and Doubles ---\n");
  fmt::print("  Molecule = {}\n", moleculeName ? moleculeName : "unknown");
  fmt::print("  E(RHF) = {} hartrees\n", rhf.E_HF);
  fmt::print("  E(CISD correlation) = {} hartrees\n",
             states.groundEnergy - rhf.E_HF);
  fmt::print("  E(Total) = {} hartrees\n", states.groundEnergy);
  fmt::print("  <S^2> = {:.6f}\n", std::max(0.0, states.groundSpinSquared));
  if (!states.converged)
    fmt::print(fg(fmt::color::crimson),
               "  The CISD ground state did not converge\n");
  if (properties.excited.Requested())
    Excited::Print(states.states, std::cout);

  Outcome outcome;
  outcome.basis = basis;
  outcome.S = mints.S;
  outcome.C = rhf.C_Alpha;
  outcome.orbitalEnergies = rhf.Ep_Alpha;
  outcome.occupations = (rhf.Occ_Alpha + rhf.Occ_Beta).cast<double>();
  if (states.groundGamma)
    outcome.densities.emplace(
        "S0", Properties::FromMO("CISD", *states.groundGamma, rhf.C_Alpha,
                                 mints.S));
  AddStateDensities(outcome, states.states, rhf.C_Alpha);
  outcome.states = states.states;
  return outcome;
}
//
Outcome EOM_CCSD(const char *basisSetName, const Molecule &mol,
                 const char *moleculeName, const PropertyOptions &properties) {
  fmt::print(fmt::emphasis::bold,
             "--- Performing EOM-CCSD calculation on {} ---\n",
             moleculeName ? moleculeName : "unknown");

  auto basis = std::make_shared<BasisSet>(basisSetName, mol);
  std::stringstream console;
  Integrals::MolInts mints;
  const HF::HF_Wfn rhf =
      HF::RHF(mol, *basis, 1E-8, 100, &mints, nullptr, &console);
  const auto dipole = TryDipoleIntegrals(*basis);
  const CC::EOM::CCSDStates states = CC::EOM::EOM_EE_CCSD(
      rhf, mints, mol.CalculateVnn(), dipole ? &*dipole : nullptr,
      StateOptions(properties), nullptr, &console);
  fmt::print("{}\n", console.str());

  fmt::print("\n\n--- Equation-of-Motion Coupled-Cluster Singles and Doubles "
             "---\n");
  fmt::print("  Molecule = {}\n", moleculeName ? moleculeName : "unknown");
  fmt::print("  E(RHF) = {} hartrees\n", rhf.E_HF);
  fmt::print("  E(CCSD correlation) = {} hartrees\n",
             states.E_CCSD - rhf.E_HF);
  fmt::print("  E(CCSD) = {} hartrees\n", states.E_CCSD);
  if (!states.converged)
    fmt::print(fg(fmt::color::crimson), "  CCSD did not converge\n");
  Excited::Print(states.states, std::cout);
  fmt::print("  (dominant configurations: the singles of the right "
             "eigenvectors)\n");

  Outcome outcome;
  outcome.basis = basis;
  outcome.S = mints.S;
  outcome.C = rhf.C_Alpha;
  outcome.orbitalEnergies = rhf.Ep_Alpha;
  outcome.occupations = (rhf.Occ_Alpha + rhf.Occ_Beta).cast<double>();
  if (states.groundGamma)
    outcome.densities.emplace(
        "S0", Properties::FromMO("CCSD (Lambda, unrelaxed)",
                                 *states.groundGamma, rhf.C_Alpha, mints.S));
  AddStateDensities(outcome, states.states, rhf.C_Alpha);
  outcome.states = states.states;
  return outcome;
}
//
//
} // namespace SCESS::Driver
