// One-particle properties of the command line driver: dipole moments, natural
// occupations and cube files of the densities and orbitals (--properties,
// --plot)
#include "Driver.h"
//
#include <algorithm>
#include <cctype>
#include <filesystem>
#include <fmt/color.h>
#include <fmt/format.h>
//
#include "Quantum/Basis/BasisSet.h"
#include "Quantum/IO/Cube.h"
#include "Quantum/Integrals/Integrals.h"
#include "Quantum/Molecule.h"
#include "Quantum/Properties/GridEvaluator.h"

//
//
namespace SCESS::Driver {
//
namespace {
constexpr double AU_TO_DEBYE = 2.541746473;
//
std::string Upper(std::string_view text) {
  std::string upper(text);
  std::ranges::transform(upper, upper.begin(), [](unsigned char c) {
    return (char)std::toupper(c);
  });
  return upper;
}
//
// "S0", "0" and "ground" are the ground state
std::string StateKey(std::string_view state) {
  const std::string upper = Upper(state);
  if (upper.empty() || upper == "0" || upper == "GROUND" || upper == "GS")
    return "S0";
  return upper;
}
//
// Fractional natural occupations (between window and 2 - window), and how
// many are (nearly) doubly occupied
void PrintNaturalOccupations(const Properties::NaturalOrbitals &natural,
                             double window = 2e-3) {
  int doubly = 0;
  std::string fractional;
  for (Eigen::Index k = 0; k < natural.occupations.size(); k++) {
    const double n = natural.occupations(k);
    if (n >= 2.0 - window)
      doubly++;
    else if (n > window)
      fractional += fmt::format(" {}:{:.5f}", k + 1, n);
  }
  fmt::print("    Natural occupations: {} above {:.3f}{}{}\n", doubly,
             2.0 - window, fractional.empty() ? "" : ", then",
             fractional.empty() ? ", the rest (nearly) empty" : fractional);
}
//
//
} // namespace
//
//
bool PlotOptions::Wants(std::string_view kind) const {
  return std::ranges::find(kinds, std::string(kind)) != kinds.end();
}
//
bool SupportsDensity(Method method) {
  switch (method) {
  case Method::RHF:
  case Method::UHF:
  case Method::DFT:
  case Method::MP2:
  case Method::FCI:
  case Method::CIS:
  case Method::CISD:
  case Method::CCSD:
  case Method::EOM_CCSD:
  case Method::CASCI:
  case Method::CASSCF:
    return true;
  default:
    return false;
  }
}
//
bool IsExcitedStateMethod(Method method) {
  return method == Method::CIS || method == Method::CISD ||
         method == Method::FCI || method == Method::CASCI ||
         method == Method::CASSCF || method == Method::EOM_CCSD;
}
//
bool ReportProperties(const Outcome &outcome, const Molecule &mol,
                      const PropertyOptions &options,
                      std::string_view stem) {
  if (!options.WantsDensities())
    return true;
  if (outcome.densities.empty()) {
    fmt::print(fg(fmt::color::crimson),
               "No one-particle density was computed\n");
    return false;
  }

  // Dipole moments need libint2 shells (basis sets loaded by name)
  std::optional<std::array<Eigen::MatrixXd, 3>> mu;
  if (outcome.basis && outcome.basis->HasShells())
    mu = Integrals::DipoleIntegrals(*outcome.basis);

  fmt::print(fmt::emphasis::bold, "\n--- One-particle properties ---\n");
  for (const auto &[key, density] : outcome.densities) {
    fmt::print("  {} ({}): N = {:.8f}", key, density.label,
               density.Electrons(outcome.S));
    if (density.asymmetry > 1e-10)
      fmt::print(", |gamma - gamma^T| = {:.2e} (symmetrised)",
                 density.asymmetry);
    fmt::print("\n");
    if (mu) {
      const Eigen::Vector3d d =
          Properties::DipoleMoment(density.total, *mu, mol);
      fmt::print("    Dipole moment (au)    = ({:12.8f}, {:12.8f}, {:12.8f}), "
                 "|mu| = {:.8f} au = {:.6f} D\n",
                 d.x(), d.y(), d.z(), d.norm(), d.norm() * AU_TO_DEBYE);
    }
    PrintNaturalOccupations(density.natural);
  }

  const PlotOptions &plot = options.plot;
  if (!plot.Any())
    return true;
  if (!outcome.basis) {
    fmt::print(fg(fmt::color::crimson), "No basis set to plot with\n");
    return false;
  }

  const std::string key = StateKey(plot.state);
  const auto found = outcome.densities.find(key);
  if (found == outcome.densities.end()) {
    std::string available;
    for (const auto &[k, d] : outcome.densities)
      available += " " + k;
    fmt::print(fg(fmt::color::crimson),
               "No density for state {} (available:{})\n", plot.state,
               available);
    return false;
  }
  const Properties::OneParticleDensity &density = found->second;

  const IO::CubeGrid grid =
      IO::MakeCubeGrid(mol, plot.spacing, plot.padding);
  const Eigen::Matrix3Xd points = IO::CubePoints(grid);
  const Properties::BasisGridEvaluator evaluator(*outcome.basis);
  fmt::print(fmt::emphasis::bold, "\n--- Cube files ({} x {} x {} points, "
                                  "spacing {} bohr) ---\n",
             grid.n[0], grid.n[1], grid.n[2], grid.spacing);

  const std::filesystem::path directory(plot.directory);
  bool ok = true;
  auto Write = [&](const std::string &name, const Eigen::VectorXd &values,
                   const std::string &comment) {
    const std::filesystem::path path =
        directory / fmt::format("{}_{}.cube", stem, name);
    try {
      IO::WriteCube(path, mol, grid, values, comment,
                    "Generated by SCESS (bohr)");
      fmt::print("  {}\n", path.string());
    } catch (const std::exception &e) {
      fmt::print(fg(fmt::color::crimson), "  {}\n", e.what());
      ok = false;
    }
  };
  // Density cubes integrate to N: report it as a check of the grid
  auto WriteDensity = [&](const std::string &name, const Eigen::MatrixXd &P,
                          const std::string &comment) {
    const Eigen::VectorXd rho = evaluator.DensityBlocked(points, P);
    Write(name, rho, comment);
    fmt::print("    integrates to {:.4f} on the grid\n",
               rho.sum() * grid.VoxelVolume());
  };

  for (const std::string &kind : plot.kinds) {
    if (kind == "density") {
      WriteDensity(fmt::format("{}_density", key), density.total,
                   fmt::format("{} density", density.label));
    } else if (kind == "spin") {
      if (!density.spin) {
        fmt::print(fg(fmt::color::orange),
                   "  {} has no spin density (closed shell)\n", key);
        continue;
      }
      WriteDensity(fmt::format("{}_spin", key), *density.spin,
                   fmt::format("{} spin density", density.label));
    } else if (kind == "diff") {
      if (key == "S0") {
        fmt::print(fg(fmt::color::orange),
                   "  diff needs an excited state (--state S1, ...)\n");
        continue;
      }
      const Properties::OneParticleDensity &ground =
          outcome.densities.at("S0");
      WriteDensity(fmt::format("{}_diff", key), density.total - ground.total,
                   fmt::format("{} minus ground state density",
                               density.label));
    } else if (kind == "natorbs") {
      const Properties::NaturalOrbitals &no = density.natural;
      std::vector<int> wanted = plot.orbitals;
      if (wanted.empty())
        for (Eigen::Index k = 0;
             k < no.occupations.size() && wanted.size() < 16; k++)
          if (no.occupations(k) > plot.noWindow &&
              no.occupations(k) < 2.0 - plot.noWindow)
            wanted.push_back((int)k + 1);
      if (wanted.empty())
        fmt::print(fg(fmt::color::orange),
                   "  No natural orbitals of {} have occupations between {} "
                   "and {} (choose some with --orbitals)\n",
                   key, plot.noWindow, 2.0 - plot.noWindow);
      for (const int k : wanted) {
        if (k < 1 || k > no.C.cols()) {
          fmt::print(fg(fmt::color::crimson),
                     "  There is no natural orbital {}\n", k);
          ok = false;
          continue;
        }
        const Eigen::VectorXd values =
            evaluator.OrbitalsBlocked(points, no.C.col(k - 1)).col(0);
        Write(fmt::format("{}_no{}", key, k), values,
              fmt::format("{} natural orbital {}, occupation {:.6f}",
                          density.label, k, no.occupations(k - 1)));
      }
    } else if (kind == "orbitals") {
      std::vector<int> wanted = plot.orbitals;
      if (wanted.empty()) {
        const int homo =
            (int)std::ranges::count_if(outcome.occupations,
                                       [](double n) { return n > 0.5; });
        for (int k = std::max(1, homo - 2);
             k <= std::min<int>((int)outcome.C.cols(), homo + 3); k++)
          wanted.push_back(k);
      }
      for (const int k : wanted) {
        if (k < 1 || k > outcome.C.cols()) {
          fmt::print(fg(fmt::color::crimson), "  There is no orbital {}\n", k);
          ok = false;
          continue;
        }
        const Eigen::VectorXd values =
            evaluator.OrbitalsBlocked(points, outcome.C.col(k - 1)).col(0);
        Write(fmt::format("mo{}", k), values,
              fmt::format("Orbital {}, energy {:.6f} Eh", k,
                          outcome.orbitalEnergies.size() >= k
                              ? outcome.orbitalEnergies(k - 1)
                              : 0.0));
      }
    }
  }
  return ok;
}
//
//
} // namespace SCESS::Driver
