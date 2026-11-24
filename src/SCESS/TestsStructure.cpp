// Tests of the molecule editor's model (Quantum/Structure): "SCESS test
// structure"
#include <cmath>
#include <string>
#include <fmt/color.h>
#include <fmt/format.h>
//
#include <filesystem>
#include <fstream>
#include <map>
#include "Quantum/ForceField/Minimiser.h"
#include "Quantum/ForceField/UFF.h"
#include "Quantum/Structure/Builder.h"
#include "Quantum/Structure/Fragments.h"
#include "Quantum/Structure/PeriodicTable.h"
#include "Quantum/Structure/Structure.h"
#include "Tests.h"

//
//
namespace SCESS::Tests {
//
//
namespace {
int gStructureFailures = 0;
constexpr double DEG = 3.14159265358979323846 / 180.0;
//
bool Check(bool pass, const std::string &label) {
  fmt::print(pass ? fg(fmt::color::green) : fg(fmt::color::crimson),
             "  [{}] {}\n", pass ? "PASS" : "FAIL", label);
  if (!pass)
    gStructureFailures++;
  return pass;
}
//
bool CheckValue(const std::string &label, double value, double reference,
                double tolerance) {
  const double diff = std::abs(value - reference);
  return Check(diff <= tolerance,
               fmt::format("{}: {:.6f} (reference {:.6f}, |diff| = {:.1e}, "
                           "tolerance {:.0e})",
                           label, value, reference, diff, tolerance));
}
//
// Every angle X-A-Y between the bonds of an atom, in degrees
std::vector<double> BondAngles(const Chem::Structure &s, size_t atom) {
  const std::vector<size_t> nb = s.Neighbours(atom);
  std::vector<double> angles;
  for (size_t i = 0; i < nb.size(); i++)
    for (size_t j = i + 1; j < nb.size(); j++)
      angles.push_back(s.Angle(nb[i], atom, nb[j]) / DEG);
  return angles;
}
//
double WorstDeviation(const std::vector<double> &values, double ideal) {
  double worst = 0.0;
  for (const double v : values)
    worst = std::max(worst, std::abs(v - ideal));
  return worst;
}
//
// The shortest distance (angstrom) between atoms that are not bonded
double ClosestContact(const Chem::Structure &s) {
  double closest = 1e9;
  for (size_t a = 0; a < s.NoAtoms(); a++)
    for (size_t b = a + 1; b < s.NoAtoms(); b++)
      if (!s.FindBond(a, b))
        closest = std::min(closest, s.Distance(a, b) / ANGSTROM_2_BOHR);
  return closest;
}
//
// Relaxes the structure with UFF using its own bonds
ForceField::MinimiseResult Relax(Chem::Structure &s) {
  ForceField::MinimiseSettings settings;
  settings.maxForce = 1e-7;
  ForceField::MinimiseResult result =
      ForceField::MinimiseUFF(s.ToMolecule(), s.ToTopology(), settings);
  s.SetPositions(result.geometry);
  return result;
}
} // namespace
//
//
int RunStructureTests() {
  using namespace Chem;
  gStructureFailures = 0;
  fmt::print(fmt::emphasis::bold,
             "\n--- Molecule editor: structures, hydrogens, fragments ---\n");

  // -- The periodic table --
  Check(SymbolToZ("CL") == 17 && SymbolToZ("cl") == 17 && SymbolToZ("Xx") == 0 &&
            ZToSymbol(118) == "Og" && ZToSymbol(74) == "W",
        "Element symbols (any case) and atomic numbers");
  Check(Group(57) == 3 && Group(72) == 4 && Group(86) == 18 && Group(55) == 1 &&
            Group(26) == 8 && Period(55) == 6 && Period(118) == 7,
        "Groups and periods, with the lanthanides in group 3");
  Check(ChargedValences(7, 1).front() == 4 && ChargedValences(8, -1).front() == 1 &&
            ChargedValences(6, 1).front() == 3 && ChargedValences(5, -1).front() == 4,
        "Valences of charged atoms: N+ 4, O- 1, C+ 3, B- 4");

  // -- Editing keeps the bonds consistent --
  {
    Structure s;
    for (int i = 0; i < 4; i++)
      s.AddAtom(6, Eigen::Vector3d(1.5 * i, 0, 0) * ANGSTROM_2_BOHR);
    s.SetBond(0, 1);
    s.SetBond(1, 2, BondOrder::Double);
    s.SetBond(2, 3);
    s.SetBond(2, 1, BondOrder::Triple);
    const std::vector<size_t> map = s.RemoveAtoms({1});
    Check(s.NoAtoms() == 3 && s.Bonds().size() == 1 && map[0] == 0 &&
              map[1] == SIZE_MAX && map[2] == 1 && map[3] == 2 &&
              s.FindBond(1, 2).has_value() && !s.FindBond(0, 1),
          "Removing an atom removes its bonds and renumbers the others");
    s.SetFormalCharge(0, 1);
    s.SetFormalCharge(2, -1);
    s.SetFormalCharge(0, 0);
    Check(s.NetCharge() == -1, "The net charge follows the formal charges");
  }

  // -- Hydrogens fill the valences in the VSEPR directions --
  struct HydrideCase {
    const char *name;
    std::vector<int> heavy;
    BondOrder order;
    const char *formula;
    double angle;
    // RDKit's UFF minimum (uff_check.py), kcal/mol
    double minimum;
  };
  const HydrideCase hydrides[] = {
      {"Methane", {6}, BondOrder::Single, "CH4", 109.4712, 0.0},
      {"Ammonia", {7}, BondOrder::Single, "H3N", 109.4712, 0.0},
      {"Water", {8}, BondOrder::Single, "H2O", 109.4712, 0.0},
      {"Ethane", {6, 6}, BondOrder::Single, "C2H6", 109.4712, 0.14127528},
      {"Ethene", {6, 6}, BondOrder::Double, "C2H4", 120.0, 0.14457054},
      {"Ethyne", {6, 6}, BondOrder::Triple, "C2H2", 180.0, -0.02969318},
      {"Hydrogen cyanide", {6, 7}, BondOrder::Triple, "CHN", 180.0, 0.0},
      {"Formaldehyde", {6, 8}, BondOrder::Double, "CH2O", 120.0, 0.0},
  };
  for (const HydrideCase &c : hydrides) {
    Structure s;
    s.AddAtom(c.heavy[0], Eigen::Vector3d::Zero());
    if (c.heavy.size() > 1)
      AddBondedAtom(s, 0, c.heavy[1], c.order);
    AddHydrogens(s);
    double worst = WorstDeviation(BondAngles(s, 0), c.angle);
    if (c.heavy.size() > 1 && s.Neighbours(1).size() > 1)
      worst = std::max(worst, WorstDeviation(BondAngles(s, 1), c.angle));
    Check(s.Formula() == c.formula && worst < 1.0,
          fmt::format("{}: {} with angles {:.1f} degrees within {:.2e}", c.name,
                      s.Formula(), c.angle, worst));
    const ForceField::MinimiseResult relaxed = Relax(s);
    CheckValue(fmt::format("{}: UFF minimum from the built geometry / kcal/mol",
                           c.name),
               relaxed.energy * ForceField::KCAL_PER_MOL_PER_HARTREE, c.minimum,
               1e-4);
  }

  // -- Growing a chain atom by atom zigzags: anti butane --
  {
    Structure s;
    s.AddAtom(6, Eigen::Vector3d::Zero());
    AddHydrogens(s);
    size_t last = 0;
    std::vector<size_t> carbons = {0};
    for (int i = 0; i < 3; i++) {
      last = AddBondedAtom(s, last, 6);
      carbons.push_back(last);
      const std::vector<size_t> map = AdjustHydrogens(s, carbons);
      for (size_t &c : carbons)
        c = map[c];
      last = carbons.back();
    }
    const double dihedral =
        std::abs(s.Dihedral(carbons[0], carbons[1], carbons[2], carbons[3])) / DEG;
    Check(s.Formula() == "C4H10" && s.Bonds().size() == 13 &&
              std::abs(dihedral - 180.0) < 1.0 && ClosestContact(s) > 1.7,
          fmt::format("Butane grown from methane: {}, {} bonds, C-C-C-C {:.1f} "
                      "degrees, closest contact {:.2f} angstrom",
                      s.Formula(), s.Bonds().size(), dihedral, ClosestContact(s)));

    // Setting internal coordinates moves only one side
    const double cc = s.Distance(carbons[0], carbons[1]);
    s.SetDihedral(carbons[0], carbons[1], carbons[2], carbons[3], 60.0 * DEG);
    s.SetAngle(carbons[0], carbons[1], carbons[2], 115.0 * DEG);
    s.SetDistance(carbons[2], carbons[3], 1.60 * ANGSTROM_2_BOHR);
    CheckValue("Set C-C-C-C dihedral / degrees",
               s.Dihedral(carbons[0], carbons[1], carbons[2], carbons[3]) / DEG,
               60.0, 1e-8);
    CheckValue("Set C-C-C angle / degrees",
               s.Angle(carbons[0], carbons[1], carbons[2]) / DEG, 115.0, 1e-8);
    CheckValue("Set C-C distance / angstrom",
               s.Distance(carbons[2], carbons[3]) / ANGSTROM_2_BOHR, 1.60, 1e-10);
    CheckValue("The first C-C distance is unchanged / bohr",
               s.Distance(carbons[0], carbons[1]), cc, 1e-10);
  }

  // -- Every fragment, alone and attached to benzene --
  {
    const Fragment *phenyl = FindFragment("phenyl");
    Check(phenyl && phenyl->structure.Formula() == "C6H6",
          "The phenyl fragment is benzene");
    for (const Fragment &f : FragmentLibrary()) {
      Structure s;
      PlaceFragment(s, *phenyl, Eigen::Vector3d::Zero());
      const std::string before = s.Formula();
      const std::optional<size_t> h = TerminalHydrogen(s, 0);
      const std::vector<size_t> added = AttachFragment(s, 0, f);
      // The parent loses a hydrogen and the fragment its leaving hydrogen
      const bool counts =
          s.NoAtoms() == 12 + f.structure.NoAtoms() - 2 && h &&
          added.front() == *h && s.FindBond(0, *h).has_value();
      const double contact = ClosestContact(s);
      const ForceField::MinimiseResult relaxed = Relax(s);
      // After relaxing, the bonds are still those perceived from the geometry
      const ForceField::Topology perceived =
          ForceField::PerceiveTopology(s.ToMolecule());
      const ForceField::Topology drawn = s.ToTopology();
      Check(counts && contact > 0.9 && relaxed.Converged() &&
                perceived.types == drawn.types,
            fmt::format("{} ({}) on benzene: {}, closest contact {:.2f} "
                        "angstrom, UFF {} in {} iterations",
                        f.name, f.structure.Formula(), s.Formula(), contact,
                        ForceField::MinimiseStatusName(relaxed.status),
                        relaxed.iterations));
    }
  }

  return gStructureFailures;
}
//
//
} // namespace SCESS::Tests
