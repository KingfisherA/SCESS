// Tests of the molecule editor's model (Quantum/Structure) and the molecule
// file formats (Quantum/IO): "SCESS test structure" and "SCESS test io"
#include <cmath>
#include <string>
#include <fmt/color.h>
#include <fmt/format.h>
//
#include <filesystem>
#include <fstream>
#include <map>
#include "Quantum/ForceField/Minimiser.h"
#include "Quantum/IO/MoleculeIO.h"
#include "Quantum/IO/ZMatrix.h"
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
namespace {
struct FormatReference {
  const char *name, *smiles, *formula;
  size_t bonds;
  int doubles, triples, aromatic, charge;
};
constexpr FormatReference FORMAT_REFERENCES[] = {
    // Generated by Scripts/verification/format_check.py: name, RDKit's canonical SMILES, formula, bonds,
    // double and triple bonds of the Kekule structure, aromatic bonds and net charge
    {"water", "O", "H2O", 2, 0, 0, 0, 0},
    {"ethanol", "CCO", "C2H6O", 8, 0, 0, 0, 0},
    {"acetonitrile", "CC#N", "C2H3N", 5, 0, 1, 0, 0},
    {"acetic_acid", "CC(=O)O", "C2H4O2", 7, 1, 0, 0, 0},
    {"benzene", "c1ccccc1", "C6H6", 12, 3, 0, 6, 0},
    {"pyridine", "c1ccncc1", "C5H5N", 11, 3, 0, 6, 0},
    {"pyrrole", "c1cc[nH]c1", "C4H5N", 10, 2, 0, 5, 0},
    {"naphthalene", "c1ccc2ccccc2c1", "C10H8", 19, 5, 0, 11, 0},
    {"ammonium", "[NH4+]", "H4N", 4, 0, 0, 0, 1},
    {"nitromethane", "C[N+](=O)[O-]", "CH3NO2", 6, 1, 0, 0, 0},
    {"acetate", "CC(=O)[O-]", "C2H3O2", 6, 1, 0, 0, -1},
    {"caffeine", "Cn1c(=O)c2c(ncn2C)n(C)c1=O", "C8H10N4O2", 25, 4, 0, 10, 0},
};
//
// Each atom's element, formal charge and bonds (partner element and order),
// sorted: equal for the same molecule whatever the order of its atoms
std::vector<std::string> Signature(Chem::Structure s, bool charges = true) {
  s.Kekulize();
  std::vector<std::string> atoms;
  for (size_t a = 0; a < s.NoAtoms(); a++) {
    std::vector<std::string> bonds;
    for (const Chem::StructBond &b : s.Bonds())
      if (b.a == a || b.b == a)
        bonds.push_back(fmt::format("{}{}", s.Atom(b.Other(a)).Z, (int)b.order));
    std::ranges::sort(bonds);
    std::string text = fmt::format("{}({:+})", s.Atom(a).Z,
                                   charges ? s.Atom(a).formalCharge : 0);
    for (const std::string &b : bonds)
      text += " " + b;
    atoms.push_back(text);
  }
  std::ranges::sort(atoms);
  return atoms;
}
//
std::pair<int, int> KekuleCounts(Chem::Structure s) {
  s.Kekulize();
  int doubles = 0, triples = 0;
  for (const Chem::StructBond &b : s.Bonds()) {
    doubles += b.order == Chem::BondOrder::Double;
    triples += b.order == Chem::BondOrder::Triple;
  }
  return {doubles, triples};
}
//
// The largest difference between the positions (angstrom) of two structures of
// the same atoms, or infinity if they are not the same atoms
double PositionDifference(const Chem::Structure &a, const Chem::Structure &b) {
  if (a.NoAtoms() != b.NoAtoms())
    return 1e300;
  double worst = 0.0;
  for (size_t i = 0; i < a.NoAtoms(); i++) {
    if (a.Atom(i).Z != b.Atom(i).Z)
      return 1e300;
    worst = std::max(worst, (a.Atom(i).position - b.Atom(i).position).norm() /
                                ANGSTROM_2_BOHR);
  }
  return worst;
}
//
// The largest difference between the interatomic distances (angstrom), for
// geometries in different frames
double DistanceDifference(const Chem::Structure &a, const Chem::Structure &b) {
  if (a.NoAtoms() != b.NoAtoms())
    return 1e300;
  double worst = 0.0;
  for (size_t i = 0; i < a.NoAtoms(); i++) {
    if (a.Atom(i).Z != b.Atom(i).Z)
      return 1e300;
    for (size_t j = i + 1; j < a.NoAtoms(); j++)
      worst = std::max(worst, std::abs(a.Distance(i, j) - b.Distance(i, j)) /
                                  ANGSTROM_2_BOHR);
  }
  return worst;
}
//
std::string Join(const std::vector<std::string> &items) {
  std::string out;
  for (const std::string &s : items)
    out += (out.empty() ? "" : "; ") + s;
  return out;
}
} // namespace
//
int RunFileFormatTests() {
  using namespace Chem;
  namespace fs = std::filesystem;
  gStructureFailures = 0;
  fmt::print(fmt::emphasis::bold,
             "\n--- Molecule file formats (against RDKit, format_check.py) ---\n");

  const fs::path fixtures =
      fs::path(SCESS_SOURCE_ASSETS_DIR).parent_path() / "Scripts" /
      "verification" / "formats";
  if (!Check(fs::is_directory(fixtures),
             "The RDKit files are in " + fixtures.string()))
    return gStructureFailures;

  // -- RDKit's files: the same geometry, bonds and charges in each format --
  const IO::ReadResult sdf = IO::Read(fixtures / "molecules.sdf");
  Check(sdf.structures.size() == std::size(FORMAT_REFERENCES),
        fmt::format("The SD file has {} records", sdf.structures.size()));
  std::map<std::string, Structure> fromMol;
  for (size_t r = 0; r < std::size(FORMAT_REFERENCES); r++) {
    const FormatReference &ref = FORMAT_REFERENCES[r];
    const Structure xyz = IO::Read(fixtures / (std::string(ref.name) + ".xyz"))
                              .structures.front();
    // XYZ has no bonds or charges: the bonds are perceived from the geometry
    const bool formalCharges = std::string(ref.smiles).find_first_of("+-") !=
                               std::string::npos;
    const auto [xyzDoubles, xyzTriples] = KekuleCounts(xyz);
    Check(xyz.Formula() == ref.formula && xyz.Bonds().size() == ref.bonds &&
              (formalCharges ||
               (xyzDoubles == ref.doubles && xyzTriples == ref.triples)),
          fmt::format("{}.xyz: {}, {} bonds perceived ({} double, {} triple)",
                      ref.name, xyz.Formula(), xyz.Bonds().size(), xyzDoubles,
                      xyzTriples));

    std::vector<std::pair<std::string, Structure>> read;
    for (const auto &[suffix, label] :
         {std::pair{".mol", "Molfile V2000"}, std::pair{"_v3000.mol", "Molfile V3000"},
          std::pair{".pdb", "PDB"}, std::pair{".cml", "CML"}})
      read.emplace_back(label, IO::Read(fixtures / (std::string(ref.name) + suffix))
                                   .structures.front());
    if (r < sdf.structures.size())
      read.emplace_back("SD record", sdf.structures[r]);
    fromMol[ref.name] = read.front().second;
    for (const auto &[label, s] : read) {
      // Molfiles have 4 decimals, PDB 3, CML and RDKit's V3000 6: each
      // coordinate within half the last digit, so the position within sqrt(3)
      // times that
      const double tolerance = label == std::string("PDB")
                                   ? 8.7e-4
                                   : label == std::string("CML") ? 8.7e-7
                                   : label == std::string("Molfile V3000") ? 8.7e-7
                                                                           : 8.7e-5;
      const double difference = PositionDifference(xyz, s);
      const auto [doubles, triples] = KekuleCounts(s);
      int aromatic = 0;
      for (const StructBond &b : s.Bonds())
        aromatic += b.order == BondOrder::Aromatic;
      Check(difference <= tolerance && s.Bonds().size() == ref.bonds &&
                doubles == ref.doubles && triples == ref.triples &&
                s.NetCharge() == ref.charge,
            fmt::format("{} {}: positions within {:.1e} angstrom, {} bonds ({} "
                        "double, {} triple after Kekulizing), charge {:+}",
                        ref.name, label, difference, s.Bonds().size(), doubles,
                        triples, s.NetCharge()));
    }

    // -- RDKit's canonical SMILES built into 3D --
    const IO::ReadResult smiles =
        IO::ReadString(ref.smiles, *IO::FindFormat("smiles"));
    const Structure &built = smiles.structures.front();
    const auto [doubles, triples] = KekuleCounts(built);
    double worstBond = 0.0;
    for (const StructBond &b : built.Bonds())
      worstBond = std::max(worstBond,
                           std::abs(built.Distance(b.a, b.b) /
                                        IdealBondLength(built.Atom(b.a).Z,
                                                        built.Atom(b.b).Z, b.order) -
                                    1.0));
    Check(built.Formula() == ref.formula && built.Bonds().size() == ref.bonds &&
              doubles == ref.doubles && triples == ref.triples &&
              built.NetCharge() == ref.charge && smiles.warnings.empty() &&
              Signature(built) == Signature(fromMol[ref.name]) &&
              worstBond < 0.15 && ClosestContact(built) > 1.0,
          fmt::format("SMILES {} built in 3D: {}, {} bonds, charge {:+}, bonds "
                      "within {:.0f}% of typical, closest contact {:.2f} "
                      "angstrom{}",
                      ref.smiles, built.Formula(), built.Bonds().size(),
                      built.NetCharge(), 100 * worstBond, ClosestContact(built),
                      smiles.warnings.empty() ? "" : ": " + Join(smiles.warnings)));
  }

  // -- Writing and reading back every format --
  struct Capability {
    const char *id;
    // Angstrom; negative: only the interatomic distances are kept
    double tolerance;
    bool bonds, formalCharges, netCharge, multiplicity;
  };
  const Capability capabilities[] = {
      {"xyz", 1e-9, false, false, true, true},
      {"mol", 8.7e-5, true, true, true, false},
      {"sdf", 8.7e-5, true, true, true, true},
      {"pdb", 8.7e-4, true, true, true, false},
      // MOL2 has no formal charges (only partial charges)
      {"mol2", 8.7e-5, true, false, false, false},
      {"cml", 1e-6, true, true, true, true},
      {"smiles", 0.0, true, true, true, false},
      {"zmat", -1e-6, false, false, false, false},
      {"gaussian", 1e-9, false, false, true, true},
      {"orca", 1e-9, false, false, true, true},
      {"qchem", 1e-9, false, false, true, true},
      {"nwchem", 1e-9, false, false, true, true},
      {"turbomole", 1e-12, false, false, false, false},
  };
  std::vector<Structure> samples;
  for (const char *name : {"ethanol", "benzene", "pyrrole", "caffeine",
                           "nitromethane", "acetate", "ammonium"})
    samples.push_back(fromMol[name]);
  {
    // A radical: CH3 with its multiplicity
    Structure methyl;
    methyl.AddAtom(6, Eigen::Vector3d::Zero());
    AddHydrogens(methyl);
    methyl.RemoveAtoms({4});
    methyl.SetMultiplicity(2);
    methyl.SetTitle("methyl radical");
    samples.push_back(methyl);
  }
  for (const Capability &cap : capabilities) {
    const IO::FileFormat *format = IO::FindFormat(cap.id);
    if (!Check(format && format->CanRead() && format->CanWrite(),
               fmt::format("{} is read and written", cap.id)))
      continue;
    int failures = 0;
    std::string detail;
    for (const Structure &original : samples) {
      Structure back;
      try {
        back = IO::ReadString(IO::WriteString(original, *format), *format)
                   .structures.front();
      } catch (const std::exception &e) {
        failures++;
        detail = fmt::format("{}: {}", original.Title(), e.what());
        continue;
      }
      std::vector<std::string> problems;
      if (cap.tolerance > 0.0 && PositionDifference(original, back) > cap.tolerance)
        problems.push_back(fmt::format("positions differ by {:.1e}",
                                       PositionDifference(original, back)));
      if (cap.tolerance < 0.0 &&
          DistanceDifference(original, back) > -cap.tolerance)
        problems.push_back(fmt::format("distances differ by {:.1e}",
                                       DistanceDifference(original, back)));
      if (cap.tolerance == 0.0 && back.Formula() != original.Formula())
        problems.push_back("formula " + back.Formula());
      if (cap.bonds && Signature(back, cap.formalCharges) !=
                           Signature(original, cap.formalCharges))
        problems.push_back("other bonds or charges");
      if (cap.formalCharges && back.FormalChargeSum() != original.FormalChargeSum())
        problems.push_back("formal charges");
      if (cap.netCharge && back.NetCharge() != original.NetCharge())
        problems.push_back(fmt::format("charge {:+}", back.NetCharge()));
      if (cap.multiplicity &&
          IO::EffectiveMultiplicity(back) != IO::EffectiveMultiplicity(original))
        problems.push_back(fmt::format("multiplicity {}",
                                       IO::EffectiveMultiplicity(back)));
      if (!problems.empty()) {
        failures++;
        detail = original.Title() + ": " + Join(problems);
      }
    }
    Check(failures == 0,
          fmt::format("{} written and read back: {} of {} molecules{}",
                      format->name, samples.size() - failures, samples.size(),
                      detail.empty() ? "" : " (" + detail + ")"));
  }

  // -- Z-matrices --
  {
    const Structure &caffeine = fromMol["caffeine"];
    for (const bool variables : {true, false}) {
      const std::string text =
          IO::ZMatrix::Format(IO::ZMatrix::FromStructure(caffeine), variables);
      const Structure back =
          IO::ReadString(text, *IO::FindFormat("zmat")).structures.front();
      CheckValue(fmt::format("Caffeine's Z-matrix ({}): largest distance "
                             "error / angstrom",
                             variables ? "variables" : "values inline"),
                 DistanceDifference(caffeine, back), 0.0, 1e-6);
    }
  }

  // -- Inputs and outputs of other programs (written as they write them) --
  auto ReadText = [](const std::string &text, const char *id) {
    return IO::ReadString(text, *IO::FindFormat(id));
  };
  auto WaterCheck = [&](const std::string &label, const Structure &s, double r,
                        double angle, int charge = 0, int multiplicity = 1) {
    const bool ok = s.Formula() == "H2O" && s.NoAtoms() == 3 &&
                    s.Atom(0).Z == 8 &&
                    std::abs(s.Distance(0, 1) / ANGSTROM_2_BOHR - r) < 1e-6 &&
                    std::abs(s.Distance(0, 2) / ANGSTROM_2_BOHR - r) < 1e-6 &&
                    std::abs(s.Angle(1, 0, 2) / DEG - angle) < 1e-4 &&
                    s.NetCharge() == charge &&
                    IO::EffectiveMultiplicity(s) == multiplicity &&
                    s.Bonds().size() == 2;
    Check(ok, fmt::format("{}: {}, O-H {:.4f} angstrom, H-O-H {:.2f} degrees, "
                          "charge {:+}, multiplicity {}",
                          label, s.Formula(),
                          s.NoAtoms() > 1 ? s.Distance(0, 1) / ANGSTROM_2_BOHR : 0.0,
                          s.NoAtoms() > 2 ? s.Angle(1, 0, 2) / DEG : 0.0,
                          s.NetCharge(), IO::EffectiveMultiplicity(s)));
  };
  try {
    WaterCheck("Gaussian Z-matrix input with variables",
               ReadText("%chk=water.chk\n%mem=1GB\n#p HF/STO-3G\n# opt\n\nwater "
                        "z-matrix\n\n0 1\nO\nH 1 r\nH 1 r 2 a\n\nr 0.96\na=104.5\n\n",
                        "gaussian")
                   .structures.front(),
               0.96, 104.5);
    WaterCheck("Gaussian Cartesian input in bohr, then a basis set",
               ReadText("#p HF/Gen Units=Bohr\n\nwater\n\n-1 2\nO 0 0.0 0.0 0.0\n"
                        "H 0 0.0 1.8141 0.0\nH-H_ 0 1.8141 0.0 0.0\n\nH O 0\n6-31G\n"
                        "****\n\n",
                        "gaussian")
                   .structures.front(),
               1.8141 / ANGSTROM_2_BOHR, 90.0, -1, 2);
    const std::string table =
        " ---------------------------------------------------------------------\n"
        " Center     Atomic      Atomic             Coordinates (Angstroms)\n"
        " Number     Number       Type             X           Y           Z\n"
        " ---------------------------------------------------------------------\n";
    WaterCheck("Gaussian output (its last Standard orientation)",
               ReadText(" Entering Gaussian System, Link 0=g16\n Charge =  0 "
                        "Multiplicity = 1\n                          Input "
                        "orientation:\n" + table +
                        "      1          8           0        0.000000    0.000000    0.000000\n"
                        "      2          1           0        0.000000    0.000000    1.100000\n"
                        "      3          1           0        0.000000    1.100000    0.000000\n"
                        " ---------------------------------------------------------------------\n"
                        "                         Standard orientation:\n" + table +
                        "      1          8           0        0.000000    0.000000    0.000000\n"
                        "      2          1           0        0.000000    0.000000    1.000000\n"
                        "      3          1           0        0.000000    1.000000    0.000000\n"
                        " ---------------------------------------------------------------------\n"
                        " Normal termination of Gaussian 16\n",
                        "gaussian-log")
                   .structures.front(),
               1.0, 90.0);
    WaterCheck("ORCA internal coordinates",
               ReadText("! HF def2-SVP\n%pal nprocs 4 end\n* int 0 1\n O 0 0 0 0.0 "
                        "0.0 0.0\n H 1 0 0 0.96 0.0 0.0\n H 1 2 0 0.96 104.5 0.0\n*\n",
                        "orca")
                   .structures.front(),
               0.96, 104.5);
    WaterCheck("ORCA %coords block",
               ReadText("! HF\n%coords\n  CTyp xyz\n  Charge 1\n  Mult 2\n  Units "
                        "Angs\n  coords\n    O 0 0 0\n    H 0 0 0.97\n    H 0 0.97 0\n"
                        "  end\nend\n",
                        "orca")
                   .structures.front(),
               0.97, 90.0, 1, 2);
    WaterCheck("ORCA output (its last coordinates)",
               ReadText("                                 * O   R   C   A *\n"
                        " Total Charge           Charge          ....    0\n"
                        " Multiplicity           Mult            ....    1\n"
                        "---------------------------------\nCARTESIAN COORDINATES "
                        "(ANGSTROEM)\n---------------------------------\n  O 0.0 0.0 "
                        "0.0\n  H 0.0 0.0 1.2\n  H 0.0 1.2 0.0\n\n"
                        "---------------------------------\nCARTESIAN COORDINATES "
                        "(ANGSTROEM)\n---------------------------------\n  O 0.0 0.0 "
                        "0.0\n  H 0.0 0.0 0.95\n  H 0.0 0.95 0.0\n\n",
                        "orca-out")
                   .structures.front(),
               0.95, 90.0);
    WaterCheck("Q-Chem Z-matrix with variables",
               ReadText("$comment\nwater\n$end\n\n$molecule\n0 1\nO\nH 1 oh\nH 1 oh 2 "
                        "hoh\n\noh = 0.96\nhoh = 104.5\n$end\n\n$rem\n  METHOD hf\n$end\n",
                        "qchem")
                   .structures.front(),
               0.96, 104.5);
    WaterCheck("NWChem geometry in bohr with a ghost atom",
               ReadText("title \"water\"\ncharge 0\ngeometry units au noautoz\n  "
                        "symmetry c1\n  O 0 0 0\n  H1 0 0 1.8\n  H2 0 1.8 0\n  bqH 5 5 "
                        "5\nend\nscf\n  triplet\nend\ntask scf\n",
                        "nwchem")
                   .structures.front(),
               1.8 / ANGSTROM_2_BOHR, 90.0, 0, 3);
    WaterCheck("Turbomole coord",
               ReadText("$coord\n  0.0 0.0 0.0  o\n  0.0 0.0 1.8  h\n  0.0 1.8 0.0 h f\n"
                        "$user-defined bonds\n$end\n",
                        "turbomole")
                   .structures.front(),
               1.8 / ANGSTROM_2_BOHR, 90.0);
    WaterCheck("Extended XYZ with a charge and multiplicity",
               ReadText("3\nProperties=species:S:1:pos:R:3 charge=1 multiplicity=2 "
                        "cation\nO 0 0 0\nH 0 0 0.98\nH 0 0.98 0\n",
                        "xyz")
                   .structures.front(),
               0.98, 90.0, 1, 2);
    WaterCheck("XYZ with atomic numbers",
               ReadText("3\n\n8 0 0 0\n1 0 0 0.98\n1 0 0.98 0\n", "xyz")
                   .structures.front(),
               0.98, 90.0);
    const IO::ReadResult frames = ReadText(
        "3\nframe 1\nO 0 0 0\nH 0 0 1\nH 0 1 0\n3\nframe 2\nO 0 0 0\nH 0 0 0.9\nH "
        "0 0.9 0\n\n",
        "xyz");
    Check(frames.structures.size() == 2 && frames.structures[1].Title() == "frame 2",
          fmt::format("A two frame XYZ file has {} frames", frames.structures.size()));
    const IO::ReadResult models = ReadText(
        "MODEL        1\n"
        "ATOM      1  O   HOH A   1       0.000   0.000   0.000  1.00  0.00           O\n"
        "ATOM      2  H1  HOH A   1       0.000   0.000   0.960  1.00  0.00           H\n"
        "ATOM      3  H2  HOH A   1       0.000   0.960   0.000  1.00  0.00\n"
        "ENDMDL\nMODEL        2\n"
        "ATOM      1  O   HOH A   1       0.000   0.000   0.000  1.00  0.00           O\n"
        "ATOM      2  H1  HOH A   1       0.000   0.000   0.950  1.00  0.00           H\n"
        "ATOM      3  H2  HOH A   1       0.000   0.950   0.000  1.00  0.00           H\n"
        "ENDMDL\nEND\n",
        "pdb");
    Check(models.structures.size() == 2, "A two model PDB file has two models");
    if (models.structures.size() == 2)
      WaterCheck("PDB model 2 (an element from its atom name)",
                 models.structures[1], 0.95, 90.0);
    const Structure mol2 =
        ReadText("@<TRIPOS>MOLECULE\nbenzene\n 12 12 0 0 0\nSMALL\nGASTEIGER\n\n"
                 "@<TRIPOS>ATOM\n"
                 "      1 C1          1.3900    0.0000    0.0000 C.ar    1  UNL1  -0.0618\n"
                 "      2 C2          0.6950    1.2038    0.0000 C.ar    1  UNL1  -0.0618\n"
                 "      3 C3         -0.6950    1.2038    0.0000 C.ar    1  UNL1  -0.0618\n"
                 "      4 C4         -1.3900    0.0000    0.0000 C.ar    1  UNL1  -0.0618\n"
                 "      5 C5         -0.6950   -1.2038    0.0000 C.ar    1  UNL1  -0.0618\n"
                 "      6 C6          0.6950   -1.2038    0.0000 C.ar    1  UNL1  -0.0618\n"
                 "      7 H1          2.4700    0.0000    0.0000 H       1  UNL1   0.0618\n"
                 "      8 H2          1.2350    2.1391    0.0000 H       1  UNL1   0.0618\n"
                 "      9 H3         -1.2350    2.1391    0.0000 H       1  UNL1   0.0618\n"
                 "     10 H4         -2.4700    0.0000    0.0000 H       1  UNL1   0.0618\n"
                 "     11 H5         -1.2350   -2.1391    0.0000 H       1  UNL1   0.0618\n"
                 "     12 H6          1.2350   -2.1391    0.0000 H       1  UNL1   0.0618\n"
                 "@<TRIPOS>BOND\n     1     1     2   ar\n     2     2     3   ar\n"
                 "     3     3     4   ar\n     4     4     5   ar\n     5     5     6   ar\n"
                 "     6     6     1   ar\n     7     1     7    1\n     8     2     8    1\n"
                 "     9     3     9    1\n    10     4    10    1\n    11     5    11    1\n"
                 "    12     6    12    1\n",
                 "mol2")
            .structures.front();
    Check(Signature(mol2) == Signature(fromMol["benzene"]),
          "A MOL2 benzene with aromatic bonds is benzene");
  } catch (const std::exception &e) {
    Check(false, std::string("Reading the inputs of other programs: ") + e.what());
  }

  // -- Errors are reported, not crashes --
  for (const auto &[text, id] :
       {std::pair{"2\n\nO 0 0 0\n", "xyz"}, std::pair{"C1CC", "smiles"},
        std::pair{"C(C", "smiles"}, std::pair{"[Xx]", "smiles"},
        std::pair{"#p HF\n\nt\n\n0 1\nO\nH 1 r\n\n", "gaussian"},
        std::pair{"<cml><molecule><atom id=\"a1\"/></molecule></cml>", "cml"}}) {
    bool threw = false;
    try {
      ReadText(text, id);
    } catch (const std::runtime_error &) {
      threw = true;
    }
    Check(threw, fmt::format("Malformed {} is an error: \"{}\"", id, text));
  }

  // -- The format of a file from its name and contents --
  {
    const fs::path dir = fs::temp_directory_path() / "scess_format_test";
    fs::create_directories(dir);
    auto Detect = [&](const char *name, const std::string &text) {
      std::ofstream(dir / name) << text;
      const IO::FileFormat *f = IO::DetectFormat(dir / name);
      return f ? f->id : std::string("none");
    };
    Check(Detect("a.out", " Entering Gaussian System\n") == "gaussian-log" &&
              Detect("b.out", "   * O   R   C   A *\n") == "orca-out" &&
              Detect("c.log", " Gaussian, Inc.\n") == "gaussian-log" &&
              Detect("d.in", "$molecule\n0 1\n") == "qchem" &&
              Detect("e.in", "geometry\nend\n") == "nwchem" &&
              Detect("coord", "$coord\n") == "turbomole" &&
              Detect("f.SDF", "") == "sdf" && Detect("g.gjf", "") == "gaussian",
          "Formats are detected from the file names and contents");
    fs::remove_all(dir);
  }

  return gStructureFailures;
}
//
//
} // namespace SCESS::Tests
