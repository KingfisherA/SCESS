#include <boost/algorithm/string/case_conv.hpp>
#include <boost/algorithm/string/classification.hpp>
#include <boost/algorithm/string/split.hpp>
#include <fmt/color.h>
#include <fmt/format.h>
#include <cmath>
#include <string>
#include <tuple>
#include <unordered_map>
//
#include "Driver.h"
#include "Quantum/MCSCF/MCSCF.h"
#include "Tests.h"
//
#include "Quantum/Basis/BasisSet.h"
#include "Quantum/ForceField/Minimiser.h"
#include "Quantum/Integrals/IntegralsLibInt.h"
#include "Quantum/IO/MoleculeIO.h"
#include "Quantum/Molecule.h"
//
#include <boost/algorithm/string/predicate.hpp>
#include <boost/algorithm/string/trim.hpp>
#include <boost/filesystem.hpp>

#include "Resources/AssetFolder.h"
#include "Utilities/Profiler.h"
//

//
//
void PrintHelpDialog();
//
int main(int argc, char *argv[]) {
  using namespace SCESS;
  fmt::print(fmt::emphasis::bold,
             "Schrodinger's Cat's Electronic System Solver; Terminal Edition\n"
             "    By Charlie Wheelwright (cspw2)"
             "\n    Meow!\n\n");

  if (argc - 1 == 0) {
    PrintHelpDialog();
    return 0;
  }

  std::vector<std::string> args;
  args.reserve(argc - 1);

  for (int i = 1; i < argc; i++)
    args.push_back(argv[i]);

  for (auto &arg : args) {
    if (arg == "--help") {
      PrintHelpDialog();
      return 0;
    }
    boost::algorithm::trim(arg);
  }

  // --profile, --opt and --preopt may appear anywhere and take no value
  if (std::erase(args, "--profile") > 0)
    Profile::SetEnabled(true);
  const bool optimise = std::erase(args, "--opt") > 0;
  const bool ccPerturbative = std::erase(args, "--cc-pt") > 0;
  const bool preOptimise = std::erase(args, "--preopt") > 0;
  const bool noStability = std::erase(args, "--no-stability") > 0;
  if (args.empty()) {
    PrintHelpDialog();
    return 0;
  }

  if (args[0] == "test") {
    if (!Res::AssetsFolder::Get().Init()) {
      fmt::print(fg(fmt::color::crimson),
                 "Required assets directory could not be located\n");
      return 1;
    }
    // "test uff" runs only the (fast) force field tests
    if (args.size() > 1 && boost::algorithm::iequals(args[1], "uff")) {
      const int failures = Tests::RunForceFieldTests();
      return failures == 0 ? 0 : 1;
    }
    // "test structure" runs only the molecule editor's structure tests
    if (args.size() > 1 && boost::algorithm::iequals(args[1], "structure")) {
      const int failures = Tests::RunStructureTests();
      return failures == 0 ? 0 : 1;
    }
    // "test solvers" runs only the eigensolver tests
    if (args.size() > 1 && boost::algorithm::iequals(args[1], "solvers")) {
      const int failures = Tests::RunSolverTests();
      return failures == 0 ? 0 : 1;
    }
    // "test io" runs only the molecule file format tests
    if (args.size() > 1 && boost::algorithm::iequals(args[1], "io")) {
      const int failures = Tests::RunFileFormatTests();
      return failures == 0 ? 0 : 1;
    }
    Integrals::LibInt::InitLibInt();
    // "test qed" runs only the DHF QED tests
    if (args.size() > 1 && boost::algorithm::iequals(args[1], "qed")) {
      const int failures = Tests::RunQEDTests();
      Integrals::LibInt::CloseLibInt();
      return failures == 0 ? 0 : 1;
    }
    // "test density" runs only the density, grid and cube tests
    if (args.size() > 1 && boost::algorithm::iequals(args[1], "density")) {
      const int failures = Tests::RunDensityTests();
      Integrals::LibInt::CloseLibInt();
      return failures == 0 ? 0 : 1;
    }
    // "test excited" runs only the excited state tests
    if (args.size() > 1 && boost::algorithm::iequals(args[1], "excited")) {
      const int failures = Tests::RunExcitedTests();
      Integrals::LibInt::CloseLibInt();
      return failures == 0 ? 0 : 1;
    }
    // "test cas" runs only the CASCI / CASSCF tests
    if (args.size() > 1 && boost::algorithm::iequals(args[1], "cas")) {
      const int failures = Tests::RunMCSCFTests();
      Integrals::LibInt::CloseLibInt();
      return failures == 0 ? 0 : 1;
    }
    const int failures = Tests::RunRegressionTests();
    Integrals::LibInt::CloseLibInt();
    if (Profile::IsEnabled())
      fmt::print("\n{}", Profile::Report());
    return failures == 0 ? 0 : 1;
  }

  // "convert in out" reads a molecule file and writes it in another format
  if (args[0] == "convert") {
    std::string method = "HF", basis = "STO-3G";
    size_t record = 1;
    std::vector<std::string> files;
    for (size_t i = 1; i < args.size(); i++) {
      if ((args[i] == "--method" || args[i] == "--basis" ||
           args[i] == "--record") &&
          i + 1 < args.size()) {
        const std::string &value = args[++i];
        if (args[i - 1] == "--method")
          method = value;
        else if (args[i - 1] == "--basis")
          basis = value;
        else
          record = (size_t)std::max(1, std::atoi(value.c_str()));
      } else
        files.push_back(args[i]);
    }
    if (files.size() != 2) {
      fmt::print(fg(fmt::color::crimson),
                 "SCESS convert [input file] [output file] (--method M "
                 "--basis B for program inputs, --record N for a file of "
                 "several molecules)\n");
      return 1;
    }
    try {
      const IO::ReadResult read = IO::Read(files[0]);
      for (const std::string &warning : read.warnings)
        fmt::print(fg(fmt::color::orange), "{}\n", warning);
      if (record > read.structures.size())
        throw std::runtime_error(fmt::format("{} has {} molecules", files[0],
                                             read.structures.size()));
      const Chem::Structure &structure = read.structures[record - 1];
      IO::Write(files[1], structure, nullptr, {method, basis});
      fmt::print(fg(fmt::color::green),
                 "Wrote {} ({}, {} atoms, {} bonds) to {}\n",
                 structure.Title(), structure.Formula(), structure.NoAtoms(),
                 structure.Bonds().size(), files[1]);
    } catch (const std::exception &e) {
      fmt::print(fg(fmt::color::crimson), "{}\n", e.what());
      return 1;
    }
    return 0;
  }

  if (args.size() < 3) {
    fmt::print(
        fg(fmt::color::crimson),
        "SCESS requires at least 3 arguments however only {} were provided\n",
        args.size());
    return 1;
  }

  if (!Res::AssetsFolder::Get().Init()) {
    fmt::print(fg(fmt::color::crimson),
               "Required assets directory could not be located\n");
    return 1;
  }

  using MethodEnum = Driver::Method;
  MethodEnum selectedMethod;
  // XYZ means the molecule is read from a file (any format MoleculeIO reads)
  enum class MoleculeEnum : int {
    H2, LiH, NH3, H2O, He, Ne, Ar, Kr, Xe, Ag, AgH, XYZ
  } selectedMol;
  std::unordered_map<std::string, MethodEnum> methodMap = {
      {"rhf", MethodEnum::RHF},
      {"uhf", MethodEnum::UHF},
      {"dhf", MethodEnum::DHF},
      // DHF is Kramers-unrestricted: the relativistic analogue of UHF
      {"udhf", MethodEnum::DHF},
      {"duhf", MethodEnum::DHF},
      {"dc_mp2", MethodEnum::DC_MP2},
      {"dc_ccsd", MethodEnum::DC_CCSD},
      {"dc_ccsd_t", MethodEnum::DC_CCSD_T},
      {"dft", MethodEnum::DFT},
      {"mp2", MethodEnum::MP2},
      {"ccsd", MethodEnum::CCSD},
      {"ccsd_t", MethodEnum::CCSD_T},
      {"ccsdt", MethodEnum::CCSDT},
      {"ccsdt_q", MethodEnum::CCSDT_Q},
      {"ccsdtq", MethodEnum::CCSDTQ},
      {"cc", MethodEnum::CC_N},
      {"fci", MethodEnum::FCI},
      {"casci", MethodEnum::CASCI},
      {"casscf", MethodEnum::CASSCF},
      {"cis", MethodEnum::CIS},
      {"cisd", MethodEnum::CISD},
      {"eom_ccsd", MethodEnum::EOM_CCSD},
      {"eom-ccsd", MethodEnum::EOM_CCSD},
      {"fciqmc", MethodEnum::FCIQMC},
      {"ccqmc", MethodEnum::CCQMC},
      {"mp2_f12_fixed", MethodEnum::MP2_F12_Fixed},
      {"mp2_f12_opt", MethodEnum::MP2_F12_Opt},
      {"ccsd_f12b", MethodEnum::CCSD_F12b},
      {"ccsd_qmc_mp2_f12", MethodEnum::CCSD_QMC_MP2_F12}};
  std::unordered_map<std::string, MoleculeEnum> moleculeMap = {
      {"H2", MoleculeEnum::H2},
      {"LiH", MoleculeEnum::LiH},
      {"NH3", MoleculeEnum::NH3},
      {"H2O", MoleculeEnum::H2O},
      {"He", MoleculeEnum::He},
      {"Ne", MoleculeEnum::Ne},
      {"Ar", MoleculeEnum::Ar},
      {"Kr", MoleculeEnum::Kr},
      {"Xe", MoleculeEnum::Xe},
      {"Ag", MoleculeEnum::Ag},
      {"AgH", MoleculeEnum::AgH},
  };
  std::unordered_set<std::string> allowableAdditionalOps = {
      "CABS", "seed", "convergence", "nucleus", "ssss", "qed-vp", "qed-se",
      "qed-relax", "frozen", "vcut",
      "cc-level", "cas", "active", "root", "mcscf-conv", "charge",
      "multiplicity", "nroots", "emax", "spin", "plot", "state",
      "grid-spacing", "grid-padding", "orbitals", "cube-dir", "properties"};
  std::unordered_map<std::string, std::string> options;

  fmt::print(fmt::emphasis::bold, "\n\n--- Selected Launch Options ---\n");

  auto &methodStr = args[0];
  boost::algorithm::to_lower(args[0]);
  if (!methodMap.contains(methodStr)) {
    fmt::print(fg(fmt::color::red), "{} is not a valid theory method driver",
               methodStr);
    return 1;
  }
  selectedMethod = methodMap.at(methodStr);
  fmt::print("    - Method = ");
  fmt::print(fg(fmt::color::green), "{}\n", methodStr);

  // A built-in molecule, or a molecule file (as given, or in
  // Assets/Molecules) in any format SCESS reads
  auto &moleculeStr = args[1];
  boost::filesystem::path xyzPath;
  if (moleculeMap.contains(moleculeStr))
    selectedMol = moleculeMap.at(moleculeStr);
  else if (IO::IsReadable(std::filesystem::path(moleculeStr))) {
    xyzPath = moleculeStr;
    if (!boost::filesystem::exists(xyzPath))
      xyzPath = Res::AssetsFolder::Get().GetResourcePath("Molecules/" +
                                                         moleculeStr);
    if (!boost::filesystem::exists(xyzPath)) {
      fmt::print(fg(fmt::color::red), "The molecule file {} does not exist\n",
                 moleculeStr);
      return 1;
    }
    selectedMol = MoleculeEnum::XYZ;
  } else {
    fmt::print(fg(fmt::color::red),
               "{} is not an avaliable molecule or a molecule file SCESS "
               "reads\n",
               moleculeStr);
    return 1;
  }
  fmt::print("    - Molecule = ");
  fmt::print(fg(fmt::color::green), "{}\n", moleculeStr);

  // Basis set names are case-insensitive and 6-31G* style names are accepted
  const BasisSetInfo *obsInfo = BasisLibrary::Find(args[2]);
  if (!obsInfo) {
    fmt::print(fg(fmt::color::red), "{} is not an avaliable basis set\n",
               args[2]);
    return 1;
  }
  const std::string selectedBasisSet = obsInfo->name;
  fmt::print("    - Basis Set = ");
  fmt::print(fg(fmt::color::green), "{}\n", selectedBasisSet);

  for (int i = 3; i < args.size(); ++i) {
    std::string &op = args[i];

    auto markerStart = op.find("--");
    if (markerStart != std::string::npos && (i + 1) < args.size()) {
      op = op.substr(markerStart + 2, op.length() - (markerStart + 2));
      if (allowableAdditionalOps.contains(op))
        options.emplace(op, args[i + 1]);
      else {
        fmt::print(fg(fmt::color::crimson),
                   "{} is not a valid additional option\n", op);
        return 1;
      }
      ++i;
    }
  }

  if (!options.empty()) {
    fmt::print(fmt::emphasis::bold, "--- Selected Additional Options ---\n");
    for (auto &[k1, v1] : options) {
      fmt::print("    - {} = ", k1);
      fmt::print(fg(fmt::color::green), "{}\n", v1);
    }
  }

  std::optional<uint64_t> seed;
  if (options.contains("seed")) {
    try {
      seed = std::stoull(options.at("seed"));
    } catch (const std::exception &) {
      fmt::print(fg(fmt::color::crimson), "--seed needs a non-negative integer\n");
      return 1;
    }
  }

  Optimise::Convergence convergence = Optimise::Convergence::Normal;
  if (options.contains("convergence")) {
    std::string level = options.at("convergence");
    boost::algorithm::to_lower(level);
    const std::unordered_map<std::string, Optimise::Convergence> levels = {
        {"loose", Optimise::Convergence::Loose},
        {"normal", Optimise::Convergence::Normal},
        {"tight", Optimise::Convergence::Tight},
        {"verytight", Optimise::Convergence::VeryTight}};
    if (!levels.contains(level)) {
      fmt::print(fg(fmt::color::crimson),
                 "--convergence must be loose, normal, tight or verytight\n");
      return 1;
    }
    convergence = levels.at(level);
  }
  HF::DHFOptions dhfOptions;
  if (options.contains("nucleus")) {
    std::string model = options.at("nucleus");
    boost::algorithm::to_lower(model);
    if (model == "point")
      dhfOptions.nuclearModel = Integrals::LibCint::NuclearModel::Point;
    else if (model == "gaussian")
      dhfOptions.nuclearModel = Integrals::LibCint::NuclearModel::Gaussian;
    else {
      fmt::print(fg(fmt::color::crimson), "--nucleus must be point or gaussian\n");
      return 1;
    }
  }
  if (options.contains("ssss")) {
    std::string value = options.at("ssss");
    boost::algorithm::to_lower(value);
    if (value != "on" && value != "off") {
      fmt::print(fg(fmt::color::crimson), "--ssss must be on or off\n");
      return 1;
    }
    dhfOptions.includeSSSS = value == "on";
  }
  if (options.contains("qed-vp")) {
    std::string value = options.at("qed-vp");
    boost::algorithm::to_lower(value);
    if (value == "off")
      dhfOptions.qed.vacuumPolarisation = HF::QEDVacuumPolarisation::None;
    else if (value == "uehling")
      dhfOptions.qed.vacuumPolarisation = HF::QEDVacuumPolarisation::Uehling;
    else if (value == "uehling+wk")
      dhfOptions.qed.vacuumPolarisation =
          HF::QEDVacuumPolarisation::UehlingWichmannKroll;
    else {
      fmt::print(fg(fmt::color::crimson),
                 "--qed-vp must be off, uehling or uehling+wk\n");
      return 1;
    }
  }
  if (options.contains("qed-se")) {
    std::string value = options.at("qed-se");
    boost::algorithm::to_lower(value);
    if (value == "off")
      dhfOptions.qed.selfEnergy = HF::QEDSelfEnergy::None;
    else if (value == "fg")
      dhfOptions.qed.selfEnergy = HF::QEDSelfEnergy::FlambaumGinges;
    else if (value == "sty")
      dhfOptions.qed.selfEnergy = HF::QEDSelfEnergy::ModelOperator;
    else {
      fmt::print(fg(fmt::color::crimson), "--qed-se must be off, fg or sty\n");
      return 1;
    }
  }
  if (options.contains("qed-relax")) {
    std::string value = options.at("qed-relax");
    boost::algorithm::to_lower(value);
    if (value != "on" && value != "off") {
      fmt::print(fg(fmt::color::crimson), "--qed-relax must be on or off\n");
      return 1;
    }
    if (!dhfOptions.qed.Any()) {
      fmt::print(fg(fmt::color::crimson),
                 "--qed-relax needs a QED term (--qed-vp or --qed-se)\n");
      return 1;
    }
    dhfOptions.qed.relax = value == "on";
  }
  const bool dirac = selectedMethod == MethodEnum::DHF ||
                     Driver::IsDiracCoulomb(selectedMethod);
  if ((options.contains("nucleus") || options.contains("ssss")) && !dirac) {
    fmt::print(fg(fmt::color::crimson),
               "--nucleus and --ssss only apply to DHF and the DC methods\n");
    return 1;
  }
  if ((options.contains("qed-vp") || options.contains("qed-se")) && !dirac) {
    fmt::print(fg(fmt::color::crimson),
               "--qed-vp and --qed-se only apply to DHF and the DC methods\n");
    return 1;
  }
  DC::ActiveSpace active;
  if (options.contains("frozen") || options.contains("vcut")) {
    if (!Driver::IsDiracCoulomb(selectedMethod)) {
      fmt::print(fg(fmt::color::crimson),
                 "--frozen and --vcut only apply to the DC correlated methods\n");
      return 1;
    }
    try {
      if (options.contains("frozen"))
        active.frozenCore = std::stoul(options.at("frozen"));
      if (options.contains("vcut"))
        active.virtualCutoff = std::stod(options.at("vcut"));
    } catch (const std::exception &) {
      fmt::print(fg(fmt::color::crimson),
                 "--frozen needs a number of electrons and --vcut an energy in hartrees\n");
      return 1;
    }
  }

  Driver::GenericCCOptions ccOptions;
  ccOptions.perturbative = ccPerturbative;
  if (selectedMethod == MethodEnum::CC_N) {
    if (!options.contains("cc-level")) {
      fmt::print(fg(fmt::color::crimson),
                 "The CC method needs the excitation level: --cc-level n\n");
      return 1;
    }
    try {
      ccOptions.level = std::stoi(options.at("cc-level"));
    } catch (const std::exception &) {
      ccOptions.level = 0;
    }
    if (ccOptions.level < 1) {
      fmt::print(fg(fmt::color::crimson),
                 "--cc-level needs a positive integer\n");
      return 1;
    }
  } else if (options.contains("cc-level") || ccPerturbative) {
    fmt::print(fg(fmt::color::crimson),
               "--cc-level and --cc-pt only apply to the CC method\n");
    return 1;
  }

  // Charge and multiplicity of the molecule (applied once it is built)
  int netCharge = 0, multiplicity = 0;
  try {
    if (options.contains("charge"))
      netCharge = std::stoi(options.at("charge"));
    if (options.contains("multiplicity"))
      multiplicity = std::stoi(options.at("multiplicity"));
  } catch (const std::exception &) {
    fmt::print(fg(fmt::color::crimson),
               "--charge and --multiplicity need integers\n");
    return 1;
  }
  if (multiplicity < 0 ||
      (options.contains("multiplicity") && multiplicity == 0)) {
    fmt::print(fg(fmt::color::crimson),
               "--multiplicity needs a positive integer (2S + 1)\n");
    return 1;
  }
  if (multiplicity > 0 && !Driver::SupportsMultiplicity(selectedMethod)) {
    fmt::print(fg(fmt::color::crimson),
               "--multiplicity only applies to UHF, CASCI and CASSCF (the "
               "other methods take the lowest multiplicity)\n");
    return 1;
  }

  MCSCF::CASOptions casOptions;
  if (Driver::IsMCSCF(selectedMethod)) {
    if (!options.contains("cas")) {
      fmt::print(fg(fmt::color::crimson),
                 "{} needs the active space: --cas electrons,orbitals (e.g. "
                 "--cas 6,6)\n",
                 methodStr);
      return 1;
    }
    try {
      std::tie(casOptions.nActiveElectrons, casOptions.nActiveOrbitals) =
          MCSCF::ParseActiveSpace(options.at("cas"));
      if (options.contains("active"))
        casOptions.activeOrbitals =
            MCSCF::ParseOrbitalList(options.at("active"));
      if (options.contains("root")) {
        casOptions.root = std::stoi(options.at("root"));
        if (casOptions.root < 0)
          throw std::invalid_argument("--root must not be negative");
      }
      if (options.contains("mcscf-conv")) {
        if (selectedMethod != MethodEnum::CASSCF)
          throw std::invalid_argument("--mcscf-conv only applies to CASSCF");
        const double tolerance = std::stod(options.at("mcscf-conv"));
        if (!(tolerance > 0.0))
          throw std::invalid_argument("--mcscf-conv must be positive");
        casOptions.energyTolerance = tolerance;
        casOptions.gradientTolerance = std::sqrt(tolerance) * 0.1;
      }
    } catch (const std::invalid_argument &e) {
      fmt::print(fg(fmt::color::crimson), "{}\n", e.what());
      return 1;
    } catch (const std::exception &) {
      fmt::print(fg(fmt::color::crimson),
                 "--root needs an integer and --mcscf-conv a number\n");
      return 1;
    }
    if (noStability && selectedMethod != MethodEnum::CASSCF) {
      fmt::print(fg(fmt::color::crimson),
                 "--no-stability only applies to CASSCF\n");
      return 1;
    }
    casOptions.stabilityCheck = !noStability;
  } else if (options.contains("cas") || options.contains("active") ||
             options.contains("root") || options.contains("mcscf-conv") ||
             noStability) {
    fmt::print(fg(fmt::color::crimson),
               "--cas, --active, --root, --mcscf-conv and --no-stability only "
               "apply to CASCI and CASSCF\n");
    return 1;
  }

  // Excited states and one-particle properties
  Driver::PropertyOptions properties;
  try {
    const bool excitedOptions = options.contains("nroots") ||
                                options.contains("emax") ||
                                options.contains("spin");
    if (excitedOptions && !Driver::IsExcitedStateMethod(selectedMethod))
      throw std::invalid_argument(
          "--nroots, --emax and --spin only apply to the excited state "
          "methods (CIS, CISD, FCI, CASCI, CASSCF and EOM_CCSD)");
    if (options.contains("nroots")) {
      properties.excited.nRoots = std::stoi(options.at("nroots"));
      if (properties.excited.nRoots < 1)
        throw std::invalid_argument("--nroots needs a positive integer");
    }
    if (options.contains("emax")) {
      properties.excited.emax_eV = std::stod(options.at("emax"));
      if (!(*properties.excited.emax_eV > 0.0))
        throw std::invalid_argument("--emax needs a positive energy in eV");
    }
    if (options.contains("spin")) {
      if (Driver::IsMCSCF(selectedMethod))
        throw std::invalid_argument(
            "The CASCI and CASSCF states have the multiplicity of the "
            "molecule (--multiplicity); --spin does not apply");
      const auto spin = Excited::ParseSpin(options.at("spin"));
      if (!spin)
        throw std::invalid_argument(
            "--spin must be singlet, triplet or both");
      properties.excited.spin = *spin;
    }

    const bool plotOptions =
        options.contains("plot") || options.contains("state") ||
        options.contains("grid-spacing") || options.contains("grid-padding") ||
        options.contains("orbitals") || options.contains("cube-dir") ||
        options.contains("properties");
    if (plotOptions && !Driver::SupportsDensity(selectedMethod))
      throw std::invalid_argument(fmt::format(
          "{} does not compute one-particle densities: --properties, --plot, "
          "--state, --grid-spacing, --grid-padding, --orbitals and --cube-dir "
          "do not apply",
          methodStr));
    if (options.contains("properties")) {
      std::string value = options.at("properties");
      boost::algorithm::to_lower(value);
      if (value != "on" && value != "off")
        throw std::invalid_argument("--properties must be on or off");
      properties.densities = value == "on";
    }
    if (options.contains("plot")) {
      std::vector<std::string> kinds;
      std::string list = options.at("plot");
      boost::algorithm::to_lower(list);
      boost::algorithm::split(kinds, list, boost::algorithm::is_any_of(","));
      for (const std::string &kind : kinds) {
        if (kind != "density" && kind != "diff" && kind != "spin" &&
            kind != "natorbs" && kind != "orbitals")
          throw std::invalid_argument(fmt::format(
              "--plot takes a comma separated list of density, diff, spin, "
              "natorbs and orbitals (not {})",
              kind));
        properties.plot.kinds.push_back(kind);
      }
    }
    if (options.contains("state"))
      properties.plot.state = options.at("state");
    if (options.contains("grid-spacing")) {
      properties.plot.spacing = std::stod(options.at("grid-spacing"));
      if (!(properties.plot.spacing > 0.0))
        throw std::invalid_argument("--grid-spacing must be positive (bohr)");
    }
    if (options.contains("grid-padding")) {
      properties.plot.padding = std::stod(options.at("grid-padding"));
      if (!(properties.plot.padding >= 0.0))
        throw std::invalid_argument(
            "--grid-padding must not be negative (bohr)");
    }
    if (options.contains("orbitals"))
      // 0-based from the parser, 1-based in the plot options
      for (const int k : MCSCF::ParseOrbitalList(options.at("orbitals")))
        properties.plot.orbitals.push_back(k + 1);
    if (options.contains("cube-dir"))
      properties.plot.directory = options.at("cube-dir");
    if (optimise && (excitedOptions || plotOptions))
      throw std::invalid_argument(
          "--opt cannot be combined with excited states or properties");
  } catch (const std::invalid_argument &e) {
    fmt::print(fg(fmt::color::crimson), "{}\n", e.what());
    return 1;
  } catch (const std::exception &) {
    fmt::print(fg(fmt::color::crimson),
               "--nroots needs an integer, --emax, --grid-spacing and "
               "--grid-padding numbers, and --orbitals a list such as "
               "4,5,7\n");
    return 1;
  }

  if (optimise) {
    if (selectedMethod == MethodEnum::CIS ||
        selectedMethod == MethodEnum::EOM_CCSD) {
      fmt::print(fg(fmt::color::crimson),
                 "--opt needs a ground state energy; CIS and EOM_CCSD give "
                 "excited states (optimise with CCSD)\n");
      return 1;
    }
    if (Driver::IsStochastic(selectedMethod)) {
      fmt::print(fg(fmt::color::crimson),
                 "--opt needs a deterministic method; the QMC energies are "
                 "stochastic\n");
      return 1;
    }
    fmt::print("    - Task = ");
    fmt::print(fg(fmt::color::green), "geometry optimisation (GDIIS, {})\n",
               Optimise::ConvergenceName(convergence));
  }
  if (preOptimise) {
    fmt::print("    - Pre-optimisation = ");
    fmt::print(fg(fmt::color::green), "UFF force field\n");
  }

  Integrals::LibInt::InitLibInt();

  Molecule mol;
  const char *moleculeName = nullptr;
  std::string xyzName;

  switch (selectedMol) {
  case MoleculeEnum::H2:
    mol = Molecule::GenerateHydrogenMolecule();
    moleculeName = "Hydrogen (H2)";
    break;
  case MoleculeEnum::LiH:
    mol = Molecule::GenerateLithiumHydrideMolecule();
    moleculeName = "Lithium Hydride (LiH)";
    break;
  case MoleculeEnum::H2O:
    mol = Molecule::GenerateWaterMolecule();
    moleculeName = "Water (H2O)";
    break;
  case MoleculeEnum::NH3:
    mol = Molecule::GenerateAmmoniaMolecule();
    moleculeName = "Ammonia (NH3)";
    break;
  case MoleculeEnum::He:
    mol = Molecule::GenerateHeliumAtom();
    moleculeName = "Helium atom (He)";
    break;
  case MoleculeEnum::Ne:
    mol = Molecule::GenerateNeonAtom();
    moleculeName = "Neon atom (Ne)";
    break;
  case MoleculeEnum::Ar:
    mol = Molecule::GenerateArgonAtom();
    moleculeName = "Argon atom (Ar)";
    break;
  case MoleculeEnum::Kr:
    mol = Molecule::GenerateKryptonAtom();
    moleculeName = "Krypton atom (Kr)";
    break;
  case MoleculeEnum::Xe:
    mol = Molecule::GenerateXenonAtom();
    moleculeName = "Xenon atom (Xe)";
    break;
  case MoleculeEnum::Ag:
    mol = Molecule::GenerateSilverAtom();
    moleculeName = "Silver atom (Ag)";
    break;
  case MoleculeEnum::AgH:
    mol = Molecule::GenerateSilverHydrideMolecule();
    moleculeName = "Silver Hydride (AgH)";
    break;
  case MoleculeEnum::XYZ:
    try {
      const IO::ReadResult read = IO::Read(xyzPath.string());
      for (const std::string &warning : read.warnings)
        fmt::print(fg(fmt::color::orange), "{}\n", warning);
      if (read.structures.size() > 1)
        fmt::print(fg(fmt::color::orange),
                   "{} has {} molecules; using the first\n",
                   xyzPath.filename().string(), read.structures.size());
      mol = read.structures.front().ToMolecule();
      // The file's charge and multiplicity, unless given on the command line
      // (the multiplicity only for the methods that take one)
      if (!options.contains("charge"))
        netCharge = mol.GetNetCharge();
      if (!options.contains("multiplicity") && mol.HasMultiplicity() &&
          Driver::SupportsMultiplicity(selectedMethod))
        multiplicity = mol.GetMultiplicity();
    } catch (const std::exception &e) {
      fmt::print(fg(fmt::color::crimson), "{}\n", e.what());
      return 1;
    }
    xyzName = xyzPath.stem().string();
    moleculeName = xyzName.c_str();
    break;
  }

  try {
    mol.SetNetCharge(netCharge);
    mol.SetMultiplicity(multiplicity);
    mol.ValidateSpin();
  } catch (const std::invalid_argument &e) {
    fmt::print(fg(fmt::color::crimson), "{}\n", e.what());
    return 1;
  }
  if (netCharge != 0 || multiplicity > 0) {
    fmt::print("    - Charge = ");
    fmt::print(fg(fmt::color::green), "{}\n", netCharge);
    fmt::print("    - Multiplicity = ");
    fmt::print(fg(fmt::color::green), "{}\n", mol.GetMultiplicity());
  }

  std::string cabsName;
  const char *cabsBasisSet = nullptr;
  if (selectedMethod == MethodEnum::MP2_F12_Fixed ||
      selectedMethod == MethodEnum::MP2_F12_Opt ||
      selectedMethod == MethodEnum::CCSD_F12b ||
      selectedMethod == MethodEnum::CCSD_QMC_MP2_F12) {
    if (options.contains("CABS")) {
      const BasisSetInfo *cabsInfo = BasisLibrary::Find(options.at("CABS"));
      if (!cabsInfo) {
        fmt::print(fg(fmt::color::crimson), "CABS basis set {} is invalid\n",
                   options.at("CABS"));
        return 1;
      }
      cabsName = cabsInfo->name;
    } else {
      cabsName = BasisLibrary::DefaultCABS(selectedBasisSet);
      if (cabsName.empty()) {
        fmt::print(fg(fmt::color::crimson),
                   "F12 method selected but no CABS basis set was specified "
                   "and {} has no default CABS. Use --CABS\n",
                   selectedBasisSet);
        return 1;
      }
    }
    fmt::print("    - CABS = ");
    fmt::print(fg(fmt::color::green), "{}{}\n", cabsName,
               options.contains("CABS") ? "" : " (default)");
    cabsBasisSet = cabsName.c_str();
  }

  fmt::print("\n\n");

  // Relax the geometry with the UFF force field first, so the calculation (or
  // the quantum optimisation) starts near a minimum
  if (preOptimise) {
    try {
      const ForceField::MinimiseResult relaxed =
          ForceField::MinimiseUFF(mol, {}, &std::cout);
      Optimise::WriteXYZ(std::cout, relaxed.geometry,
                         "UFF geometry (angstrom)");
      std::cout << '\n' << std::flush;
      if (!relaxed.Converged())
        fmt::print(fg(fmt::color::orange),
                   "The UFF relaxation did not converge; continuing from its "
                   "last geometry\n\n");
      mol = relaxed.geometry;
    } catch (const std::exception &e) {
      fmt::print(fg(fmt::color::crimson), "UFF pre-optimisation failed: {}\n",
                 e.what());
      Integrals::LibInt::CloseLibInt();
      return 1;
    }
  }

  // The methods throw on input they cannot treat (e.g. RHF of an odd number of
  // electrons)
  try {
  if (optimise) {
    const bool converged =
        Driver::OptimiseGeometry(selectedMethod, selectedBasisSet.c_str(),
                                 cabsBasisSet, mol, moleculeName, convergence,
                                 dhfOptions, active, ccOptions, casOptions);
    Integrals::LibInt::CloseLibInt();
    if (Profile::IsEnabled())
      fmt::print("\n{}", Profile::Report());
    return converged ? 0 : 1;
  }

  // What the method computed, for the properties and plots
  std::optional<Driver::Outcome> outcome;
  switch (selectedMethod) {
  case MethodEnum::RHF:
    outcome = Driver::RHF(selectedBasisSet.c_str(), mol, moleculeName,
                          properties);
    break;
  case MethodEnum::UHF:
    outcome = Driver::UHF(selectedBasisSet.c_str(), mol, moleculeName,
                          properties);
    break;
  case MethodEnum::DHF:
    Driver::DHF(selectedBasisSet.c_str(), mol, moleculeName, dhfOptions);
    break;
  case MethodEnum::DC_MP2:
  case MethodEnum::DC_CCSD:
  case MethodEnum::DC_CCSD_T:
    Driver::DiracCoulombCorrelated(selectedMethod, selectedBasisSet.c_str(), mol,
                                   moleculeName, dhfOptions, active);
    break;
  case MethodEnum::DFT:
    outcome = Driver::DFT(selectedBasisSet.c_str(), mol, moleculeName,
                          properties);
    break;
  case MethodEnum::MP2:
    outcome = Driver::MP2(selectedBasisSet.c_str(), mol, moleculeName,
                          properties);
    break;
  case MethodEnum::CCSD:
    outcome = Driver::CCSD(selectedBasisSet.c_str(), mol, moleculeName,
                           properties);
    break;
  case MethodEnum::EOM_CCSD:
    outcome = Driver::EOM_CCSD(selectedBasisSet.c_str(), mol, moleculeName,
                               properties);
    break;
  case MethodEnum::CCSD_T:
    Driver::CCSD_T(selectedBasisSet.c_str(), mol, moleculeName);
    break;
  case MethodEnum::CCSDT:
  case MethodEnum::CCSDT_Q:
    Driver::CCSDT(selectedBasisSet.c_str(), mol, moleculeName,
                  selectedMethod == MethodEnum::CCSDT_Q);
    break;
  case MethodEnum::CCSDTQ:
    Driver::CCSDTQ(selectedBasisSet.c_str(), mol, moleculeName);
    break;
  case MethodEnum::CC_N:
    Driver::GenericCC(selectedBasisSet.c_str(), mol, moleculeName, ccOptions);
    break;
  case MethodEnum::FCI:
    outcome = Driver::FCI(selectedBasisSet.c_str(), mol, moleculeName,
                          properties);
    break;
  case MethodEnum::CIS:
    outcome = Driver::CIS(selectedBasisSet.c_str(), mol, moleculeName,
                          properties);
    break;
  case MethodEnum::CISD:
    outcome = Driver::CISD(selectedBasisSet.c_str(), mol, moleculeName,
                           properties);
    break;
  case MethodEnum::CASCI:
  case MethodEnum::CASSCF:
    outcome = Driver::CAS(selectedMethod, selectedBasisSet.c_str(), mol,
                          moleculeName, casOptions, properties);
    break;
  case MethodEnum::FCIQMC:
    Driver::FCIQMC(selectedBasisSet.c_str(), mol, moleculeName, seed);
    break;
  case MethodEnum::CCQMC:
    Driver::CCQMC(selectedBasisSet.c_str(), mol, moleculeName, seed);
    break;
  case MethodEnum::MP2_F12_Fixed:
    Driver::MP2_F12_Fixed(selectedBasisSet.c_str(), cabsBasisSet, mol,
                          moleculeName);
    break;
  case MethodEnum::MP2_F12_Opt:
    Driver::MP2_F12_Optimise(selectedBasisSet.c_str(), cabsBasisSet, mol,
                             moleculeName);
    break;
  case MethodEnum::CCSD_F12b:
    Driver::CCSD_F12b(selectedBasisSet.c_str(), cabsBasisSet, mol,
                      moleculeName);
    break;
  case MethodEnum::CCSD_QMC_MP2_F12:
    Driver::CCSD_QMC_MP2_F12(selectedBasisSet.c_str(), cabsBasisSet, mol,
                             moleculeName, seed);
    break;
  }
  if (outcome) {
    // Cube files are named after the molecule and method
    std::string stem = selectedMol == MoleculeEnum::XYZ ? xyzName : moleculeStr;
    stem += "_" + methodStr;
    if (!Driver::ReportProperties(*outcome, mol, properties, stem)) {
      Integrals::LibInt::CloseLibInt();
      return 1;
    }
  }
  } catch (const std::exception &e) {
    fmt::print(fg(fmt::color::crimson), "The calculation failed: {}\n",
               e.what());
    Integrals::LibInt::CloseLibInt();
    return 1;
  }

  Integrals::LibInt::CloseLibInt();

  if (Profile::IsEnabled())
    fmt::print("\n{}", Profile::Report());

  return 0;
}
//
void PrintHelpDialog() {
  fmt::print("SCESS ");
  fmt::print(fmt::emphasis::italic,
             "[method] [molecule] [basis set] [additional options]\n");
  fmt::print("\n"
             "--- Available Theory Method Drivers ---\n");
  fmt::print(fg(fmt::color::green) | fmt::emphasis::bold, "    SCF\n");
  fmt::print(""
             "        - RHF = Restricted Hartree-Fock\n"
             "        - UHF = Unrestricted Hartree-Fock\n"
             "        - DFT = Kohn-Sham DFT (VWM + Slater-X)\n"
             "        - DHF = Four component Dirac-Hartree-Fock "
             "(Dirac-Coulomb, kinetically balanced)\n"
             "              Kramers-unrestricted, the relativistic UHF: "
             "open shells are allowed (also UDHF or DUHF)\n"
             "    \n");
  fmt::print(fg(fmt::color::teal) | fmt::emphasis::bold, "    MP\n");
  fmt::print(""
             "        - MP2 = Moller-Plesset Second Order \n"
             "\n");
  fmt::print(fg(fmt::color::violet) | fmt::emphasis::bold,
             "    Configuration Interaction\n");
  fmt::print(""
             "        - FCI = Full Configuration Interaction\n"
             "        - CIS = Configuration Interaction Singles: excited "
             "states of RHF (--nroots, --emax, --spin)\n"
             "        - CISD = Configuration Interaction Singles and Doubles "
             "(ground and excited states)\n"
             "\n");
  fmt::print(fg(fmt::color::deep_sky_blue) | fmt::emphasis::bold,
             "    Multireference (complete active space)\n");
  fmt::print(""
             "        - CASCI  = CI in an active space (--cas electrons,orbitals) "
             "of RHF orbitals\n"
             "                   (UHF natural orbitals for open shells)\n"
             "        - CASSCF = CASCI with the orbitals optimised as well "
             "(state-specific, any spin)\n"
             "\n");
  fmt::print(fg(fmt::color::red) | fmt::emphasis::bold,
             "    Coupled-Cluster\n");
  fmt::print(""
             "        - CCSD   = Coupled Cluster Singles and Doubles\n"
             "        - EOM_CCSD = Equation-of-motion CCSD excited states "
             "(spin orbitals; --nroots, --emax, --spin)\n"
             "        - CCSD_T = Coupled Cluster Singles and Doubles with "
             "perturbative triples\n"
             "        - CCSDT   = Coupled Cluster Singles, Doubles and Triples\n"
             "        - CCSDT_Q = CCSDT with perturbative quadruples ([Q] and "
             "(Q))\n"
             "        - CCSDTQ  = Coupled Cluster Singles, Doubles, Triples and "
             "Quadruples\n"
             "        - CC      = Coupled Cluster to any excitation level "
             "(--cc-level n, spin orbitals),\n"
             "                    with the perturbative (n+1) correction with "
             "--cc-pt\n"
             "\n");
  fmt::print(fg(fmt::color::gold) | fmt::emphasis::bold,
             "    Quantum Monte Carlo (QMC)\n");
  fmt::print(""
             "        - FCIQMC = Full-CI QMC\n"
             "        - CCQMC = Coupled-Cluster QMC\n"
             "\n");
  fmt::print(fg(fmt::color::silver) | fmt::emphasis::bold, "    F12\n");
  fmt::print(
      ""
      "        - MP2_F12_Fixed = MP2 F12 theory with the fixed amplitude "
      "approximation \n"
      "        - MP2_F12_Opt   = MP2 F12 theory with the optimised amplitudes\n"
      "        - CCSD_F12b     = CCSD-F12b with the 3C(FIX) ansatz\n"
      "\n");
  fmt::print(fg(fmt::color::orange) | fmt::emphasis::bold,
             "    Relativistic (Dirac-Coulomb, on a DHF reference)\n");
  fmt::print(""
             "        - DC_MP2    = Second order Moller-Plesset over the "
             "positive energy spinors\n"
             "        - DC_CCSD   = Coupled Cluster Singles and Doubles over "
             "the positive energy spinors\n"
             "        - DC_CCSD_T = DC-CCSD with perturbative triples\n"
             "\n");
  fmt::print(fg(fmt::color::crimson) | fmt::emphasis::bold, "    QMC + F12\n");
  fmt::print(
      ""
      "        - CCSD_QMC_MP2_F12 = CCSD-QMC with first-order T2' operator\n"
      "\n"
      "Note!\n"
      "    F12 theories use the --CABS option to choose the complementary "
      "auxiliary basis set.\n"
      "    Without it the OptRI set matching the orbital basis set is used "
      "where one exists\n"
      "    (e.g. cc-pVDZ-F12 -> cc-pVDZ-F12-OptRI, cc-pVDZ & aug-cc-pVDZ -> "
      "aug-cc-pVDZ-OptRI).\n"
      "\n");
  fmt::print(fmt::emphasis::bold, "    Geometry\n");
  fmt::print("        --opt    = Optimise the geometry (GDIIS) with the method "
             "rather than calculate one energy\n"
             "        --preopt = Relax the geometry with the UFF force field "
             "first (milliseconds), e.g. to give\n"
             "                   --opt a good starting point\n\n");
  fmt::print(fmt::emphasis::bold, "    Testing\n");
  fmt::print("        SCESS test     = Run the regression tests against "
             "reference energies\n"
             "        SCESS test uff = Run only the (fast) force field tests\n"
             "        SCESS test cas = Run only the CASCI / CASSCF tests\n"
             "        SCESS test structure = Run only the molecule editor's "
             "structure tests\n"
             "        SCESS test io = Run only the molecule file format tests\n\n");
  fmt::print("--- Available Molecules ---\n"
             "    - H2  = Hydrogen \n"
             "    - LiH = Lithium Hydride\n"
             "    - H2O = Water\n"
             "    - NH3 = Ammonia\n"
             "    Relativistic examples for DHF (all-electron basis sets: "
             "STO-3G or x2c-SVPall beyond Kr)\n"
             "    - He, Ne, Ar, Kr, Xe = Noble gas atoms\n"
             "    - Ag  = Silver atom (odd electron count)\n"
             "    - AgH = Silver Hydride\n"
             "    - Any molecule file, given as a path or the name of a file "
             "in Assets/Molecules\n"
             "      e.g. \"Hydrogen Bromide.xyz\": XYZ (.xyz), MDL Molfile and "
             "SD (.mol, .sdf), PDB (.pdb),\n"
             "      MOL2 (.mol2), CML (.cml), SMILES (.smi), Z-matrix (.zmat), "
             "Gaussian (.gjf, .com, .log),\n"
             "      ORCA (.inp, .out), Q-Chem (.qcin), NWChem (.nw) and "
             "Turbomole (coord). Its charge and\n"
             "      multiplicity are used unless --charge and --multiplicity "
             "are given\n"
             "    SCESS convert [in] [out] = Convert a molecule file to another "
             "format (from the extensions;\n"
             "      --method and --basis for the inputs of other programs, "
             "--record N for the Nth molecule)\n"
             "\n");

  if (SCESS::Res::AssetsFolder::Get().Init()) {
    fmt::print("--- Available Basis Sets ---\n");
    for (const std::string &family : SCESS::BasisLibrary::ListFamilies()) {
      fmt::print(fmt::emphasis::bold, "    {}{}\n", family,
                 family == SCESS::BasisLibrary::CABS_FAMILY
                     ? " (complementary auxiliary basis sets for --CABS)"
                     : "");
      for (const auto &info : SCESS::BasisLibrary::List()) {
        if (info.family != family)
          continue;
        fmt::print("        - ");
        fmt::print(fg(fmt::color::silver) | fmt::emphasis::italic, "{}\n",
                   info.name);
      }
    }
    fmt::print("\n");
  } else {
    fmt::print(fg(fmt::color::crimson),
               "Required assets directory could not be located to list "
               "avaliable basis sets\n");
  }

  fmt::print("--- Additional Options ---\n"
             "    --CABS = Sets the complementary auxiliary basis set for a "
             "F12 theory. Can be set to any of the available basis sets\n"
             "    Basis set names are case-insensitive and 6-31G* style names "
             "are accepted\n"
             "    --seed = Seeds the random numbers of a QMC method (the "
             "result is then the same on any number of threads)\n"
             "    --profile = Prints the wall time of each stage of the "
             "calculation and the peak memory at the end\n"
             "    --opt = Optimises the geometry with GDIIS instead of a "
             "single-point energy. RHF and UHF\n"
             "            use analytic gradients, the other methods central "
             "finite differences (not QMC)\n"
             "    --convergence = Convergence of --opt: loose, normal "
             "(default), tight or verytight\n"
             "    --nucleus = DHF nuclear model: point (default) or gaussian "
             "(Visscher-Dyall)\n"
             "    --ssss = DHF (SS|SS) integrals: on (default) or off\n"
             "    --qed-vp = DHF QED vacuum polarisation: off (default), "
             "uehling or uehling+wk (+ Wichmann-Kroll)\n"
             "    --qed-se = DHF QED self-energy: off (default), fg "
             "(Flambaum-Ginges radiative potential) or sty\n"
             "               (Shabaev-Tupitsyn-Yerokhin model QED "
             "operator)\n"
             "    --qed-relax = on (default): relax the DHF spinors with the "
             "QED potentials in the Fock matrix;\n"
             "                  off: first order (perturbative) QED energy "
             "of the DHF density only\n"
             "    --frozen = DC methods: number of core electrons (spinors) "
             "left uncorrelated\n"
             "    --vcut = DC methods: virtual spinors above this energy "
             "(hartrees) are left out\n"
             "    --charge = Net charge of the molecule (default 0)\n"
             "    --multiplicity = Spin multiplicity 2S + 1 for UHF, CASCI and "
             "CASSCF (default the lowest)\n"
             "    --cas = Active space of CASCI / CASSCF: electrons,orbitals, "
             "e.g. 6,6\n"
             "    --active = The active orbitals as 1-based numbers in the order "
             "of the starting orbitals,\n"
             "               e.g. 5,6,7,8 (default: those after the doubly "
             "occupied inactive orbitals)\n"
             "    --root = The state of CASCI / CASSCF: 0 (default) is the "
             "lowest of the multiplicity\n"
             "    --mcscf-conv = CASSCF energy convergence (default 1e-8; the "
             "orbital gradient to 0.1 sqrt of it)\n"
             "    --no-stability = CASSCF stops at a saddle point (e.g. kept "
             "by symmetry) instead of\n"
             "                     following the negative orbital Hessian "
             "curvature down to a minimum\n"
             "    --nroots = Excited state methods: the number of excited "
             "states of each spin\n"
             "    --emax = Excited state methods: every state up to this "
             "excitation energy (eV); with --nroots,\n"
             "             the lowest --nroots states below it\n"
             "    --spin = Excited state methods: singlet (default), triplet "
             "or both\n"
             "    --properties = on: one-particle densities, dipole moments "
             "and natural occupations\n"
             "    --plot = Cube files, a comma separated list of density, "
             "diff (minus the ground state),\n"
             "             spin (alpha - beta), natorbs (natural orbitals) and "
             "orbitals (canonical); implies --properties on\n"
             "    --state = The state to plot: S0 (the ground state, default), "
             "S1, T1, ...\n"
             "    --orbitals = The 1-based orbitals to plot, e.g. 4,5,6 "
             "(default: HOMO-2 to LUMO+2, or the\n"
             "                 fractionally occupied natural orbitals)\n"
             "    --grid-spacing = Cube grid spacing in bohr (default 0.2)\n"
             "    --grid-padding = Cube grid padding around the nuclei in bohr "
             "(default 4)\n"
             "    --cube-dir = Directory for the cube files (default the "
             "current directory)\n"
             "\n");
}
//
//
