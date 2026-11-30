// Tests of the excited state methods (Quantum/Excited and the excited states of
// the CI methods): "SCESS test excited"
#include <algorithm>
#include <array>
#include <cmath>
#include <sstream>
#include <string>
#include <random>
#include <vector>
#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <fmt/color.h>
#include <fmt/format.h>
//
#include "Quantum/Basis/BasisSet.h"
#include "Quantum/CI/CI.h"
#include "Quantum/CC/EOM_CCSD.h"
#include "Quantum/CI/CIStates.h"
#include "Quantum/Excited/CIS.h"
#include "Quantum/HF/HF.h"
#include "Quantum/Integrals/Integrals.h"
#include "Quantum/MCSCF/MCSCF.h"
#include "Quantum/Molecule.h"
#include "Quantum/Properties/Density.h"
#include "Quantum/Solvers/Davidson.h"
#include "Tests.h"

//
//
namespace SCESS::Tests {
//
//
namespace {
int gExcitedFailures = 0;
//
bool Check(bool pass, const std::string &label) {
  fmt::print(pass ? fg(fmt::color::green) : fg(fmt::color::crimson),
             "  [{}] {}\n", pass ? "PASS" : "FAIL", label);
  if (!pass)
    gExcitedFailures++;
  return pass;
}
//
bool CheckValue(const std::string &label, double value, double reference,
                double tolerance) {
  const double diff = std::abs(value - reference);
  return Check(diff <= tolerance,
               fmt::format("{}: {:.10f} (reference {:.10f}, |diff| = {:.1e}, "
                           "tolerance {:.0e})",
                           label, value, reference, diff, tolerance));
}
//
// Every value of a list against its reference, as one check
template <size_t N>
bool CheckList(const std::string &label, const std::vector<double> &values,
               const std::array<double, N> &reference, double tolerance) {
  if (values.size() < N)
    return Check(false, fmt::format("{}: {} values, {} expected", label,
                                    values.size(), N));
  double worst = 0.0;
  for (size_t k = 0; k < N; k++)
    worst = std::max(worst, std::abs(values[k] - reference[k]));
  return Check(worst <= tolerance,
               fmt::format("{} ({} values): max |diff| = {:.1e}, tolerance "
                           "{:.0e}",
                           label, N, worst, tolerance));
}
//
// PySCF 2.14.0, Scripts/verification/excited_check.py: TDA (CIS) of RHF of the
// built-in water molecule, the lowest 8 singlets and triplets
namespace Reference {
struct CISReference {
  const char *basis;
  std::array<double, 8> singlets, oscillator, triplets;
};
constexpr CISReference CIS_WATER[] = {
    {"sto-3g",
     {0.484948798647, 0.556872784065, 0.616579516505, 0.705309394846,
      0.811177667444, 1.069415008560, 1.477945286539, 1.511318301636},
     {0.003544498638, 0.000000000000, 0.077232700827, 0.059964418067,
      1.166653828492, 0.700583171862, 0.125859357780, 0.016683129252},
     {0.407751803572, 0.492458323034, 0.508175743922, 0.560025895454,
      0.664887709297, 0.744305402225, 1.281066366641, 1.399479121337}},
    {"6-31G",
     {0.346346485665, 0.417553417555, 0.436168292783, 0.512762294471,
      0.571086449747, 0.711697570161, 1.132000619794, 1.132613891193},
     {0.015057576126, 0.000000000000, 0.120665967240, 0.105771504006,
      0.471019048058, 0.304584239424, 0.066209007706, 0.000000000000},
     {0.311116221409, 0.377863533208, 0.394012207136, 0.443396298072,
      0.510544874002, 0.572190576086, 0.973702118793, 1.080399062417}},
    {"cc-pVDZ",
     {0.338818589291, 0.404080083004, 0.434935165575, 0.500716636191,
      0.554022702207, 0.675126767787, 0.847459550890, 0.918013721907},
     {0.028506706872, 0.000000000000, 0.107801509473, 0.094656238933,
      0.313748208149, 0.157152557086, 0.000000000000, 0.084672601552},
     {0.304864606205, 0.382666516928, 0.383353545117, 0.445183848527,
      0.504837606205, 0.560238537270, 0.832047641738, 0.876078059300}},
};
//
// FCI: PySCF direct_spin1 with fix_spin_ (singlets in M_s = 0, triplets in
// M_s = 1); natural occupations of the ground state and S1
struct FCIReference {
  const char *molecule, *basis;
  double E0;
  std::array<double, 4> singlets, oscillator, triplets;
  std::array<double, 3> groundNO, s1NO;
};
constexpr FCIReference FCI[] = {
    {"H2O", "sto-3g", -75.012502234311,
     {0.458019156548, 0.541391084783, 0.598299838484, 0.697510235797},
     {0.003227351648, 0.000000000000, 0.072488081419, 0.072720130392},
     {0.398262604198, 0.501901309957, 0.504148796714, 0.580097977248},
     {1.977065652142, 1.974052130412, 0.026476867153},
     {1.963270549411, 1.000000000000, 0.999094477870}},
    {"LiH", "6-31G", -7.998358363880,
     {0.120603683909, 0.158812371181, 0.158812371181, 0.259079844505},
     {0.090657468438, 0.268371917153, 0.268371917153, 0.020842848761},
     {0.103407824558, 0.147134378539, 0.147134378539, 0.217219219597},
     {1.999900993836, 1.956181491488, 0.039554045971},
     {1.999887997475, 1.355005292650, 0.642854253762}},
};
// MP2 (unrelaxed density, PySCF mp.MP2.make_rdm1) of H2O / cc-pVDZ
constexpr double MP2_WATER_DZ = -0.203984083900;
constexpr std::array<double, 10> MP2_WATER_DZ_NO = {
    1.999906444524, 1.987008970553, 1.974077039071, 1.970400478390,
    1.968409203229, 0.023090712393, 0.020917236261, 0.017341914580,
    0.010342780300, 0.005495919681};
constexpr double MP2_WATER_DZ_DIPOLE_Y = -8.0001503433e-01;
// CISD: PySCF ci.CISD (spin adapted, so singlets) with nroots; natural
// occupations of the ground state from the 4th
struct CISDReference {
  const char *basis;
  double E0;
  std::array<double, 4> singlets;
  std::array<double, 3> groundNO;
};
constexpr CISDReference CISD_WATER[] = {
    {"sto-3g", -75.011798472330,
     {0.479400340003, 0.563655517766, 0.613417489488, 0.708904668285},
     {1.978091427610, 1.975069194770, 0.025452627248}},
    {"6-31G", -76.114064791105,
     {0.380357424943, 0.461833502324, 0.471507858975, 0.558143061514},
     {1.975957118519, 1.972906746792, 0.023829252684}},
};
// CASCI(4,4) of H2O / 6-31G on RHF orbitals: PySCF mcscf.CASCI with
// fix_spin_ (singlets)
constexpr double CASCI_WATER_E0 = -75.985090610232;
constexpr std::array<double, 4> CASCI_WATER_OMEGA = {
    0.355292079775, 0.433105932562, 0.443878953730, 0.519440898123};
constexpr std::array<double, 4> CASCI_WATER_F = {
    0.016282834805, 0.000000000000, 0.159508647772, 0.190528652687};
constexpr std::array<double, 4> CASCI_WATER_S1_NO = {
    1.999086942107, 1.000000000000, 0.999331958515, 0.001581099378};
// CCSD (PySCF cc.CCSD with solve_lambda and make_rdm1) and EOM-EE-CCSD
// (eomee_ccsd_singlet / _triplet, koopmans=False; the spurious zero triplet
// root of PySCF left out)
struct CCSDReference {
  const char *basis;
  double E;
  std::array<double, 7> naturalOccupations;
  double dipoleY;
  std::array<double, 4> singlets;
  std::array<double, 3> triplets;
};
constexpr CCSDReference CCSD_WATER[] = {
    {"sto-3g", -75.012385842596,
     {1.999997749163, 1.998436599511, 1.998002742178, 1.977166884790,
      1.974184738920, 0.026380793230, 0.025830492208},
     -6.3511364563e-01,
     {0.456994044025, 0.541716884185, 0.598747538453, 0.699190119166},
     {0.397152440004, 0.501668063494, 0.505094517519}},
    {"6-31G", -76.119329445527,
     {1.999959643060, 1.988614815062, 1.981345630160, 1.972947552389,
      1.969726685126, 0.026794780722, 0.025371159535},
     -9.9203607768e-01,
     {0.308374410793, 0.392156800298, 0.401667379602, 0.491588271889},
     {0.281326199438, 0.363256770801, 0.374084904600}},
};
} // namespace Reference
//
// Random amplitudes, projected onto the antisymmetric M_s = 0 tensors
CC::EOM::Amplitudes RandomAmplitudes(const CC::EOM::Amplitudes &shape,
                                     std::mt19937 &rng) {
  std::uniform_real_distribution<double> uniform(-1.0, 1.0);
  CC::EOM::Amplitudes x = shape;
  for (auto &tensor : x)
    for (Eigen::Index k = 0; k < tensor.Size(); k++)
      tensor.Data()[k] = uniform(rng);
  CC::EOM::Project(x, 0);
  return x;
}
//
double Dot(const CC::EOM::Amplitudes &a, const CC::EOM::Amplitudes &b) {
  return a[0].Vector().dot(b[0].Vector()) + a[1].Vector().dot(b[1].Vector());
}
//
// The natural occupations (descending) of a spin-summed MO density
std::vector<double> NaturalOccupations(const Eigen::MatrixXd &gamma) {
  const Eigen::VectorXd n =
      Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd>(gamma).eigenvalues();
  std::vector<double> sorted(n.data(), n.data() + n.size());
  std::ranges::sort(sorted, std::greater<>());
  return sorted;
}
//
// Values from the first index of a list on
std::vector<double> From(const std::vector<double> &values, size_t first) {
  return {values.begin() + (std::ptrdiff_t)std::min(first, values.size()),
          values.end()};
}
//
std::vector<double> Omegas(const Excited::ExcitedStateSet &set,
                           int multiplicity) {
  std::vector<double> omegas;
  for (const Excited::ExcitedState &state : set.states)
    if (state.multiplicity == multiplicity)
      omegas.push_back(state.omega);
  return omegas;
}
//
std::vector<double> Oscillators(const Excited::ExcitedStateSet &set) {
  std::vector<double> f;
  for (const Excited::ExcitedState &state : set.states)
    if (state.multiplicity == 1)
      f.push_back(state.oscillatorStrength.value_or(-1.0));
  return f;
}
//
//
} // namespace
//
//
int RunExcitedTests() {
  gExcitedFailures = 0;
  const Molecule water = Molecule::GenerateWaterMolecule();

  for (const Reference::CISReference &ref : Reference::CIS_WATER) {
    fmt::print(fmt::emphasis::bold, "\n--- CIS H2O / {} ---\n", ref.basis);
    const BasisSet basis(ref.basis, water);
    Integrals::MolInts mints;
    std::stringstream console;
    const HF::HF_Wfn rhf =
        HF::RHF(water, basis, 1e-12, 100, &mints, nullptr, &console);
    const std::array<Eigen::MatrixXd, 3> mu = Integrals::DipoleIntegrals(basis);

    Excited::ExcitedStateOptions options;
    options.nRoots = 8;
    options.spin = Excited::Spin::Both;
    options.densities = true;
    options.residualTolerance = 1e-9;
    const Excited::ExcitedStateSet set =
        Excited::CIS(rhf, mints, &mu, options, nullptr, &console);
    CheckList("singlet excitation energies", Omegas(set, 1), ref.singlets,
              1e-7);
    CheckList("singlet oscillator strengths", Oscillators(set), ref.oscillator,
              1e-6);
    CheckList("triplet excitation energies", Omegas(set, 3), ref.triplets,
              1e-7);

    // State densities: N electrons, one electron moved
    const Excited::ExcitedState *s1 = set.Find("S1");
    if (Check(s1 && s1->gammaMO, "S1 has a density")) {
      CheckValue("S1 tr(gamma)", s1->gammaMO->trace(), 10.0, 1e-10);
      const Properties::OneParticleDensity d = Properties::FromMO(
          "S1", *s1->gammaMO, rhf.C_Alpha, mints.S);
      CheckValue("S1 natural occupations sum", d.natural.occupations.sum(),
                 10.0, 1e-10);
      // A singly excited singlet: two natural orbitals occupied about once
      const Eigen::VectorXd &n = d.natural.occupations;
      Check(n(3) > 1.9 && std::abs(n(4) - 1.0) < 0.1 &&
                std::abs(n(5) - 1.0) < 0.1 && n(6) < 0.1,
            fmt::format("S1 natural occupations 4-7: {:.4f} {:.4f} {:.4f} "
                        "{:.4f} (about 2, 1, 1, 0)",
                        n(3), n(4), n(5), n(6)));
    }
  }

  fmt::print(fmt::emphasis::bold,
             "\n--- CIS against determinant CIS (H2O / STO-3G) ---\n");
  {
    const BasisSet basis("sto-3g", water);
    Integrals::MolInts mints;
    std::stringstream console;
    const HF::HF_Wfn rhf =
        HF::RHF(water, basis, 1e-12, 100, &mints, nullptr, &console);
    Excited::ExcitedStateOptions options;
    options.nRoots = 10; // every state of both spins
    options.spin = Excited::Spin::Both;
    const Excited::ExcitedStateSet set =
        Excited::CIS(rhf, mints, nullptr, options, nullptr, &console);
    std::vector<double> adapted;
    for (const Excited::ExcitedState &state : set.states)
      adapted.push_back(state.energy);
    std::ranges::sort(adapted);

    // The M_s = 0 determinant space: the reference, then one singlet and
    // one (M_s = 0) triplet per spatial excitation
    const CI::CI_Wfn ci = CI::CI(rhf, mints, water.CalculateVnn(), 1);
    Check(ci.E_CI.size() == (Eigen::Index)adapted.size() + 1,
          fmt::format("determinant CIS has {} states ({} expected)",
                      ci.E_CI.size(), adapted.size() + 1));
    CheckValue("determinant CIS ground state = E(RHF)", ci.E_CI(0), rhf.E_HF,
               1e-9);
    double worst = 0.0;
    for (size_t k = 0; k < adapted.size() && k + 1 < (size_t)ci.E_CI.size();
         k++)
      worst = std::max(worst, std::abs(adapted[k] - ci.E_CI((Eigen::Index)k + 1)));
    CheckValue("max |spin-adapted - determinant CIS energy|", worst, 0.0, 1e-9);
  }

  fmt::print(fmt::emphasis::bold,
             "\n--- CIS Davidson and emax (H2O / cc-pVDZ) ---\n");
  {
    const BasisSet basis("cc-pVDZ", water);
    Integrals::MolInts mints;
    std::stringstream console;
    const HF::HF_Wfn rhf =
        HF::RHF(water, basis, 1e-12, 100, &mints, nullptr, &console);
    const Excited::CIS_Integrals ints =
        Excited::MakeCISIntegrals(mints.eri, rhf.C_Alpha, rhf.Ep_Alpha, 5);
    for (const bool singlet : {true, false}) {
      const Eigen::Index n = ints.Dimension();
      const Eigen::MatrixXd A =
          Excited::CISSigma(ints, singlet, Eigen::MatrixXd::Identity(n, n));
      CheckValue(fmt::format("{} A symmetric", singlet ? "singlet" : "triplet"),
                 (A - A.transpose()).norm(), 0.0, 1e-12);
      CheckValue(fmt::format("{} diagonal", singlet ? "singlet" : "triplet"),
                 (A.diagonal() - Excited::CISDiagonal(ints, singlet)).norm(),
                 0.0, 1e-12);
      const Eigen::VectorXd exact =
          Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd>(A).eigenvalues();
      // Davidson from the lowest diagonal elements
      const Eigen::VectorXd diagonal = Excited::CISDiagonal(ints, singlet);
      std::vector<Eigen::Index> order((size_t)n);
      for (Eigen::Index i = 0; i < n; i++)
        order[(size_t)i] = i;
      std::ranges::sort(order, [&](auto a, auto b) {
        return diagonal(a) < diagonal(b);
      });
      Eigen::MatrixXd guess = Eigen::MatrixXd::Zero(n, 10);
      for (Eigen::Index k = 0; k < 10; k++)
        guess(order[(size_t)k], k) = 1.0;
      Solvers::DavidsonOptions davidson;
      davidson.residualTolerance = 1e-8;
      const Solvers::DavidsonResult result = Solvers::SymmetricDavidson(
          [&](const Eigen::MatrixXd &x) {
            return Excited::CISSigma(ints, singlet, x);
          },
          diagonal, guess, 6, davidson);
      Check(result.converged, "Davidson converged");
      CheckValue(fmt::format("{} Davidson max |diff| of 6 roots",
                             singlet ? "singlet" : "triplet"),
                 (result.eigenvalues - exact.head(6)).cwiseAbs().maxCoeff(),
                 0.0, 1e-10);
    }

    // Every singlet below 12 eV: 9.22, 11.00 and 11.84 eV
    Excited::ExcitedStateOptions options;
    options.emax_eV = 12.0;
    const Excited::ExcitedStateSet set =
        Excited::CIS(rhf, mints, nullptr, options, nullptr, &console);
    Check(set.states.size() == 3,
          fmt::format("emax = 12 eV: {} singlets (3 expected)",
                      set.states.size()));
  }

  for (const Reference::FCIReference &ref : Reference::FCI) {
    fmt::print(fmt::emphasis::bold, "\n--- FCI states {} / {} ---\n",
               ref.molecule, ref.basis);
    const Molecule mol = std::string(ref.molecule) == "H2O"
                             ? Molecule::GenerateWaterMolecule()
                             : Molecule::GenerateLithiumHydrideMolecule();
    const BasisSet basis(ref.basis, mol);
    Integrals::MolInts mints;
    std::stringstream console;
    const HF::HF_Wfn rhf =
        HF::RHF(mol, basis, 1e-12, 100, &mints, nullptr, &console);
    const std::array<Eigen::MatrixXd, 3> mu = Integrals::DipoleIntegrals(basis);
    Excited::ExcitedStateOptions options;
    options.nRoots = 4;
    options.spin = Excited::Spin::Both;
    options.densities = true;
    options.residualTolerance = 1e-9;
    const CI::CIStates fci = CI::FullCIStates(rhf, mints, mol.CalculateVnn(),
                                              &mu, options, nullptr, &console);
    // SCESS and PySCF agree to a few 1e-8 for these basis sets (see the
    // FCI references of Tests.cpp); the internal comparison is the tight one
    CheckValue("E(FCI) ground state", fci.groundEnergy, ref.E0, 1e-7);
    CheckValue("E(FCI) = CI::CI ground state", fci.groundEnergy,
               CI::CI(rhf, mints, mol.CalculateVnn()).E_CI(0), 1e-9);
    CheckValue("ground state <S^2>", fci.groundSpinSquared, 0.0, 1e-8);
    CheckList("singlet excitation energies", Omegas(fci.states, 1),
              ref.singlets, 1e-7);
    CheckList("singlet oscillator strengths", Oscillators(fci.states),
              ref.oscillator, 1e-6);
    CheckList("triplet excitation energies", Omegas(fci.states, 3),
              ref.triplets, 1e-7);
    double worstS2 = 0.0;
    for (const Excited::ExcitedState &state : fci.states.states)
      worstS2 = std::max(worstS2, std::abs(state.spinSquared -
                                           (state.multiplicity == 1 ? 0.0 : 2.0)));
    CheckValue("max |<S^2> - S(S+1)| of the states", worstS2, 0.0, 1e-6);
    // Natural occupations, after the doubly occupied core (H2O: from the 4th)
    const size_t first = std::string(ref.molecule) == "H2O" ? 3 : 0;
    if (Check(fci.groundGamma.has_value(), "ground state density"))
      CheckList("ground state natural occupations",
                From(NaturalOccupations(*fci.groundGamma), first), ref.groundNO,
                1e-6);
    const Excited::ExcitedState *s1 = fci.states.Find("S1");
    if (Check(s1 && s1->gammaMO, "S1 density")) {
      CheckList("S1 natural occupations",
                From(NaturalOccupations(*s1->gammaMO), first), ref.s1NO, 1e-6);
      CheckValue("S1 tr(gamma)", s1->gammaMO->trace(),
                 (double)mol.GetNoElectrons(), 1e-10);
    }
    const Excited::ExcitedState *t1 = fci.states.Find("T1");
    if (Check(t1 && t1->spinGammaMO, "T1 (M_s = 1) spin density"))
      CheckValue("T1 tr(spin density) = 2 M_s", t1->spinGammaMO->trace(), 2.0,
                 1e-10);
  }

  fmt::print(fmt::emphasis::bold,
             "\n--- MP2 unrelaxed density (H2O / cc-pVDZ) ---\n");
  {
    const BasisSet basis("cc-pVDZ", water);
    Integrals::MolInts mints;
    std::stringstream console;
    const HF::HF_Wfn rhf =
        HF::RHF(water, basis, 1e-12, 100, &mints, nullptr, &console);
    const HF::MP2_Density mp2 = HF::MP2_RHF_UnrelaxedDensity(rhf, mints.eri);
    CheckValue("E(MP2)", mp2.E_MP2, Reference::MP2_WATER_DZ, 1e-9);
    CheckValue("E(MP2) = MP2_RHF_ClosedShellAO", mp2.E_MP2,
               HF::MP2_RHF_ClosedShellAO(rhf, mints.eri), 1e-10);
    CheckValue("tr(gamma)", mp2.gammaMO.trace(), 10.0, 1e-10);
    CheckList("natural occupations", NaturalOccupations(mp2.gammaMO),
              Reference::MP2_WATER_DZ_NO, 1e-7);
    const Properties::OneParticleDensity d =
        Properties::FromMO("MP2", mp2.gammaMO, rhf.C_Alpha, mints.S);
    const Eigen::Vector3d dipole = Properties::DipoleMoment(
        d.total, Integrals::DipoleIntegrals(basis), water);
    CheckValue("dipole y (au)", dipole.y(), Reference::MP2_WATER_DZ_DIPOLE_Y,
               1e-6);
  }

  for (const Reference::CISDReference &ref : Reference::CISD_WATER) {
    fmt::print(fmt::emphasis::bold, "\n--- CISD states H2O / {} ---\n",
               ref.basis);
    const BasisSet basis(ref.basis, water);
    Integrals::MolInts mints;
    std::stringstream console;
    const HF::HF_Wfn rhf =
        HF::RHF(water, basis, 1e-12, 100, &mints, nullptr, &console);
    const std::array<Eigen::MatrixXd, 3> mu = Integrals::DipoleIntegrals(basis);
    Excited::ExcitedStateOptions options;
    options.nRoots = 4;
    options.spin = Excited::Spin::Both;
    options.densities = true;
    options.residualTolerance = 1e-9;
    const CI::CIStates cisd = CI::TruncatedCIStates(
        rhf, mints, water.CalculateVnn(), 2, &mu, options, nullptr, &console);
    CheckValue("E(CISD) ground state", cisd.groundEnergy, ref.E0, 1e-7);
    CheckValue("E(CISD) = CI::CI(level 2) ground state", cisd.groundEnergy,
               CI::CI(rhf, mints, water.CalculateVnn(), 2).E_CI(0), 1e-9);
    CheckList("singlet excitation energies", Omegas(cisd.states, 1),
              ref.singlets, 1e-7);
    double worstS2 = std::abs(cisd.groundSpinSquared);
    for (const Excited::ExcitedState &state : cisd.states.states)
      worstS2 = std::max(worstS2, std::abs(state.spinSquared -
                                           (state.multiplicity == 1 ? 0.0 : 2.0)));
    CheckValue("max |<S^2> - S(S+1)| of the states", worstS2, 0.0, 1e-8);
    if (Check(cisd.groundGamma.has_value(), "ground state density")) {
      CheckList("ground state natural occupations",
                From(NaturalOccupations(*cisd.groundGamma), 3), ref.groundNO,
                1e-6);
      CheckValue("ground state tr(gamma)", cisd.groundGamma->trace(), 10.0,
                 1e-10);
    }
  }

  fmt::print(fmt::emphasis::bold,
             "\n--- Truncated CI at full excitation level = FCI (H2O / "
             "STO-3G) ---\n");
  {
    const BasisSet basis("sto-3g", water);
    Integrals::MolInts mints;
    std::stringstream console;
    const HF::HF_Wfn rhf =
        HF::RHF(water, basis, 1e-12, 100, &mints, nullptr, &console);
    const std::array<Eigen::MatrixXd, 3> mu = Integrals::DipoleIntegrals(basis);
    Excited::ExcitedStateOptions options;
    options.nRoots = 4;
    options.spin = Excited::Spin::Both;
    options.densities = true;
    options.residualTolerance = 1e-10;
    const CI::CIStates full = CI::TruncatedCIStates(
        rhf, mints, water.CalculateVnn(), 10, &mu, options, nullptr, &console);
    const CI::CIStates fci = CI::FullCIStates(rhf, mints, water.CalculateVnn(),
                                              &mu, options, nullptr, &console);
    CheckValue("ground state energy", full.groundEnergy, fci.groundEnergy,
               1e-10);
    double worstE = 0.0, worstF = 0.0, worstNO = 0.0;
    const bool sameStates = full.states.states.size() == fci.states.states.size();
    Check(sameStates, "the same number of states");
    for (size_t k = 0; sameStates && k < full.states.states.size(); k++) {
      const Excited::ExcitedState &a = full.states.states[k],
                                  &b = fci.states.states[k];
      worstE = std::max(worstE, std::abs(a.omega - b.omega));
      worstF = std::max(worstF, std::abs(a.oscillatorStrength.value_or(0.0) -
                                         b.oscillatorStrength.value_or(0.0)));
      const std::vector<double> na = NaturalOccupations(*a.gammaMO),
                                nb = NaturalOccupations(*b.gammaMO);
      for (size_t i = 0; i < na.size(); i++)
        worstNO = std::max(worstNO, std::abs(na[i] - nb[i]));
    }
    CheckValue("max |omega(determinants) - omega(strings)|", worstE, 0.0, 1e-9);
    CheckValue("max |f(determinants) - f(strings)|", worstF, 0.0, 1e-8);
    CheckValue("max |natural occupation difference| (determinant and string "
               "RDMs)",
               worstNO, 0.0, 1e-8);
    const std::vector<double> ga = NaturalOccupations(*full.groundGamma),
                              gb = NaturalOccupations(*fci.groundGamma);
    double worstGround = 0.0;
    for (size_t i = 0; i < ga.size(); i++)
      worstGround = std::max(worstGround, std::abs(ga[i] - gb[i]));
    CheckValue("ground state natural occupations (determinant and string RDMs)",
               worstGround, 0.0, 1e-9);
  }

  fmt::print(fmt::emphasis::bold, "\n--- CASCI(4,4) states (H2O / 6-31G) ---\n");
  {
    const BasisSet basis("6-31G", water);
    const Integrals::MolInts mints =
        Integrals::EvaluateMolecularIntegrals(basis, water.GetAtoms());
    const std::array<Eigen::MatrixXd, 3> mu = Integrals::DipoleIntegrals(basis);
    MCSCF::CASOptions cas;
    cas.nActiveElectrons = 4;
    cas.nActiveOrbitals = 4;
    std::stringstream console;
    const MCSCF::StartingOrbitals start =
        MCSCF::MakeStartingOrbitals(mints, water, cas, nullptr, &console);
    Excited::ExcitedStateOptions options;
    options.nRoots = 4;
    options.densities = true;
    options.residualTolerance = 1e-10;
    const MCSCF::CAS_Wfn casci =
        MCSCF::RunCAS(false, mints, water, start, cas, nullptr, &console);
    const MCSCF::CASStateSet states = MCSCF::CASStates(
        mints, casci, water.CalculateVnn(), &mu, options, cas, nullptr, &console);
    CheckValue("lowest state energy", states.groundEnergy,
               Reference::CASCI_WATER_E0, 1e-7);
    CheckValue("lowest state = CASCI root 0", states.groundEnergy, casci.energy,
               1e-9);
    CheckList("excitation energies", Omegas(states.states, 1),
              Reference::CASCI_WATER_OMEGA, 1e-7);
    CheckList("oscillator strengths", Oscillators(states.states),
              Reference::CASCI_WATER_F, 1e-6);
    const Excited::ExcitedState *s1 = states.states.Find("S1");
    if (Check(s1 && s1->gammaMO, "S1 density")) {
      // The active block (after the 3 inactive orbitals)
      const Eigen::MatrixXd active = s1->gammaMO->bottomRightCorner(4, 4);
      CheckList("S1 active natural occupations", NaturalOccupations(active),
                Reference::CASCI_WATER_S1_NO, 1e-6);
      CheckValue("S1 tr(gamma)", s1->gammaMO->trace(), 10.0, 1e-10);
    }

    // CASSCF: the states on its final orbitals, whose lowest root is the
    // CASSCF state
    const MCSCF::CAS_Wfn casscf =
        MCSCF::RunCAS(true, mints, water, start, cas, nullptr, &console);
    const MCSCF::CASStateSet scfStates = MCSCF::CASStates(
        mints, casscf, water.CalculateVnn(), &mu, options, cas, nullptr, &console);
    CheckValue("CASSCF: lowest state on the final orbitals = E(CASSCF)",
               scfStates.groundEnergy, casscf.energy, 1e-8);
    Check(scfStates.states.states.size() == 4,
          fmt::format("CASSCF: {} excited states (4 expected)",
                      scfStates.states.states.size()));
  }

  fmt::print(fmt::emphasis::bold,
             "\n--- CCSD Jacobian, Lambda and densities (H2O / STO-3G) ---\n");
  {
    const BasisSet basis("sto-3g", water);
    Integrals::MolInts mints;
    std::stringstream console;
    const HF::HF_Wfn rhf =
        HF::RHF(water, basis, 1e-12, 100, &mints, nullptr, &console);
    const CC::EOM::CCSDSystem cc =
        CC::EOM::PrepareCCSD(rhf, mints, nullptr, &console);
    const CC::EOM::Amplitudes residual = CC::EOM::Residual(cc, cc.t);
    CheckValue("|Omega(t)| at the converged amplitudes",
               std::sqrt(Dot(residual, residual)), 0.0, 1e-6);

    std::mt19937 rng(7);
    const CC::EOM::Amplitudes r = RandomAmplitudes(cc.t, rng),
                              l = RandomAmplitudes(cc.t, rng);
    // J r against the five-point derivative of Omega (exact for its quartic
    // dependence on t)
    const CC::EOM::Amplitudes Jr = CC::EOM::RightProduct(cc, r);
    auto Shifted = [&](double h) {
      CC::EOM::Amplitudes t = cc.t;
      for (int k = 0; k < 2; k++)
        t[(size_t)k].Vector() += h * r[(size_t)k].Vector();
      return CC::EOM::Residual(cc, t);
    };
    const double h = 1e-2;
    const auto m2 = Shifted(-2 * h), m1 = Shifted(-h), p1 = Shifted(h),
               p2 = Shifted(2 * h);
    double worst = 0.0, scale = 0.0;
    for (int k = 0; k < 2; k++) {
      const Eigen::VectorXd fd =
          (m2[(size_t)k].Vector() - 8.0 * m1[(size_t)k].Vector() +
           8.0 * p1[(size_t)k].Vector() - p2[(size_t)k].Vector()) /
          (12.0 * h);
      worst = std::max(worst, (fd - Jr[(size_t)k].Vector()).cwiseAbs().maxCoeff());
      scale = std::max(scale, fd.cwiseAbs().maxCoeff());
    }
    CheckValue("max |J r - dOmega/dt r| (relative)", worst / scale, 0.0, 1e-10);
    const double lJr = Dot(l, Jr), JTlr = Dot(CC::EOM::LeftProduct(cc, l), r);
    CheckValue("<l, J r> = <J^T l, r> (relative)", (lJr - JTlr) / std::abs(lJr),
               0.0, 1e-11);
  }

  for (const Reference::CCSDReference &ref : Reference::CCSD_WATER) {
    fmt::print(fmt::emphasis::bold, "\n--- CCSD and EOM-CCSD H2O / {} ---\n",
               ref.basis);
    const BasisSet basis(ref.basis, water);
    Integrals::MolInts mints;
    std::stringstream console;
    const HF::HF_Wfn rhf =
        HF::RHF(water, basis, 1e-12, 100, &mints, nullptr, &console);
    const std::array<Eigen::MatrixXd, 3> mu = Integrals::DipoleIntegrals(basis);
    Excited::ExcitedStateOptions options;
    options.nRoots = 4;
    options.spin = Excited::Spin::Both;
    options.densities = true;
    options.residualTolerance = 1e-7;
    const CC::EOM::CCSDStates eom = CC::EOM::EOM_EE_CCSD(
        rhf, mints, water.CalculateVnn(), &mu, options, nullptr, &console);
    CheckValue("E(CCSD)", eom.E_CCSD, ref.E, 1e-7);
    if (Check(eom.groundGamma.has_value(), "CCSD (Lambda) density")) {
      CheckList("CCSD natural occupations", NaturalOccupations(*eom.groundGamma),
                ref.naturalOccupations, 1e-6);
      const Properties::OneParticleDensity d =
          Properties::FromMO("CCSD", *eom.groundGamma, rhf.C_Alpha, mints.S);
      CheckValue("CCSD dipole y (au)",
                 Properties::DipoleMoment(d.total, mu, water).y(), ref.dipoleY,
                 1e-6);
    }
    CheckList("EOM-CCSD singlet excitation energies", Omegas(eom.states, 1),
              ref.singlets, 1e-6);
    CheckList("EOM-CCSD triplet excitation energies", Omegas(eom.states, 3),
              ref.triplets, 1e-6);
    double worstTrace = 0.0;
    for (const Excited::ExcitedState &state : eom.states.states)
      if (state.gammaMO)
        worstTrace = std::max(worstTrace, std::abs(state.gammaMO->trace() - 10.0));
    CheckValue("max |tr(gamma) - N| of the EOM states", worstTrace, 0.0, 1e-8);
  }

  fmt::print(fmt::emphasis::bold,
             "\n--- Two electrons: CCSD and EOM-CCSD = FCI (H2 / 6-31G**) ---\n");
  {
    const Molecule h2 = Molecule::GenerateHydrogenMolecule();
    const BasisSet basis("6-31G**", h2);
    Integrals::MolInts mints;
    std::stringstream console;
    const HF::HF_Wfn rhf =
        HF::RHF(h2, basis, 1e-12, 100, &mints, nullptr, &console);
    const std::array<Eigen::MatrixXd, 3> mu = Integrals::DipoleIntegrals(basis);
    Excited::ExcitedStateOptions options;
    options.nRoots = 3;
    options.spin = Excited::Spin::Both;
    options.densities = true;
    options.residualTolerance = 1e-9;
    const CC::EOM::CCSDStates eom = CC::EOM::EOM_EE_CCSD(
        rhf, mints, h2.CalculateVnn(), &mu, options, nullptr, &console);
    const CI::CIStates fci = CI::FullCIStates(rhf, mints, h2.CalculateVnn(),
                                              &mu, options, nullptr, &console);
    CheckValue("E(CCSD) = E(FCI)", eom.E_CCSD, fci.groundEnergy, 1e-9);
    CheckValue("CCSD density = FCI density",
               (*eom.groundGamma - *fci.groundGamma).cwiseAbs().maxCoeff(), 0.0,
               1e-8);
    const bool same = eom.states.states.size() == fci.states.states.size();
    Check(same, fmt::format("{} EOM-CCSD and {} FCI states",
                            eom.states.states.size(), fci.states.states.size()));
    double worstOmega = 0.0, worstGamma = 0.0, worstF = 0.0;
    for (size_t k = 0; same && k < eom.states.states.size(); k++) {
      const Excited::ExcitedState &a = eom.states.states[k],
                                  &b = fci.states.states[k];
      worstOmega = std::max(worstOmega, std::abs(a.omega - b.omega));
      if (a.gammaMO && b.gammaMO)
        worstGamma = std::max(worstGamma,
                              (*a.gammaMO - *b.gammaMO).cwiseAbs().maxCoeff());
      else
        worstGamma = 1.0;
      worstF = std::max(worstF, std::abs(a.oscillatorStrength.value_or(-1.0) -
                                         b.oscillatorStrength.value_or(-2.0)));
    }
    CheckValue("max |omega(EOM-CCSD) - omega(FCI)|", worstOmega, 0.0, 1e-8);
    CheckValue("max |gamma(EOM-CCSD) - gamma(FCI)| of the states", worstGamma,
               0.0, 1e-7);
    CheckValue("max |f(EOM-CCSD) - f(FCI)|", worstF, 0.0, 1e-7);
  }

  if (gExcitedFailures == 0)
    fmt::print(fg(fmt::color::green), "\nAll excited state tests passed\n");
  else
    fmt::print(fg(fmt::color::crimson), "\n{} excited state test(s) FAILED\n",
               gExcitedFailures);
  return gExcitedFailures;
}
//
//
} // namespace SCESS::Tests
