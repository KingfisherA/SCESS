#include <iostream>
#include <numbers>
#include <string>

#include "Resources/AssetFolder.h"
#include <fmt/color.h>
#include <fmt/format.h>

#include "Dahlia/Utilities/Memory.h"
#include "Quantum/Basis/BasisSet.h"
#include "Quantum/Basis/CGF.h"
#include "Quantum/CC/CC.h"
#include "Quantum/CI/CI.h"
#include "Quantum/CI/StringCI.h"
#include "Quantum/MCSCF/MCSCF.h"
#include "Quantum/CC/DiracCC.h"
#include "Quantum/CC/Generic/GenericCC.h"
#include "Quantum/DFT/DFT.h"
#include "Quantum/ForceField/Minimiser.h"
#include "Quantum/ForceField/UFF.h"
#include "Quantum/F12/F12.h"
#include "Quantum/F12_QMC/F12_QMC.h"
#include "Quantum/HF/DHF.h"
#include "Quantum/HF/QED/QED.h"
#include "Quantum/HF/QED/QEDHydrogenic.h"
#include "Quantum/HF/QED/QEDRadial.h"
#include "Quantum/HF/QED/QEDSTYData.h"
#include "Quantum/HF/SpinorGrid.h"
#include "Quantum/Integrals/Grid/MolGrid.h"
#include "Quantum/HF/HF.h"
#include "Quantum/Integrals/IntegralTransforms.h"
#include "Quantum/Integrals/IntegralsF12.h"
#include "Quantum/Integrals/IntegralsLibCint.h"
#include "Quantum/Integrals/IntegralsCint.h"
#include "Quantum/Molecule.h"
#include "Quantum/Structure/Structure.h"
#include "Tests.h"
#include "Quantum/Optimise/GDIIS.h"
#include "Quantum/Optimise/Gradients.h"
#include "Quantum/QMC/QMC.h"
#include "Tensor/TensorEinsum.h"
#include "Tensor/TensorOperations.h"
#include "Utilities/Utilities.h"

//
//
namespace SCESS::Tests {
//
//
// Reference energies (hartrees) for the built-in geometries. Unless noted they
// are from PySCF 2.14; small differences (< 1e-6) are expected for water as
// PySCF stores the STO-3G coefficients to fewer significant figures.
namespace Reference {
// H2 / STO-3G
constexpr double H2_RHF = -1.1175058851;
constexpr double H2_MP2 = -0.0125038087;
constexpr double H2_CCSD = -0.0193419373;
constexpr double H2_FCI = -1.1368478224;
// H2O / STO-3G
constexpr double H2O_RHF = -74.9629832288;
constexpr double H2O_MP2 = -0.0355225667;
constexpr double H2O_CCSD = -0.0494026324;
constexpr double H2O_T = -0.0000673499;
constexpr double H2O_FCI = -75.0125022529;
// LDA (Slater + VWN5) on a converged grid
constexpr double H2O_LDA = -74.7319604693;
// H2O / cc-pVDZ with solid harmonic d functions and H2O / 6-31G, from
// Scripts/verification/spherical_check.py (PySCF with SCESS's basis set files)
constexpr double H2O_DZ_RHF = -76.0267859418;
constexpr double H2O_DZ_MP2 = -0.2039840885;
constexpr double H2O_DZ_CCSD = -0.2133077024;
constexpr double H2O_DZ_T = -0.0030574132;
constexpr double H2O_DZ_LDA = -75.8546697669;
constexpr double H2O_631G_RHF = -75.9839769556;
constexpr double H2O_631G_CISD = -76.1140647850;
constexpr double H2O_631G_FCI = -76.1208485488;
// Closed-shell CCSDT, [Q], (Q) and CCSDTQ correlation energies from
// Scripts/verification/ccsdt_check.py (PySCF's rccsdt_highm, rccsdt_q and
// rccsdtq_highm with SCESS's basis set files)
constexpr double H2O_CCSDT = -0.0494958092;
constexpr double H2O_Q_BRACKET = -0.0000152557;
constexpr double H2O_Q = -0.0000156981;
constexpr double H2O_CCSDTQ = -0.0495190250;
constexpr double H2O_631G_CCSDT = -0.1364298132;
constexpr double H2O_631G_Q_BRACKET = -0.0004479662;
constexpr double H2O_631G_Q = -0.0004559532;
constexpr double H2O_631G_CCSDTQ = -0.1368601996;
constexpr double H2O_DZ_CCSDT = -0.2165249264;
constexpr double H2O_DZ_Q_BRACKET = -0.0004393094;
constexpr double H2O_DZ_Q = -0.0004870089;
// He / def2-TZVP
constexpr double He_RHF = -2.8598954257;
constexpr double He_FCI = -2.8929575257;
// H2 / STO-3G with the cc-pVDZ CABS. From the independent NumPy MP2-F12
// implementation in Scripts/verification/mp2f12_port.py: the Slater-type
// geminal integrals are a converged quadrature of Gaussian ones built from
// PySCF range-separated ERIs (independent of libcint's int2e_stg/int2e_yp).
constexpr double H2_CABS_SINGLES = -0.0099723;
constexpr double H2_MP2_F12_FIXED = -0.0220842983;
constexpr double H2_MP2_F12_OPT = -0.0214802001;
// H2 / STO-3G CCSD-F12b with the cc-pVDZ CABS. From PySCF's RCCSD with the
// geminal couplings added in Scripts/verification/ccsdf12b_check.py
constexpr double H2_CCSD_F12B_CCSD = -0.0157604382;
constexpr double H2_CCSD_F12B_COUPLING = 0.0007888579;
// H2O / STO-3G CCSD-F12b with the cc-pVDZ CABS, also from ccsdf12b_check.py
constexpr double H2O_CCSD_F12B_CCSD = -0.0430341001;
constexpr double H2O_CCSD_F12B_COUPLING = 0.0009272400;
constexpr double H2O_CCSD_F12B_F12 = -0.3006502782;
// Nuclear gradients (Eh/bohr, x and y of the first H; the molecule is planar
// and symmetric) and minima, from Scripts/verification/geomopt_check.py
// (PySCF analytic gradients minimised with SciPy's BFGS)
constexpr double H2O_RHF_GRAD_HX = -0.0239797779;
constexpr double H2O_RHF_GRAD_HY = 0.0309369164;
constexpr double H2O_DZ_RHF_GRAD_HX = 0.0101831988;
constexpr double H2O_DZ_RHF_GRAD_HY = -0.0073086125;
// Distorted methyl radical / 6-31G UHF (see the geometry below): x on the
// first H and y on C
constexpr double CH3_UHF_GRAD_HX = 0.0093768341;
constexpr double CH3_UHF_GRAD_CY = -0.0241226474;
constexpr double H2O_RHF_MIN = -74.9659012173;
constexpr double H2O_RHF_MIN_R = 0.989409;    // angstrom
constexpr double H2O_RHF_MIN_ANGLE = 100.0269; // degrees
constexpr double CH3_UHF_MIN = -39.5466636333;
constexpr double CH3_UHF_MIN_R = 1.071648;
constexpr double H2O_MP2_MIN = -75.0061363372;
// Four component Dirac-Hartree-Fock (Dirac-Coulomb, point nucleus unless
// stated), from Scripts/verification/dhf_check.py (PySCF's scf.DHF with
// SCESS's basis set files and speed of light)
constexpr double H_DZ_DHF = -0.4992847539;
constexpr double H2O_DZ_DHF = -76.0815881119;
constexpr double H2O_DZ_DHF_NO_SSSS = -76.0815924654;
constexpr double HBr_STO3G_DHF = -2571.5957198555;
constexpr double Kr_DZ_DHF_GAUSSIAN = 0.0;
// Below the DHF limit of Xe (about -7446.9): the contracted basis contracts the
// kinetically balanced small component too. PySCF gives the same energy.
constexpr double Xe_X2C_DHF_NO_SSSS = -7536.5722512851;
// Dirac-Coulomb correlation energies, from Scripts/verification/dc_check.py
// (PySCF's GCCSD and gccsd_t on the DHF spinor integrals)
constexpr double H2O_DZ_DC_MP2 = -0.2040170758;
constexpr double H2O_DZ_DC_CCSD = -0.2133398667;
constexpr double H2O_DZ_DC_T = -0.0030612818;
// Without (SS|SS), 2 frozen core electrons and virtual spinors below 2 Eh
constexpr double H2O_DZ_DC_FC_MP2 = -0.1316428566;
constexpr double H2O_DZ_DC_FC_CCSD = -0.1378476933;
constexpr double H2O_DZ_DC_FC_T = -0.0016964605;
// Ar / x2c-SVPall with 10 frozen core electrons
constexpr double Ar_X2C_DC_MP2 = -0.1412596087;
constexpr double Ar_X2C_DC_CCSD = -0.1525711670;
constexpr double Ar_X2C_DC_T = -0.0007091687;
// Open shell Li / cc-pVDZ (2s^1): Kramers-unrestricted DHF, the relativistic
// analogue of UHF, and the DC methods on it
constexpr double Li_DZ_DHF = -7.4332232399;
constexpr double Li_DZ_DC_MP2 = -0.0001921519;
constexpr double Li_DZ_DC_CCSD = -0.0002160742;
constexpr double Li_DZ_DC_T = -0.0000002359;
// Frobenius norms of the raw libcint spinor integrals of H2O / cc-pVDZ (no
// factors of c), also from dhf_check.py
constexpr double H2O_DZ_NORM_OVLP = 9.847740491614;
constexpr double H2O_DZ_NORM_SPSP = 95.257907467644;
constexpr double H2O_DZ_NORM_NUC = 114.482293376656;
constexpr double H2O_DZ_NORM_SPNUCSP = 5658.852073435279;
constexpr double H2O_DZ_NORM_LLLL = 56.378122801839;
constexpr double H2O_DZ_NORM_SSLL = 926.134689646039;
constexpr double H2O_DZ_NORM_SSSS = 38738.524920606862;
// CASCI / CASSCF from Scripts/verification/casscf_check.py (PySCF 2.14
// mcscf; the geometries in bohr through ANGSTROM_2_BOHR). Open-shell CASSCF
// starts from ROHF in PySCF and from UHF natural orbitals in SCESS, which
// converge to the same state.
constexpr double H2O_631G_CASCI_4_4 = -75.9850906028;
constexpr double H2O_631G_CASCI_4_4_ROOT1 = -75.6297985552;
constexpr double H2O_631G_CASSCF_4_4 = -76.0370186876;
// N2 / cc-pVDZ at 2.0 Angstrom
constexpr double N2_DZ_CASSCF_6_6 = -108.7896614216;
// O2 / cc-pVDZ triplet at 1.2075 Angstrom; CASSCF(2,2) of the two pi_g
// orbitals is the single high-spin determinant, i.e. ROHF
constexpr double O2_DZ_ROHF = -149.6080844831;
constexpr double O2_DZ_CASSCF_8_6 = -149.7086731933;
// O2 / STO-3G triplet full CI (M_s = 1)
constexpr double O2_STO3G_FCI_TRIPLET = -147.7440354424;
// DHF QED regression values (SCESS, Gaussian nucleus, (SS|SS) included;
// the physics is checked against the published tables in RunQEDTests). Xe /
// x2c-SVPall: first order energies of the DHF density and the relaxed energies.
constexpr double Xe_X2C_QED_E1_UEHLING = -1.0555359408;
constexpr double Xe_X2C_QED_E1_WK = 0.0204389294;
constexpr double Xe_X2C_QED_E1_FG = 8.2040304293;
constexpr double Xe_X2C_QED_E1_STY = 2.8122515159;
constexpr double Xe_X2C_DHF_QED_UEHLING_WK_STY = -7534.1377758725;
// HBr / x2c-SVPall (1.414 Angstrom), Uehling + Flambaum-Ginges, relaxed
constexpr double HBr_X2C_DHF_QED_UEHLING_FG = -2603.6266029083;
constexpr double HBr_X2C_DC_MP2_QED_UEHLING_FG = -0.2802805190;
} // namespace Reference
//
static int gFailures = 0;
//
// Compare an energy against its reference and report the result
static bool CheckEnergy(const char *label, double value, double reference,
                        double tolerance) {
  const double diff = std::abs(value - reference);
  const bool pass = diff <= tolerance;
  fmt::print(pass ? fg(fmt::color::green) : fg(fmt::color::crimson),
             "  [{}] {}: {:.10f} (reference {:.10f}, |diff| = {:.2e}, "
             "tolerance {:.0e})\n",
             pass ? "PASS" : "FAIL", label, value, reference, diff, tolerance);
  if (!pass)
    gFailures++;
  return pass;
}
//
void ProfileMolInts() {
  Molecule water = Molecule::GenerateWaterMolecule();
  BasisSet basisSet("sto-3g", water);

  const Integrals::Cint::Basis basis(basisSet.GetShells(), water.GetAtoms());
  const Integrals::Cint::TwoElectronEvaluator eri(
      basis, Integrals::Cint::TwoElectron::Coulomb);
  std::vector<double> cache(eri.CacheSize());
  const int nShells = basis.NumShells();
  const Eigen::Index maxSize = basis.NumFunctions();
  std::vector<double> out(maxSize * maxSize * maxSize * maxSize);
  long nInts = 1000000 / (nShells * nShells * nShells * nShells);
  auto tp1 = std::chrono::high_resolution_clock::now();
  for (long i = 0; i < nInts; i++)
    for (int s1 = 0; s1 < nShells; s1++)
      for (int s2 = 0; s2 < nShells; s2++)
        for (int s3 = 0; s3 < nShells; s3++)
          for (int s4 = 0; s4 < nShells; s4++)
            eri.Compute(s1, s2, s3, s4, out.data(), cache.data());
  auto tp2 = std::chrono::high_resolution_clock::now();

  long timeDifference =
      std::chrono::duration_cast<std::chrono::microseconds>(tp2 - tp1).count();
  std::cout << "Time to evaluate 1E6 molecular integrals: " << timeDifference
            << '\n';
}
//
void TestMolecularInts() {
  Molecule hydrogenMolecule = Molecule::GenerateHydrogenMolecule();
  BasisSet basisSet("sto-3g", hydrogenMolecule);

  Integrals::MolInts ints = Integrals::EvaluateMolecularIntegrals(
      basisSet, hydrogenMolecule.GetAtoms());

  const PGF &pgf1 = basisSet.GetCGFs()[0].Get(0);

  std::vector<double> Bx, By, Bz;
  double primIntegral = Integrals::ERI_PGF(pgf1, pgf1, pgf1, pgf1, Bx, By, Bz);

  double val = boost::math::tgamma_lower(0.5, 1E-8);

  double boys = Integrals::Utils::BoysFunc(0, 0);

  std::cout << "--- Hydrogen molecular integrals ---\n";
  std::cout << "--- < ij | 1/r12 | kl > ---\n";
  Utilities::PrintTensor(ints.eri);

  std::cin.get();
}
//
void TestDFT() {
  std::cout << "--- Performing DFT Calculation on water ---\n";

  constexpr const char *BASIS_SET_NAME = "sto-3g";

  Molecule waterMolecule = Molecule::GenerateWaterMolecule();
  BasisSet basisSet(BASIS_SET_NAME, waterMolecule);

  std::stringstream console;
  DFT::KS_Wfn ksWavefunction =
      DFT::KS_DFT(waterMolecule, basisSet, Quadrature::MolGrid::MEDIUM_RES,
                  nullptr, &console);
  std::cout << console.str() << '\n';
  CheckEnergy("E(LDA)", ksWavefunction.E_KS, Reference::H2O_LDA, 1e-5);

  std::cout << "Press any key to continue..\n";
  std::cin.get();
}
//
void TestCoupledCluster() {
  std::cout << "---Performing CCSD Calculation on Hydrogen---\n";

  constexpr const char *BASIS_SET_NAME = "sto-3g";

  Molecule hydrogenMolecule = Molecule::GenerateHydrogenMolecule();
  BasisSet basisSet(BASIS_SET_NAME, hydrogenMolecule);

  Integrals::MolInts mints;

  std::stringstream ss;
  HF::HF_Wfn rhfWfn =
      HF::RHF(hydrogenMolecule, basisSet, 1e-10, 100, &mints, nullptr, &ss);
  std::cout << ss.str();
  ss.clear();
  ss.str("");

  CC::CCSD_Wfn ccsdWfn = CC::CCSD(rhfWfn, mints, nullptr, &ss);

  std::cout << ss.str() << '\n';

  std::cout << "\n\nE(CCSD Correlation) = " << ccsdWfn.E_CCSD << '\n';
  std::cout << "E(Total) = " << ccsdWfn.E_CCSD + rhfWfn.E_HF << '\n';
  // CCSD is exact for two electrons
  CheckEnergy("E(CCSD correlation)", ccsdWfn.E_CCSD, Reference::H2_CCSD, 1e-6);
  std::cout << "Press any key to continue..\n";
  std::cin.get();
}
//
void TestCCSD_T() {
  std::cout << "---Performing CCSD(T) Calculation on Water---\n";

  constexpr const char *BASIS_SET_NAME = "sto-3g";

  Molecule waterMolecule = Molecule::GenerateWaterMolecule();
  BasisSet basisSet(BASIS_SET_NAME, waterMolecule);

  Integrals::MolInts mints;

  std::stringstream ss;
  HF::HF_Wfn rhfWfn =
      HF::RHF(waterMolecule, basisSet, 1e-10, 100, &mints, nullptr, &ss);
  std::cout << ss.str();
  ss.clear();
  ss.str("");

  CC::CCSD_Wfn ccsdWfn = CC::CCSD_T(rhfWfn, mints, nullptr, &ss);

  std::cout << ss.str() << '\n';

  std::cout << "\n\nE(CCSD(T) Correlation) = " << ccsdWfn.E_CCSD + ccsdWfn.E_T
            << '\n';
  std::cout << "E(Total) = " << ccsdWfn.E_CCSD + ccsdWfn.E_T + rhfWfn.E_HF
            << '\n';
  CheckEnergy("E(CCSD correlation)", ccsdWfn.E_CCSD, Reference::H2O_CCSD,
              1e-6);
  CheckEnergy("E(T)", ccsdWfn.E_T, Reference::H2O_T, 1e-7);
  std::cout << "Press any key to continue..\n";
  std::cin.get();
}
//
void TestFullCI() {
  std::cout << "---Performing Full CI Calculation on Hydrogen ---\n";

  constexpr const char *BASIS_SET_NAME = "sto-3g";

  Molecule hydrogenMolecule = Molecule::GenerateHydrogenMolecule();
  BasisSet basisSet(BASIS_SET_NAME, hydrogenMolecule);

  Integrals::MolInts mints;
  std::stringstream ss;
  HF::HF_Wfn rhfWfn =
      HF::RHF(hydrogenMolecule, basisSet, 1e-05, 100, &mints, nullptr, &ss);
  HF::MP2_RHF_ClosedShellAO(rhfWfn, mints.eri, nullptr, &ss);

  std::cout << ss.str();
  ss.clear();
  ss.str("");

  CI::CI_Wfn ciWfn =
      CI::CI(rhfWfn, mints, hydrogenMolecule.CalculateVnn(), -1, nullptr, &ss);
  std::cout << ss.str();
  ss.clear();
  ss.str("");
  CheckEnergy("E(FCI)", ciWfn.E_CI(0), Reference::H2_FCI, 1e-8);

  std::cout << "Press any key to continue..\n";
  std::cin.get();
}
//
void TestFCIQMC() {
  std::cout << "Performing FCI calculation on hydrogen diatomic\n";

  constexpr const char *BASIS_SET_NAME = "sto-3g";
  Molecule hydrogenMolecule = Molecule::GenerateHydrogenMolecule();
  BasisSet basisSet(BASIS_SET_NAME, hydrogenMolecule);

  Integrals::MolInts mints;
  std::stringstream ss;
  HF::HF_Wfn rhfWfn =
      HF::RHF(hydrogenMolecule, basisSet, 1e-05, 100, &mints, nullptr, &ss);

  std::cout << ss.str() << '\n';

  double energy = QMC::FCI::FCIQMC(
      rhfWfn, mints, hydrogenMolecule.CalculateVnn(), nullptr, &ss);
  std::cout << ss.str() << '\n';
  // Stochastic; only a loose check
  CheckEnergy("E(FCIQMC)", energy, Reference::H2_FCI, 5e-3);

  std::cout << "Press any key to continue..\n";
  std::cin.get();
}
//
void TestCCQMC() {
  std::cout << "Performing CC calculation on hydrogen diatomic\n";

  constexpr const char *BASIS_SET_NAME = "sto-3g";
  Molecule hydrogenMolecule = Molecule::GenerateHydrogenMolecule();
  BasisSet basisSet(BASIS_SET_NAME, hydrogenMolecule);

  Integrals::MolInts mints;
  std::stringstream ss;
  HF::HF_Wfn rhfWfn =
      HF::RHF(hydrogenMolecule, basisSet, 1e-05, 100, &mints, nullptr, &ss);

  std::cout << ss.str() << '\n';

  double energy = QMC::CC::CCQMC(rhfWfn, mints);

  std::cout << "Final CC energy: " << energy << " hartrees\n";
  // Stochastic; only a loose check. CC is exact for two electrons
  CheckEnergy("E(CCQMC)", energy, Reference::H2_FCI, 5e-3);
  std::cout << "Press any key to continue..\n";
  std::cin.get();
}
//
void TestHelium() {
  constexpr const char *BASIS_SET_NAME = "def2-TZVP";
  std::cout << "Performing calculation on helium in a" << BASIS_SET_NAME
            << " basis set\n";

  Molecule heliumMolecule;
  heliumMolecule.AddAtom(Atom("He", 2, {0, 0, 0}));
  BasisSet basisSet(BASIS_SET_NAME, heliumMolecule);

  Integrals::MolInts mints;
  std::stringstream ss;
  HF::HF_Wfn rhfWfn =
      HF::RHF(heliumMolecule, basisSet, 1e-10, 100, &mints, nullptr, &ss);

  std::cout << ss.str() << '\n';
  ss.str("");
  ss.clear();

  CI::CI_Wfn ciWfn = CI::CI(rhfWfn, mints, 0.0, -1, nullptr, &ss);

  std::cout << ss.str() << '\n';
  CheckEnergy("E(RHF)", rhfWfn.E_HF, Reference::He_RHF, 1e-6);
  CheckEnergy("E(FCI)", ciWfn.E_CI(0), Reference::He_FCI, 1e-6);

  std::cout << "Press any key to continue..\n";
  std::cin.get();
}
//
void TestF12Integrals() {
  constexpr const char *BASIS_SET_NAME = "sto-3g";
  constexpr const char *CABS_BASIS_SET_NAME = "cc-pVDZ";
  Molecule hydrogenMolecule = Molecule::GenerateHydrogenMolecule();

  const F12::F12Calculation calc = F12::PrepareF12Calculation(
      BASIS_SET_NAME, CABS_BASIS_SET_NAME, hydrogenMolecule, nullptr, nullptr,
      true);
  const F12BasisSet &f12BasisSet = calc.basisSet;
  const F12::F12MOIntegrals &ints = calc.ints;

  std::cout << std::setprecision(15);

  std::cout << "\n--- F12 Integral Tensors ---\n";
  std::cout << "--- OBS (Ordinary Basis Set) ---\n";
  std::cout << "  * Name = " << BASIS_SET_NAME << '\n';
  std::cout << "  * Indicies = [" << f12BasisSet.GetHFIndices().first << " ... "
            << f12BasisSet.GetHFIndices().second << "]\n";
  std::cout << "--- CABS (Complementary Auxiliary Basis Set) ---\n";
  std::cout << "  * Name = " << CABS_BASIS_SET_NAME << '\n';
  std::cout << "  * Indicies = [" << f12BasisSet.GetCABSIndices().first
            << " ... " << f12BasisSet.GetCABSIndices().second << "]\n";

  std::cout << "--All are in physicists' notation, i, j occupied and p, q over "
               "the OBS + CABS--\n";

  std::cout << "------------------------------------\n";
  std::cout << "      <pq | 1/r12 | rs> (OBS)\n";
  std::cout << "------------------------------------\n";
  Utilities::PrintTensor(ints.eriOBS);

  std::cout << "\n\n------------------------------------\n";
  std::cout << "      <ij | 1/r12 | pq>\n";
  std::cout << "------------------------------------\n";
  Utilities::PrintTensor(ints.eri);

  std::cout << "\n\n------------------------------------\n";
  std::cout << "      <ij | f(12) | pq>\n";
  std::cout << "------------------------------------\n";
  Utilities::PrintTensor(ints.f12);

  std::cout << "\n\n------------------------------------\n";
  std::cout << "      <ij | f(12)^2 | pq>\n";
  std::cout << "------------------------------------\n";
  Utilities::PrintTensor(ints.f12Sq);

  std::cout << "\n\n------------------------------------\n";
  std::cout << "      <ij | |Del f(12)|^2 | pq>\n";
  std::cout << "------------------------------------\n";
  Utilities::PrintTensor(ints.f12DelSq);

  std::cout << "\n\n\n------------------------------------\n";
  std::cout << "      <ij | f(12)/r12 | pq>\n";
  std::cout << "------------------------------------\n";
  Utilities::PrintTensor(ints.f12Repulsion);

  std::cout << "Press any key to continue..\n";
  std::cin.get();
}
//
void TestMP2_F12_Optimise() {
  Molecule hydrogenMolecule = Molecule::GenerateHydrogenMolecule();
  const F12::F12Calculation calc =
      F12::PrepareF12Calculation("sto-3g", "cc-pVDZ", hydrogenMolecule);
  auto f12Result = F12::MP2_F12_Optimise(calc.hfWfn, calc.ints, calc.idxs);

  std::cout << "\n\n--- MP2 F12 Single Point Energy ---\n";
  std::cout << " --- Geminal amplitudes are optimised --- \n";
  std::cout << "  Molecule = Hydrogen (H2)\n";
  std::cout << "  E(HF) = " << calc.hfWfn.E_HF << " hartrees\n";
  std::cout << "  E(CABS singles correction) = " << calc.E_CABSSingles
            << " hartrees\n";
  std::cout << "  E(MP2) = " << f12Result.E_MP2 << " hartrees\n";
  std::cout << "  E(F12 MP2) = " << f12Result.E_F12_MP2 << " hartrees\n";
  std::cout << "  E(Total) = "
            << calc.hfWfn.E_HF + calc.E_CABSSingles + f12Result.E_MP2 +
                   f12Result.E_F12_MP2
            << " hartrees\n\n";
  CheckEnergy("E(MP2)", f12Result.E_MP2, Reference::H2_MP2, 1e-8);
  CheckEnergy("E(F12 MP2, optimised)", f12Result.E_F12_MP2,
              Reference::H2_MP2_F12_OPT, 1e-8);

  std::cout << "Press any key to continue..\n";
  std::cin.get();
}
//
void TestMP2_F12_Fixed() {
  Molecule hydrogenMolecule = Molecule::GenerateHydrogenMolecule();
  std::stringstream console;
  const F12::F12Calculation calc = F12::PrepareF12Calculation(
      "sto-3g", "cc-pVDZ", hydrogenMolecule, nullptr, &console);
  std::cout << console.str();
  auto f12Result = F12::MP2_F12_Fixed(calc.hfWfn, calc.ints, calc.idxs);

  std::cout << "\n\n--- MP2 F12 Single Point Energy ---\n";
  std::cout << " --- Fixed amplitude approximation used --- \n";
  std::cout << "  Molecule = Hydrogen (H2)\n";
  std::cout << "  E(HF) = " << calc.hfWfn.E_HF << " hartrees\n";
  std::cout << "  E(CABS singles correction) = " << calc.E_CABSSingles
            << " hartrees\n";
  std::cout << "  E(MP2) = " << f12Result.E_MP2 << " hartrees\n";
  std::cout << "  E(F12 MP2) = " << f12Result.E_F12_MP2 << " hartrees\n";
  std::cout << "  E(Total) = "
            << calc.hfWfn.E_HF + calc.E_CABSSingles + f12Result.E_MP2 +
                   f12Result.E_F12_MP2
            << " hartrees\n\n";
  CheckEnergy("E(HF)", calc.hfWfn.E_HF, Reference::H2_RHF, 1e-8);
  CheckEnergy("E(CABS singles)", calc.E_CABSSingles,
              Reference::H2_CABS_SINGLES, 1e-7);
  CheckEnergy("E(MP2)", f12Result.E_MP2, Reference::H2_MP2, 1e-8);
  CheckEnergy("E(F12 MP2, fixed)", f12Result.E_F12_MP2,
              Reference::H2_MP2_F12_FIXED, 1e-8);

  fmt::print(fg(fmt::color::dark_green), "\nPress any key to continue..\n");
  std::cin.get();
}
//
void TestCCQMC_MP2_F12() {
  Molecule hydrogenMolecule = Molecule::GenerateHydrogenMolecule();
  const F12::F12Calculation calc = F12::PrepareF12Calculation(
      "sto-3g", "cc-pVDZ", hydrogenMolecule, nullptr, nullptr, true);

  double ECCQMC_F12 =
      F12_QMC::CCSD_QMC_MP2_F12(calc.hfWfn, calc.ints, calc.idxs);
  double ECorrelation = ECCQMC_F12 - calc.hfWfn.E_HF;

  fmt::print(fg(fmt::color::white),
             "\n\n--- CCSD QMC F12 Single Point Energy ---\n");
  fmt::print(fg(fmt::color::white),
             " --- Fixed amplitude approximation used --- \n");
  fmt::print(fg(fmt::color::white), "  Molecule = Hydrogen (H2)\n");
  fmt::print(fg(fmt::color::white), "  E(HF) = {:.8} hartrees\n",
             calc.hfWfn.E_HF);
  fmt::print(fg(fmt::color::white),
             "  E(CABS singles correction) = {:.8} hartrees\n",
             calc.E_CABSSingles);
  fmt::print(fg(fmt::color::white), "  E(CCQMC_F12) = {:.8} hartrees\n",
             ECorrelation);
  fmt::print(fg(fmt::color::green), "  E(Total) = {:.8} hartrees\n\n",
             calc.hfWfn.E_HF + calc.E_CABSSingles + ECorrelation);

  fmt::print(fg(fmt::color::dark_green), "\nPress any key to continue..\n");
  std::cin.get();
}
//
void TestUHF() {
  Molecule hydrogenMolecule = Molecule::GenerateHydrogenMolecule();

  auto &hAtom = hydrogenMolecule.GetAtoms().back();
  auto hPos = hAtom.GetPos();
  hPos.x() = 3.0;
  hAtom.SetPos(hPos);

  BasisSet basisSet("cc-pVDZ", hydrogenMolecule);

  Integrals::MolInts mints = Integrals::EvaluateMolecularIntegrals(
      basisSet, hydrogenMolecule.GetAtoms());

  HF::HF_Wfn uhfWfn = HF::UHF(mints, hydrogenMolecule.GetNoElectrons() / 2,
                              hydrogenMolecule.GetNoElectrons() / 2,
                              hydrogenMolecule.CalculateVnn());

  fmt::print("E(UHF) = {} hartrees\n", uhfWfn.E_HF);
}
//
//
// UFF references from RDKit, see RunForceFieldTests()
namespace {
struct UFFReference {
  const char *name;
  //"Symbol x y z" lines in angstrom
  const char *xyz;
  // E(UFF) at the geometry and at the minimum, kcal/mol
  double energy, minimum;
};
constexpr UFFReference UFF_REFERENCES[] = {
    // Generated by Scripts/verification/uff_check.py: geometry (angstrom), E(UFF) there and at the minimum
    // (kcal/mol)
    {"Water", "O -0.005689 0.384356 -0.000000\nH -0.796955 -0.194261 -0.000000\nH 0.802644 -0.190095 0.000000", 0.33284912, 0.00000000},
    {"Ammonia", "N -0.004026 0.009870 0.240891\nH 0.952267 -0.223270 -0.078989\nH -0.653619 -0.744973 -0.079347\nH -0.294622 0.958373 -0.082555", 0.96039833, -0.00000000},
    {"Methane", "C -0.021479 0.003342 0.016126\nH -0.665485 0.888193 -0.107620\nH -0.379740 -0.861094 -0.582382\nH 0.095091 -0.307128 1.066024\nH 0.971613 0.276687 -0.392148", 0.50226220, 0.00000010},
    {"Ethane", "C -0.754066 -0.011870 -0.052262\nC 0.740335 -0.031640 0.006678\nH -1.140911 -0.176670 0.985148\nH -1.064912 1.012660 -0.335340\nH -1.204782 -0.793624 -0.678162\nH 1.040432 0.905946 0.542801\nH 1.239225 0.025126 -0.981808\nH 1.144679 -0.929928 0.512944", 3.03094048, 0.14127528},
    {"Ethene", "C 0.507416 0.132281 0.412663\nC -0.528501 -0.080108 -0.398281\nH 1.241053 -0.690292 0.454704\nH 0.639204 1.033819 0.994276\nH -0.529794 -1.036487 -0.922321\nH -1.329378 0.640786 -0.541042", 1.80268842, 0.14457054},
    {"Ethyne", "C -0.608259 0.228641 0.015646\nC 0.612298 0.141628 -0.017092\nH -1.673490 0.320080 0.034433\nH 1.669451 0.079814 -0.032987", 0.28274142, -0.02969318},
    {"Hydrogen cyanide", "C -0.034953 -0.001252 0.000000\nN 1.119762 0.000019 0.000000\nH -1.084810 0.001233 0.000000", 0.03486086, 0.00000000},
    {"Formaldehyde", "C -0.034537 -0.015757 0.000514\nO 1.173941 -0.132351 -0.013200\nH -0.432828 0.997859 -0.001227\nH -0.706576 -0.849751 0.013913", 0.62439184, 0.00000000},
    {"Carbon dioxide", "O -1.138151 0.100127 0.000000\nC -0.000730 -0.385741 0.000000\nO 1.138881 -0.851953 0.000000", 0.05723677, 0.00000000},
    {"Carbon monoxide", "C 0.559070 0.000000 0.000000\nO -0.559070 0.000000 0.000000", 0.10132467, 0.00000000},
    {"Propene", "C -1.080297 0.084598 -0.375711\nC 0.231713 -0.132671 0.255083\nC 1.330069 -0.044882 -0.485067\nH -1.666619 -0.859716 -0.475594\nH -1.008527 0.550403 -1.381328\nH -1.671702 0.791723 0.245920\nH 0.265054 -0.359384 1.311378\nH 2.293047 -0.214234 0.024412\nH 1.307262 0.184162 -1.555659", 3.77881972, 0.74815502},
    {"Butadiene", "C 1.767427 0.143848 -0.258594\nC 0.527205 0.518656 0.015834\nC -0.520920 -0.521103 -0.017346\nC -1.776799 -0.135933 0.261656\nH 2.610971 0.821700 -0.262956\nH 1.946624 -0.897569 -0.491148\nH 0.241897 1.527758 0.259312\nH -0.289486 -1.553540 -0.256667\nH -2.589725 -0.817768 0.260262\nH -1.917193 0.913951 0.489648", 5.78642684, 1.82508580},
    {"Hydrogen peroxide", "O -0.660209 -0.033617 0.559649\nO 0.484952 -0.518937 0.124173\nH -1.075752 0.481517 -0.189922\nH 1.251009 0.071037 0.276262", 3.67465234, 0.30072309},
    {"Methylamine", "C -0.576125 -0.008820 0.006582\nN 0.827474 0.123216 0.299357\nH -1.078153 -0.398360 0.928049\nH -0.679690 -0.720956 -0.848721\nH -1.060816 0.938429 -0.279351\nH 1.255093 -0.812341 0.102027\nH 1.312218 0.878830 -0.207942", 4.31718464, 0.64108654},
    {"Dimethyl ether", "C -1.139607 0.020679 -0.398642\nO 0.009191 0.800725 -0.356404\nC 1.164290 0.063152 -0.171978\nH -1.979105 0.745677 -0.550310\nH -1.182242 -0.698572 -1.221506\nH -1.291190 -0.539206 0.547518\nH 1.058113 -0.473281 0.797299\nH 2.049985 0.735062 -0.085841\nH 1.310565 -0.654236 -0.996702", 8.16690587, 4.93091309},
    {"Ethanol", "C -0.963958 0.015102 0.041021\nC 0.504127 -0.308461 -0.203559\nO 1.223739 0.341630 0.779226\nH -1.356273 0.740653 -0.704274\nH -1.583303 -0.914205 -0.002890\nH -1.028698 0.517352 1.029562\nH 0.772494 -0.006354 -1.230046\nH 0.597967 -1.417706 -0.168575\nH 1.833904 1.031989 0.459536", 10.15276567, 1.53674655},
    {"Acetone", "C -1.280214 0.273519 0.195806\nC -0.054574 -0.388930 -0.329797\nC 1.321763 0.018860 -0.000059\nO -0.203589 -1.334010 -1.085167\nH -1.447279 1.263550 -0.233809\nH -1.310328 0.260580 1.305445\nH -2.153731 -0.363464 -0.123003\nH 1.654120 0.966340 -0.458706\nH 1.469463 0.084241 1.116020\nH 2.004369 -0.780684 -0.386730", 7.04481333, 2.85159354},
    {"Formamide", "N -0.717695 -0.066478 -0.082898\nC 0.674953 0.126982 -0.376467\nO 1.416230 -0.907689 -0.308690\nH -1.338541 0.760415 0.057841\nH -1.103276 -1.014133 -0.011294\nH 1.068331 1.100902 -0.640432", 2.14093713, 0.21156932},
    {"Acetic acid", "C -0.964834 -0.047154 -0.156496\nC 0.462532 0.307094 -0.012139\nO 0.869284 1.464687 -0.287951\nO 1.323474 -0.681922 0.435688\nH -1.537190 0.700253 -0.739619\nH -1.381899 -0.160459 0.857144\nH -1.088361 -1.045572 -0.663265\nH 2.316993 -0.536927 0.566638", 2.75249342, 1.54096720},
    {"Acetonitrile", "C -0.496353 0.008217 -0.011141\nC 0.972696 -0.011314 0.011226\nN 2.127243 -0.039559 0.042630\nH -0.894369 0.006243 1.003513\nH -0.845872 0.938585 -0.521309\nH -0.863344 -0.902172 -0.524919", 0.15000997, -0.16073158},
    {"Nitromethane", "C -0.637612 -0.069447 -0.100701\nN 0.796326 0.028552 0.103640\nO 1.512972 -0.989628 0.250361\nO 1.424390 1.270595 0.143130\nH -0.912632 -1.038513 -0.543990\nH -0.997961 0.809191 -0.710960\nH -1.185484 -0.010749 0.858520", 2.92928602, 1.27737777},
    {"Benzene", "C 0.807546 -1.132794 0.013264\nC 1.368050 0.134054 -0.023911\nC 0.580196 1.263124 -0.037392\nC -0.785818 1.099631 -0.012847\nC -1.389995 -0.122123 0.023977\nC -0.581697 -1.241200 0.036920\nH 1.453567 -2.003848 0.023076\nH 2.456341 0.231346 -0.042718\nH 1.007456 2.277813 -0.066841\nH -1.399316 1.988018 -0.023551\nH -2.456814 -0.282460 0.043884\nH -1.059516 -2.211563 0.066137", 14.10406996, 10.54473180},
    {"Phenol", "O 2.481073 -0.309361 0.104062\nC 1.085219 -0.140881 0.081770\nC 0.227022 -1.229500 0.063519\nC -1.149731 -1.053960 0.041577\nC -1.649759 0.228105 0.038259\nC -0.801578 1.325451 0.056374\nC 0.578725 1.138029 0.078326\nH 3.027658 -0.438454 -0.725671\nH 0.670215 -2.219812 0.066999\nH -1.762241 -1.943439 0.028112\nH -2.721995 0.334965 0.021044\nH -1.241612 2.327155 0.052975\nH 1.257004 1.981703 0.092653", 23.05953892, 11.17849332},
    {"Pyridine", "C -0.115091 1.190411 0.024377\nC -1.207287 0.353968 0.012818\nC -1.079622 -1.039570 -0.015683\nN 0.144366 -1.602444 -0.032759\nC 1.254334 -0.816405 -0.022297\nC 1.130265 0.569918 0.006043\nH -0.179481 2.257749 0.046065\nH -2.181376 0.828718 0.026927\nH -1.981149 -1.654895 -0.023720\nH 2.219545 -1.302027 -0.036594\nH 1.995496 1.214577 0.014824", 13.20748827, 10.42988080},
    {"Pyrrole", "C 1.185122 0.048635 -0.006292\nC 0.337427 1.129832 0.039448\nC -0.958203 0.633531 0.029946\nN -0.930281 -0.710459 -0.019912\nC 0.368231 -1.083050 -0.042546\nH 2.262835 0.075567 -0.012636\nH 0.680271 2.150399 0.074822\nH -1.884196 1.213104 0.057716\nH -1.750245 -1.339649 -0.037555\nH 0.689040 -2.117911 -0.082990", 33.68171231, 32.94605729},
    {"Furan", "C -0.932920 0.232398 0.198324\nC 0.230899 0.984792 0.111068\nC 1.210336 0.060230 -0.201716\nO 0.681948 -1.138040 -0.293730\nC -0.619992 -1.106781 -0.061988\nH -1.894013 0.633873 0.427534\nH 0.345717 2.051972 0.255028\nH 2.266241 0.236841 -0.358635\nH -1.288216 -1.955285 -0.075884", 34.77213929, 32.92315365},
    {"Thiophene", "C -0.744741 0.558965 0.311729\nC 0.588346 0.749808 0.221446\nC 1.279473 -0.306178 -0.278759\nS 0.230981 -1.790025 -0.731349\nC -1.159375 -0.672585 -0.120367\nH -1.443738 1.306276 0.691723\nH 1.083897 1.685762 0.527476\nH 2.337219 -0.448668 -0.465762\nH -2.172063 -1.083355 -0.156137", 69.34691404, 32.93448578},
    {"Imidazole", "C -0.900920 -0.208852 0.254248\nC -0.659188 1.079589 -0.177469\nN 0.663935 1.097897 -0.465797\nC 1.226695 -0.095727 -0.234078\nN 0.247122 -0.918312 0.218009\nH -1.859420 -0.609166 0.577298\nH -1.361732 1.907397 -0.271414\nH 2.283284 -0.339491 -0.388089\nH 0.360225 -1.913335 0.487293", 40.89067104, 35.45494959},
    {"Naphthalene", "C 2.374257 -0.797541 -0.058261\nC 2.408900 0.580761 -0.038723\nC 1.269572 1.364454 -0.004879\nC 0.059798 0.701184 0.009118\nC -1.131143 1.428596 0.043136\nC -2.362363 0.768998 0.057605\nC -2.439992 -0.611527 0.038884\nC -1.264059 -1.333778 0.005230\nC -0.051580 -0.675159 -0.008886\nC 1.133491 -1.415948 -0.042998\nH 3.292236 -1.352098 -0.084388\nH 3.377730 1.067913 -0.050594\nH 1.309249 2.455400 0.010338\nH -1.059163 2.508525 0.057574\nH -3.229261 1.382503 0.083593\nH -3.378506 -1.150554 0.049396\nH -1.330205 -2.425364 -0.009495\nH 1.021040 -2.496365 -0.056649", 29.00661574, 21.69753387},
    {"Hydrogen sulfide", "S -0.005675 0.546803 -0.000000\nH -1.135478 -0.275458 -0.000000\nH 1.141153 -0.271345 0.000000", 2.37344591, 0.00000000},
    {"Methanethiol", "C -0.544892 -0.000279 -0.007077\nS 1.100708 -0.772532 -0.148436\nH -0.835677 -0.065834 1.058444\nH -0.431268 1.044928 -0.330610\nH -1.303426 -0.500272 -0.625466\nH 2.014555 0.293989 0.053145", 3.44624301, -0.03356256},
    {"Dimethyl sulfoxide", "C -1.443258 0.312318 0.156841\nS -0.067991 -0.410293 -0.716245\nC 1.485004 0.015377 0.032062\nO -0.229709 -1.861066 -1.069943\nH -2.201013 0.691092 -0.576021\nH -1.887054 -0.333437 0.924546\nH -1.063686 1.244980 0.647481\nH 1.930180 0.817041 -0.587461\nH 2.201334 -0.819585 0.112032\nH 1.276193 0.343573 1.076707", 14.33299927, -0.38409693},
    {"Phosphine", "P -0.006793 -0.011773 0.340413\nH -0.458267 1.281347 -0.111435\nH 1.357810 -0.204296 -0.112783\nH -0.892751 -1.065278 -0.116194", 13.82995081, 0.00000000},
    {"Silane", "Si -0.003265 -0.028695 0.010185\nH 1.179265 -0.858525 0.219634\nH -0.405142 0.655686 1.244924\nH -1.146094 -0.768873 -0.515327\nH 0.375236 1.000407 -0.959416", 0.21205798, 0.00000004},
    {"Chloromethane", "C -0.121701 -0.017757 0.011859\nCl 1.645104 0.068981 -0.017894\nH -0.464034 -0.534522 -0.911365\nH -0.481944 -0.514125 0.936507\nH -0.577425 0.997423 -0.019108", 0.44631264, 0.00000012},
    {"Fluoroform", "F -0.989276 -0.677466 -0.629206\nC 0.012310 0.046380 -0.032673\nF 1.214990 -0.602783 -0.109925\nF -0.352918 0.207348 1.290977\nH 0.114895 1.026522 -0.519173", 0.64175435, 0.00000022},
    {"Bromoethene", "C -0.712047 -0.233316 -0.139749\nC 0.467907 0.391596 -0.264528\nBr 2.042542 -0.668189 -0.588375\nH -1.632689 0.328001 0.044748\nH -0.726221 -1.293985 -0.225743\nH 0.560508 1.475893 -0.188294", 0.91929403, 0.22405105},
    {"Arsine", "As 0.012508 -0.007192 0.367463\nH -0.285527 1.437670 -0.120407\nH -1.144170 -0.943179 -0.121446\nH 1.417189 -0.487298 -0.125610", 14.45948971, 0.00000000},
    {"Fluoroethene", "C -0.677227 -0.088922 -0.146227\nC 0.620925 0.180702 -0.284760\nF 1.455709 -0.866664 -0.574219\nH -1.414061 0.689341 0.085266\nH -1.020004 -1.093016 -0.262776\nH 1.034658 1.178559 -0.179223", 1.01328653, 0.20925251},
    {"Methyl vinyl sulfide", "C -2.144423 -0.056256 0.052339\nC -0.959712 -0.197814 -0.577148\nS 0.361488 0.932179 -0.223028\nC 1.903268 0.167227 0.258362\nH -2.932131 -0.739766 -0.166808\nH -2.235166 0.771931 0.770879\nH -0.889669 -1.018720 -1.280668\nH 2.199300 -0.719604 -0.301604\nH 2.728210 0.919663 0.111784\nH 1.968834 -0.058842 1.355891", 22.24374961, 0.30466151},
    {"Aniline", "N 2.256237 0.128678 -0.347321\nC 0.842587 0.072880 -0.130003\nC 0.256081 -1.176254 -0.083966\nC -1.108953 -1.271848 0.124395\nC -1.860014 -0.123794 0.282253\nC -1.250055 1.132010 0.232813\nC 0.107980 1.232327 0.025715\nH 2.697108 0.923467 -0.868312\nH 2.845136 -0.668142 0.040256\nH 0.881985 -2.044611 -0.212341\nH -1.550809 -2.259160 0.157411\nH -2.936385 -0.173321 0.447481\nH -1.818947 2.048821 0.354085\nH 0.638050 2.178947 -0.022465", 17.18061489, 11.50413135},
    {"Benzonitrile", "N 3.190634 0.936860 -1.445117\nC 2.162810 0.619635 -0.975429\nC 0.898853 0.255314 -0.405082\nC 0.010341 1.245629 -0.037086\nC -1.213039 0.918982 0.514259\nC -1.495193 -0.423690 0.674905\nC -0.592672 -1.414212 0.300699\nC 0.633808 -1.086873 -0.252039\nH 0.310985 2.269584 -0.197511\nH -1.903229 1.700218 0.799801\nH -2.471005 -0.682527 1.114632\nH -0.825031 -2.459469 0.431380\nH 1.292738 -1.879449 -0.523413", 15.58943252, 10.83558519},
    {"Toluene", "C 2.212212 -0.156088 0.103741\nC 0.717029 -0.039209 0.022135\nC 0.112500 1.201022 0.077622\nC -1.266933 1.281374 0.000313\nC -2.073481 0.165825 -0.131110\nC -1.462906 -1.071147 -0.185990\nC -0.070236 -1.189380 -0.110691\nH 2.398645 -0.619298 1.116298\nH 2.674099 0.845037 0.142802\nH 2.641012 -0.847348 -0.620652\nH 0.675214 2.128635 0.180391\nH -1.748051 2.268518 0.044489\nH -3.147851 0.207791 -0.192873\nH -2.052880 -1.994648 -0.290102\nH 0.391629 -2.181083 -0.156373", 16.83348526, 12.57049365},
    {"Indole", "C -2.082679 -0.724031 -0.133380\nC -2.071566 0.622025 0.161384\nC -0.906791 1.347183 0.306144\nC 0.309524 0.687526 0.146882\nN 1.591867 1.108807 0.223630\nC 2.415895 0.058126 -0.016548\nC 1.637522 -1.058172 -0.251676\nC 0.303993 -0.679260 -0.152495\nC -0.881216 -1.370061 -0.289474\nH -3.035489 -1.257127 -0.238628\nH -2.997819 1.169009 0.292420\nH -0.897990 2.407665 0.538384\nH 1.902751 2.085242 0.433774\nH 3.501006 0.084907 -0.023831\nH 2.029074 -2.041780 -0.471914\nH -0.818084 -2.440059 -0.524670", 55.73690958, 49.03953995},
    {"Cyclohexane", "C 0.373055 -1.301232 -0.319998\nC 1.443255 -0.302352 -0.009031\nC 0.978271 1.121273 0.029983\nC -0.471535 1.221765 -0.398888\nC -1.394680 0.339897 0.389857\nC -0.893847 -1.085237 0.470645\nH 0.139773 -1.298865 -1.415583\nH 0.741365 -2.307198 -0.065716\nH 2.006805 -0.521364 0.926846\nH 2.196412 -0.377076 -0.835298\nH 1.550991 1.693837 -0.745940\nH 1.160350 1.630920 0.998654\nH -0.803799 2.285435 -0.292601\nH -0.551305 0.928853 -1.472356\nH -2.363951 0.298122 -0.169895\nH -1.651269 0.762214 1.386617\nH -0.802369 -1.343653 1.537000\nH -1.657523 -1.745339 -0.014296", 25.33343854, 15.36373448},
    {"Cyclopentadiene", "C -0.363691 -1.112728 0.035838\nC 0.902577 -0.881523 -0.288694\nC 1.110907 0.567104 -0.263919\nC -0.005038 1.193818 0.068109\nC -1.060555 0.177866 0.293022\nH -0.823569 -2.091462 0.104124\nH 1.632962 -1.644201 -0.525532\nH 2.066863 1.064105 -0.491025\nH -0.175301 2.251451 0.172019\nH -1.421856 0.192125 1.347182\nH -1.863299 0.283446 -0.451124", 22.53782220, 20.97356191},
    {"Benzoquinone", "O 2.624274 -0.192558 -0.049587\nC 1.371133 -0.080251 -0.023824\nC 0.730590 1.224033 0.116785\nC -0.572844 1.330317 0.142500\nC -1.361979 0.092133 0.024937\nO -2.626056 0.124837 0.042682\nC -0.726585 -1.218419 -0.116254\nC 0.585141 -1.307704 -0.140327\nH 1.351479 2.099166 0.199155\nH -1.045287 2.300022 0.246997\nH -1.362982 -2.088682 -0.197952\nH 1.033116 -2.282895 -0.245111", 10.94904079, 7.82943930},
    {"Glycine", "N -1.542593 0.441343 0.179777\nC -0.544901 -0.535458 -0.255356\nC 0.797429 0.019925 0.120022\nO 0.842670 1.154865 0.706310\nO 1.977418 -0.660507 -0.150572\nH -1.202358 1.029316 0.969757\nH -1.921153 0.970363 -0.622172\nH -0.651671 -0.645151 -1.349850\nH -0.640846 -1.485973 0.300704\nH 2.886006 -0.288722 0.101380", 19.51878515, 3.16268562},
    {"Hydrazine", "N -0.687204 0.137337 -0.311520\nN 0.694001 -0.152504 -0.304100\nH -1.164915 -0.796847 -0.222576\nH -0.843847 0.719794 0.542732\nH 0.853947 -0.705903 0.562716\nH 1.148018 0.798123 -0.267253", 3.91657482, 1.35048634},
    {"Thioacetamide", "C -1.064350 -0.283737 -0.306803\nC 0.078361 0.401070 0.318448\nN 1.420518 -0.031767 0.109709\nS -0.184224 1.693002 1.279654\nH -1.153843 0.104531 -1.348309\nH -1.994473 -0.125502 0.260756\nH -0.917780 -1.395234 -0.362305\nH 1.864608 -0.752314 0.744099\nH 1.951183 0.389951 -0.695249", 12.23807155, 1.80877566},
    {"Ketene", "C -0.551489 0.025120 -0.029495\nC 0.754177 -0.046819 0.046973\nO 1.993006 -0.103138 0.105769\nH -1.159103 -0.861162 -0.047183\nH -1.036591 0.985998 -0.076064", 0.02975930, -0.10218133},
    {"Carbon disulfide", "S -1.550345 0.124388 0.000000\nC -0.001399 -0.387799 0.000000\nS 1.551745 -0.874156 0.000000", 0.28865520, 0.00000000},
    {"Methyl isocyanide", "C -0.481755 0.003362 -0.013876\nN 0.932762 -0.006327 0.016072\nC 2.090729 -0.029248 0.054161\nH -0.877845 0.005229 1.000022\nH -0.825973 0.935189 -0.530603\nH -0.837918 -0.908205 -0.525776", 0.21415022, -0.15282424},
    {"Sulfur dioxide", "O -1.329742 0.001780 0.000000\nS -0.003013 -0.002911 0.000000\nO 1.332755 0.001131 0.000000", 77.45533950, 0.00000000},
    {"Sulfur trioxide", "O -0.646471 1.159989 -0.034787\nS 0.013260 -0.003176 0.106316\nO -0.724051 -1.128520 -0.035144\nO 1.357262 -0.028293 -0.036384", 0.91131368, 0.00000000},
    {"Phosphoric acid", "O 1.541174 -0.457995 -0.054664\nP -0.009858 -0.053902 0.445589\nO -0.326873 1.601100 0.394650\nO -1.223461 -0.809598 -0.435366\nO -0.153248 -0.600813 1.860270\nH 1.900778 0.105923 -0.771053\nH -0.819472 1.770050 -0.454986\nH -0.909039 -1.554765 -0.984441", 8.20028325, -0.23977389},
};
//
Molecule MoleculeFromXYZLines(const char *text) {
  Molecule molecule;
  std::istringstream lines(text);
  std::string symbol;
  double x, y, z;
  while (lines >> symbol >> x >> y >> z)
    molecule.AddAtom(Atom(symbol, Eigen::Vector3d(x, y, z) * ANGSTROM_2_BOHR));
  return molecule;
}
} // namespace
//
int RunForceFieldTests() {
  using namespace ForceField;
  const int before = gFailures;
  fmt::print(fmt::emphasis::bold,
             "\n--- UFF force field (against RDKit, uff_check.py) ---\n");

  // The energy at RDKit's embedded geometry checks the bond perception, atom
  // typing and every energy term; the minimum checks the minimiser. The
  // analytic gradients are checked against central differences.
  double worstGradient = 0.0;
  const char *worstGradientName = "";
  MinimiseSettings tight;
  tight.maxForce = 1e-7;
  for (const UFFReference &ref : UFF_REFERENCES) {
    const Molecule molecule = MoleculeFromXYZLines(ref.xyz);
    const UFF uff(molecule);
    const Eigen::VectorXd x = UFF::Coordinates(molecule);
    Eigen::VectorXd gradient;
    const double energy = uff.Energy(x, &gradient) * KCAL_PER_MOL_PER_HARTREE;

    constexpr double h = 1e-5;
    for (Eigen::Index i = 0; i < x.size(); i++) {
      Eigen::VectorXd plus = x, minus = x;
      plus[i] += h;
      minus[i] -= h;
      const double numerical = (uff.Energy(plus) - uff.Energy(minus)) / (2 * h);
      if (std::abs(numerical - gradient[i]) > worstGradient) {
        worstGradient = std::abs(numerical - gradient[i]);
        worstGradientName = ref.name;
      }
    }

    // The bonds as the molecule editor holds them (aromatic rings as 1.5
    // orders) give the same atom types and energy as perceiving them
    const Chem::Structure structure = Chem::Structure::FromMolecule(molecule);
    const UFF fromBonds(molecule, structure.ToTopology());
    if (fromBonds.GetTopology().types != uff.GetTopology().types ||
        std::abs(fromBonds.Energy(x) * KCAL_PER_MOL_PER_HARTREE - energy) > 1e-9) {
      fmt::print(fg(fmt::color::crimson),
                 "  [FAIL] {}: the editor's bonds give other UFF types or "
                 "energy\n", ref.name);
      gFailures++;
    }

    const MinimiseResult minimum = MinimiseUFF(molecule, tight);
    const double eMin = minimum.energy * KCAL_PER_MOL_PER_HARTREE;
    const bool pass = std::abs(energy - ref.energy) < 1e-5 &&
                      minimum.Converged() &&
                      std::abs(eMin - ref.minimum) < 1e-4;
    fmt::print(pass ? fg(fmt::color::green) : fg(fmt::color::crimson),
               "  [{}] {}: E(UFF) = {:.6f} (RDKit {:.6f}), minimum {:.6f} "
               "(RDKit {:.6f}, {} in {} iterations) kcal/mol\n",
               pass ? "PASS" : "FAIL", ref.name, energy, ref.energy, eMin,
               ref.minimum, MinimiseStatusName(minimum.status),
               minimum.iterations);
    if (!pass)
      gFailures++;
  }
  fmt::print("  Largest gradient error is for {}\n", worstGradientName);
  CheckEnergy("max |analytic - numerical dE/dx| / Eh/bohr", worstGradient,
              0.0, 1e-8);

  // Fixed atoms stay where they are and the others still relax around them
  {
    const Molecule ethane = MoleculeFromXYZLines(UFF_REFERENCES[3].xyz);
    const UFF uff(ethane);
    Minimiser minimiser(
        [&](const Eigen::VectorXd &x, Eigen::VectorXd &g) {
          return uff.Energy(x, &g);
        },
        UFF::Coordinates(ethane));
    std::vector<bool> fixed(ethane.GetNoAtoms(), false);
    fixed[0] = fixed[2] = true;
    minimiser.SetFixedAtoms(fixed);
    while (minimiser.Step()) {
    }
    const Eigen::VectorXd start = UFF::Coordinates(ethane);
    const double moved = std::max(
        (minimiser.Coordinates().segment<3>(0) - start.segment<3>(0)).norm(),
        (minimiser.Coordinates().segment<3>(6) - start.segment<3>(6)).norm());
    CheckEnergy("Ethane with 2 fixed atoms: their displacement / bohr", moved,
                0.0, 1e-14);
    CheckEnergy("Ethane with 2 fixed atoms: max force on the others",
                minimiser.MaxForce(), 0.0, minimiser.Settings().maxForce);
  }

  // The built-in molecules all have parameters and relax
  for (const auto &[name, make] :
       {std::pair{"Water", &Molecule::GenerateWaterMolecule},
        std::pair{"Ethene", &Molecule::GenerateEtheneMolecule},
        std::pair{"Carbon monoxide", &Molecule::GenerateCOMolecule},
        std::pair{"Lithium hydride", &Molecule::GenerateLithiumHydrideMolecule},
        std::pair{"Silver hydride", &Molecule::GenerateSilverHydrideMolecule}}) {
    const MinimiseResult result = MinimiseUFF(make());
    std::string types;
    for (const std::string &type : result.types)
      types += (types.empty() ? "" : " ") + type;
    fmt::print(result.Converged() ? fg(fmt::color::green)
                                  : fg(fmt::color::crimson),
               "  [{}] {} ({}): {} in {} iterations\n",
               result.Converged() ? "PASS" : "FAIL", name, types,
               MinimiseStatusName(result.status), result.iterations);
    if (!result.Converged())
      gFailures++;
  }

  return gFailures - before;
}
//
int RunMCSCFTests() {
  const int before = gFailures;
  using namespace MCSCF;

  // CASCI or CASSCF with the starting orbitals of the method (RHF for closed
  // shell singlets, UHF natural orbitals otherwise)
  auto Run = [](bool scf, const Molecule &mol, const char *basisName, int ne,
                int no, CASOptions options = {},
                Integrals::MolInts *mintsOut = nullptr) {
    BasisSet basis(basisName, mol);
    Integrals::MolInts mints =
        Integrals::EvaluateMolecularIntegrals(basis, mol.GetAtoms());
    options.nActiveElectrons = ne;
    options.nActiveOrbitals = no;
    std::stringstream console;
    const StartingOrbitals start =
        MakeStartingOrbitals(mints, mol, options, nullptr, &console);
    CAS_Wfn wfn = RunCAS(scf, mints, mol, start, options, nullptr, &console);
    if (scf)
      fmt::print("  {} / {}: {} macro-iterations, |g| = {:.1e}{}\n",
                 MethodName(true, ne, no), basisName, wfn.iterations,
                 wfn.gradientNorm, wfn.converged ? "" : " (NOT CONVERGED)");
    // SCESS_TEST_VERBOSE=1 prints the output of the calculations
    if (std::getenv("SCESS_TEST_VERBOSE"))
      fmt::print("{}\n", console.str());
    if (mintsOut)
      *mintsOut = std::move(mints);
    return wfn;
  };
  auto Diatomic = [](const char *symbol, double angstrom) {
    return Molecule({Atom(symbol, {0.0, 0.0, 0.0}),
                     Atom(symbol, {0.0, 0.0, angstrom * ANGSTROM_2_BOHR})});
  };
  auto CheckConverged = [](const char *label, const CAS_Wfn &wfn,
                           double tolerance) {
    CheckEnergy(label, wfn.converged ? wfn.gradientNorm : 1.0, 0.0,
                tolerance);
  };

  fmt::print(fmt::emphasis::bold, "\n--- Charge and multiplicity ---\n");
  {
    Molecule o2 = Diatomic("O", 1.2075);
    o2.SetNetCharge(1);
    o2.SetMultiplicity(4);
    const Molecule copy = o2;
    Molecule assigned;
    assigned = o2;
    const bool ok = copy.GetNoElectrons() == 15 &&
                    copy.GetNoAlphaElectrons() == 9 &&
                    copy.GetNoBetaElectrons() == 6 &&
                    assigned.GetMultiplicity() == 4 &&
                    assigned.GetNetCharge() == 1;
    CheckEnergy("O2+ quartet electrons survive copy and assignment",
                ok ? 0.0 : 1.0, 0.0, 0.0);
    bool threw = false;
    try {
      Molecule bad = Diatomic("O", 1.2075);
      bad.SetMultiplicity(2);
      bad.ValidateSpin();
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CheckEnergy("Doublet O2 (16 electrons) is rejected", threw ? 0.0 : 1.0,
                0.0, 0.0);
  }

  fmt::print(fmt::emphasis::bold,
             "\n--- O2 / STO-3G triplet, all orbitals active (FCI) ---\n");
  {
    Molecule o2 = Diatomic("O", 1.2075);
    o2.SetMultiplicity(3);
    Integrals::MolInts mints;
    const CAS_Wfn wfn = Run(false, o2, "sto-3g", 16, 10, {}, &mints);
    CheckEnergy("E(CASCI(16,10)) vs PySCF FCI", wfn.energy,
                Reference::O2_STO3G_FCI_TRIPLET, 1e-8);
    CheckEnergy("<S^2>", wfn.spinSquared, 2.0, 1e-8);
    CheckEnergy("tr gamma", wfn.gamma.trace(), 16.0, 1e-10);
    CheckEnergy("E(RDMs) vs eigenvalue", wfn.energy, wfn.rootEnergies(0),
                1e-10);

    // The string-driven sigma against the Slater-Condon Hamiltonian of every
    // M_s = 1 determinant over the same orbitals
    const CI::SpinOrbitalIntegrals ints{
        wfn.C.transpose() * (mints.T + mints.V) * wfn.C,
        Integrals::Transforms::TransformTEI(mints.eri, wfn.C)};
    const std::vector<CI::SlaterDet> dets = CI::EnumerateAllDet(20, 9, 7);
    const Eigen::Index n = (Eigen::Index)dets.size();
    Eigen::MatrixXd H(n, n);
    for (Eigen::Index i = 0; i < n; i++)
      for (Eigen::Index j = 0; j <= i; j++)
        H(i, j) = H(j, i) =
            CI::CalculateHamiltonianElement(dets[i], dets[j], 10, 10, ints);
    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(H);
    CheckEnergy("E(CASCI(16,10)) vs dense Slater-Condon", wfn.energy,
                solver.eigenvalues()(0) + o2.CalculateVnn(), 1e-9);

    // The sigma products and diagonal themselves (without the spin penalty)
    const CI::FCISigma sigma(ints, 10, 9, 7, 0.0);
    const Eigen::MatrixXd x = Eigen::MatrixXd::Random(n, 2);
    CheckEnergy("max |sigma - H x|", (sigma(x) - H * x).cwiseAbs().maxCoeff(),
                0.0, 1e-10);
    CheckEnergy("max |diagonal - diag(H)|",
                (sigma.Diagonal() - H.diagonal()).cwiseAbs().maxCoeff(), 0.0,
                1e-10);
  }

  fmt::print(fmt::emphasis::bold, "\n--- H2O / STO-3G CASCI and CASSCF ---\n");
  {
    const Molecule water = Molecule::GenerateWaterMolecule();
    BasisSet basis("sto-3g", water);
    Integrals::MolInts mints;
    std::stringstream ss;
    const HF::HF_Wfn rhf =
        HF::RHF(water, basis, 1e-10, 100, &mints, nullptr, &ss);
    const double fci =
        CI::CI(rhf, mints, water.CalculateVnn(), -1, nullptr, &ss).E_CI(0);
    CheckEnergy("E(CASCI(10,7)) vs FCI", Run(false, water, "sto-3g", 10, 7).energy,
                fci, 1e-9);
    const CAS_Wfn all = Run(true, water, "sto-3g", 10, 7);
    CheckEnergy("E(CASSCF(10,7)) vs FCI", all.energy, fci, 1e-9);
    const CAS_Wfn none = Run(true, water, "sto-3g", 0, 0);
    CheckEnergy("E(CASSCF(0,0)) vs RHF", none.energy, rhf.E_HF, 1e-9);
    CheckConverged("CASSCF(0,0) converged, |g|", none, 1e-5);
  }

  fmt::print(fmt::emphasis::bold, "\n--- H2O / 6-31G CAS(4,4) ---\n");
  {
    const Molecule water = Molecule::GenerateWaterMolecule();
    Integrals::MolInts mints;
    const CAS_Wfn casci = Run(false, water, "6-31G", 4, 4, {}, &mints);
    CheckEnergy("E(CASCI(4,4)) vs PySCF", casci.energy,
                Reference::H2O_631G_CASCI_4_4, 1e-8);
    CASOptions excited;
    excited.root = 1;
    CheckEnergy("E(CASCI(4,4)) first excited singlet vs PySCF",
                Run(false, water, "6-31G", 4, 4, excited).energy,
                Reference::H2O_631G_CASCI_4_4_ROOT1, 1e-8);

    // The analytic orbital gradient against central differences of the
    // CASCI energy over the RHF orbitals, for one rotation of each kind
    CASOptions options;
    options.nActiveElectrons = 4;
    options.nActiveOrbitals = 4;
    const StartingOrbitals start =
        MakeStartingOrbitals(mints, water, options, nullptr, nullptr);
    const OrbitalPartition partition = SelectActiveSpace(
        5, 5, start.C.cols(), options);
    const double Vnn = water.CalculateVnn();
    const Eigen::VectorXd gradient =
        OrbitalGradient(mints, start.C, partition, Vnn, options);
    const auto pairs = RotationPairs(partition);
    const Eigen::Index nI = partition.nInactive, nA = partition.nActive;
    auto Energy = [&](Eigen::Index k, double h) {
      Eigen::VectorXd kappa = Eigen::VectorXd::Zero(gradient.size());
      kappa(k) = h;
      return CASCI(mints, RotateOrbitals(start.C, mints.S, partition, kappa),
                   partition, Vnn, options)
          .energy;
    };
    const char *kinds[] = {"active-inactive", "virtual-inactive",
                           "virtual-active"};
    const Eigen::Index firsts[] = {0, nA * nI, nA * nI + partition.nVirtual * nI};
    for (int kind = 0; kind < 3; kind++) {
      // The rotation of the kind with the largest gradient
      Eigen::Index best = firsts[kind];
      const Eigen::Index end =
          kind < 2 ? firsts[kind + 1] : (Eigen::Index)pairs.size();
      for (Eigen::Index k = firsts[kind]; k < end; k++)
        if (std::abs(gradient(k)) > std::abs(gradient(best)))
          best = k;
      constexpr double h = 1e-4;
      const double numerical = (Energy(best, h) - Energy(best, -h)) / (2 * h);
      CheckEnergy((std::string("dE/dkappa ") + kinds[kind] +
                   " analytic vs finite difference")
                      .c_str(),
                  gradient(best), numerical, 1e-6);
    }

    const CAS_Wfn casscf = Run(true, water, "6-31G", 4, 4);
    CheckEnergy("E(CASSCF(4,4)) vs PySCF", casscf.energy,
                Reference::H2O_631G_CASSCF_4_4, 1e-8);
    CheckConverged("CASSCF(4,4) converged, |g|", casscf, 1e-5);
  }

  fmt::print(fmt::emphasis::bold,
             "\n--- N2 / cc-pVDZ (2.0 Angstrom) CASSCF(6,6) ---\n");
  {
    const CAS_Wfn casscf = Run(true, Diatomic("N", 2.0), "cc-pVDZ", 6, 6);
    CheckEnergy("E(CASSCF(6,6)) vs PySCF", casscf.energy,
                Reference::N2_DZ_CASSCF_6_6, 1e-7);
    CheckConverged("CASSCF(6,6) converged, |g|", casscf, 1e-5);
  }

  fmt::print(fmt::emphasis::bold, "\n--- O2 / cc-pVDZ triplet CASSCF ---\n");
  {
    Molecule o2 = Diatomic("O", 1.2075);
    o2.SetMultiplicity(3);
    const CAS_Wfn cas86 = Run(true, o2, "cc-pVDZ", 8, 6);
    CheckEnergy("E(CASSCF(8,6)) vs PySCF", cas86.energy,
                Reference::O2_DZ_CASSCF_8_6, 1e-7);
    CheckEnergy("CASSCF(8,6) <S^2>", cas86.spinSquared, 2.0, 1e-6);
    CheckConverged("CASSCF(8,6) converged, |g|", cas86, 1e-5);
    // The symmetric (ROHF) solution of CASSCF(2,2) is a saddle point: the
    // stability check follows it down to a lower, symmetry-broken minimum
    CASOptions symmetric;
    symmetric.stabilityCheck = false;
    const CAS_Wfn cas22 = Run(true, o2, "cc-pVDZ", 2, 2, symmetric);
    CheckEnergy("E(CASSCF(2,2)) without the stability check vs PySCF ROHF",
                cas22.energy, Reference::O2_DZ_ROHF, 1e-7);
    CheckConverged("CASSCF(2,2) converged, |g|", cas22, 1e-5);
    const CAS_Wfn broken = Run(true, o2, "cc-pVDZ", 2, 2);
    // (at least 0.1 mEh lower: about 0.19 mEh)
    CheckEnergy("E(CASSCF(2,2)) with the stability check - E(ROHF), capped "
                "at -1e-4",
                std::max(broken.energy - Reference::O2_DZ_ROHF, -1e-4), -1e-4,
                0.0);
    CheckEnergy("Symmetry-broken CASSCF(2,2) <S^2>", broken.spinSquared, 2.0,
                1e-6);
    CheckConverged("Symmetry-broken CASSCF(2,2) converged, |g|", broken, 1e-5);
  }

  return gFailures - before;
}
//
// The effective QED potentials of DHF: the radial functions against exact
// results and the published tables (Shabaev, Tupitsyn and Yerokhin, PRA 88,
// 012513 (2013); Flambaum and Ginges, PRA 72, 052115 (2005)), their molecular
// grid matrices against the radial ones, and DHF + QED regression values
int RunQEDTests() {
  using namespace Integrals::LibCint;
  namespace Q = HF::QED;
  const int failuresBefore = gFailures;
  const double c = HF::SPEED_OF_LIGHT;
  auto Density = [](const Q::HydrogenicState &s) {
    return [&s](double r) { return s.P(r) * s.P(r) + s.Q(r) * s.Q(r); };
  };
  auto Gaussian = [](int Z) {
    return Q::Nucleus{Z, Eigen::Vector3d::Zero(), GaussianNucleusExponent(Z)};
  };

  fmt::print(fmt::emphasis::bold,
             "\n--- QED: radial Dirac states and potentials ---\n");
  {
    // The radial Dirac solver against the exact Dirac-Coulomb energies
    const Q::Nucleus xenon{54};
    for (const auto &[kappa, n, name] :
         {std::tuple{-1, 1, "1s"}, {-1, 2, "2s"}, {1, 2, "2p1/2"},
          {-2, 2, "2p3/2"}, {-3, 3, "3d5/2"}}) {
      const auto states = Q::SolveHydrogenic(xenon, kappa, n - Q::KappaL(kappa));
      const double exact = Q::DiracCoulombEnergy(54, n, kappa);
      CheckEnergy(fmt::format("Xe53+ (point) {} Dirac energy", name).c_str(),
                  states.back().energy, exact, 1e-9 * std::abs(exact));
    }

    // Uehling shift of H 1s: -(Z^4/(pi c^3)) [4/15 - (5 pi/48) Z/c] to
    // second order in Z alpha (the next term is O((Z alpha)^2 ln))
    const Q::Nucleus hydrogen{1};
    const auto h1s = Q::SolveHydrogenic(hydrogen, -1, 1)[0];
    const double uehling = Q::RadialIntegral(hydrogen, [&](double r) {
      return Q::Uehling(hydrogen, r) * Density(h1s)(r);
    });
    const double expansion = -1.0 / (std::numbers::pi * c * c * c) *
                             (4.0 / 15.0 - 5.0 * std::numbers::pi / 48.0 / c);
    CheckEnergy("H 1s Uehling shift / its Z alpha expansion",
                uehling / expansion, 1.0, 1e-3);

    // The tabulated potentials against the direct quadrature, and the
    // Gaussian nucleus Uehling potential against the point one well outside
    // the nucleus
    const Q::Nucleus xePoint{54}, xeGauss = Gaussian(54);
    const Q::NucleusPotentials point(xePoint), gauss(xeGauss);
    double worst = 0.0;
    for (double r : {1e-5, 1e-4, 1e-3, 1e-2}) {
      worst = std::max(worst, std::abs(point.Uehling(r) / Q::Uehling(xePoint, r) - 1));
      worst = std::max(worst, std::abs(gauss.Uehling(r) / Q::Uehling(xeGauss, r) - 1));
      worst = std::max(worst, std::abs(gauss.FlambaumGingesLocal(r) /
                                        (Q::FlambaumGingesElectric(xeGauss, r) +
                                         Q::FlambaumGingesLowFrequency(xeGauss, r)) - 1));
      worst = std::max(worst, std::abs(gauss.FlambaumGingesMagneticDerivative(r) /
                                        Q::FlambaumGingesMagneticDerivative(xeGauss, r) - 1));
    }
    CheckEnergy("Xe tabulated / direct QED potentials, max rel. diff", worst,
                0.0, 1e-8);
    CheckEnergy("Xe Gaussian / point nucleus Uehling at r = 0.01 bohr",
                gauss.Uehling(0.01) / point.Uehling(0.01), 1.0, 5e-4);

    // Table interpolation: exact at the tabulated Z, smooth between them
    CheckEnergy("STY F_11(Z = 50), extended nucleus",
                Q::STYSelfEnergyF(Q::STYSymmetry::S, 1, 1, 50, true), 1.8633,
                1e-12);
    CheckEnergy("STY F_11(Z = 54) interpolated, point nucleus",
                Q::STYSelfEnergyF(Q::STYSymmetry::S, 1, 1, 54, false),
                0.8 * 1.7648 + 0.2 * 1.8643, 2e-3);
  }

  fmt::print(fmt::emphasis::bold,
             "\n--- QED: STY model operator and FG radiative potential ---\n");
  {
    // The model operator reproduces the tabulated matrix elements it is
    // built from
    const Q::STYModel xe(Gaussian(54));
    double worst = 0.0;
    for (const auto &s : xe.Symmetries())
      for (const auto &state : s.states)
        worst = std::max(worst, std::abs(xe.Expectation(state) /
                                         xe.ExactMatrixElement(s, state.n, state.n) - 1));
    CheckEnergy("Xe STY model: defining states, max rel. diff", worst, 0.0,
                1e-9);

    // STY Table VI: the model operator F of the H-like 4s, 5s, 5p and 5d
    // states (extended nucleus), quoted to 0.01
    const std::vector<std::pair<int, std::array<double, 6>>> tableVI = {
        {10, {4.96, 4.96, -0.10, 0.15, -0.05, 0.05}},
        {20, {3.57, 3.57, -0.08, 0.16, -0.05, 0.05}},
        {40, {2.51, 2.50, 0.00, 0.21, -0.04, 0.06}},
        {60, {2.13, 2.12, 0.11, 0.26, -0.04, 0.06}},
        {83, {2.08, 2.05, 0.29, 0.33, -0.03, 0.07}}};
    const std::array<std::pair<int, int>, 6> states = {
        {{-1, 4}, {-1, 5}, {1, 5}, {-2, 5}, {2, 5}, {-3, 5}}};
    for (const auto &[Z, F] : tableVI) {
      const Q::Nucleus nucleus = Gaussian(Z);
      const Q::STYModel model(nucleus);
      double worstF = 0.0;
      for (size_t k = 0; k < states.size(); k++) {
        const auto [kappa, n] = states[k];
        const auto state =
            Q::SolveHydrogenic(nucleus, kappa, n - Q::KappaL(kappa)).back();
        const double value =
            model.Expectation(state) / Q::SelfEnergyUnit(Z, n, n);
        worstF = std::max(worstF, std::abs(value - F[k]));
      }
      CheckEnergy(fmt::format("STY Table VI, Z = {}: max |F - F(paper)|", Z).c_str(),
                  worstF, 0.0, 0.0101);
    }

    // FG Table 1: (Sigma - g - f - l) / (Sigma - g) in per cent for the
    // H-like 5s, 5p1/2 and 5p3/2 states (point nucleus), with the exact
    // Sigma of the STY tables
    const double table1[3][11] = {
        {0.0, 0.4, 0.5, 0.3, 0.0, -0.2, -0.2, 0.0, 0.1, 0.1, 0.0},
        {-0.8, -3.6, -2.8, -1.8, -1.1, -0.7, -0.3, 0.1, 0.8, 1.8, 3.3},
        {-2.5, -8.3, -8.9, -7.3, -5.2, -3.1, -1.1, 0.4, 1.4, 1.7, 0.8}};
    double worstFG = 0.0;
    for (int z = 0; z < 11; z++) {
      const int Z = 10 * (z + 1);
      const Q::Nucleus nucleus{Z};
      const Q::NucleusPotentials potentials(nucleus);
      const Q::STYModel model(nucleus);
      for (int k = 0; k < 3; k++) {
        const int kappa = k == 0 ? -1 : (k == 1 ? 1 : -2);
        const auto state = Q::SolveHydrogenic(nucleus, kappa, k == 0 ? 5 : 4).back();
        const double local = Q::RadialIntegral(nucleus, [&](double r) {
          return potentials.FlambaumGingesLocal(r) * Density(state)(r);
        });
        const double magnetic = Q::RadialIntegral(nucleus, [&](double r) {
          return 2.0 * potentials.FlambaumGingesMagneticDerivative(r) *
                 state.P(r) * state.Q(r);
        });
        const Q::STYModel::Symmetry *symmetry = nullptr;
        for (const auto &s : model.Symmetries())
          if (s.kappa == kappa)
            symmetry = &s;
        const double exact = model.ExactMatrixElement(*symmetry, 5, 5);
        const double percent =
            100.0 * (exact - local - magnetic) / (exact - magnetic);
        worstFG = std::max(worstFG, std::abs(percent - table1[k][z]));
      }
    }
    CheckEnergy("FG Table 1 (5s, 5p, Z = 10-110): max |diff| in per cent",
                worstFG, 0.0, 0.3);
  }

  fmt::print(fmt::emphasis::bold, "\n--- QED: molecular grid matrices ---\n");
  {
    // The nuclear attraction on the QED grid against libcint (the LL and SS
    // blocks and their 1/4c^2): a single atom, and two atoms (Becke cells;
    // limited by the angular grid at the other nucleus)
    auto CheckGrid = [](const char *label, const Molecule &mol,
                        double tolerance) {
      const BasisSet basis("x2c-SVPall", mol);
      auto cint = std::make_shared<const CintBasis>(
          BuildCintBasis(basis, mol, NuclearModel::Gaussian));
      const Eigen::Index n = cint->n2c;
      const double c = HF::SPEED_OF_LIGHT;
      const Eigen::MatrixXcd V = SpinorOneElectron(*cint, OneElectron::Nuclear);
      const Eigen::MatrixXcd W =
          SpinorOneElectron(*cint, OneElectron::SpNucSp) / (4.0 * c * c);
      const Eigen::MatrixXcd G = HF::GridNuclearAttraction(cint);
      const double diff = std::max(
          (G.topLeftCorner(n, n) - V).cwiseAbs().maxCoeff() / V.cwiseAbs().maxCoeff(),
          (G.bottomRightCorner(n, n) - W).cwiseAbs().maxCoeff() / W.cwiseAbs().maxCoeff());
      CheckEnergy(label, diff, 0.0, tolerance);
    };
    CheckGrid("Xe / x2c-SVPall grid V_nuc (LL, SS), max rel. diff",
              Molecule::GenerateXenonAtom(), 1e-10);
    CheckGrid("HBr / x2c-SVPall grid V_nuc (LL, SS), max rel. diff",
              Molecule({Atom("Br", Eigen::Vector3d::Zero()),
                        Atom("H", Eigen::Vector3d(0.0, 0.0, 1.414) * ANGSTROM_2_BOHR)}),
              1e-5);

    // Xe53+ in an uncontracted even-tempered basis: the expectation values
    // of the grid matrices in the one electron Dirac states of the basis
    // against the radial ones (limited by the basis)
    const Molecule xenon = Molecule::GenerateXenonAtom();
    std::vector<Shell> shells;
    auto Add = [&](int l, double from, double to, double beta) {
      for (double a = from; a < to; a *= beta)
        shells.push_back(Shell{l, true, {a}, {1.0}, Eigen::Vector3d::Zero(), 0});
    };
    const double Z2 = 54.0 * 54.0;
    Add(0, 1e-2 * Z2, 1e7 * Z2, 2.2);
    Add(1, 1e-2 * Z2, 1e5 * Z2, 2.4);
    Add(2, 1e-2 * Z2, 1e3 * Z2, 2.6);
    auto cint = std::make_shared<const CintBasis>(
        BuildCintBasis(shells, xenon, NuclearModel::Gaussian));
    const Eigen::Index n = cint->n2c;
    const Eigen::MatrixXcd spsp = SpinorOneElectron(*cint, OneElectron::SpSp);
    Eigen::MatrixXcd S = Eigen::MatrixXcd::Zero(2 * n, 2 * n), H(2 * n, 2 * n);
    S.topLeftCorner(n, n) = SpinorOneElectron(*cint, OneElectron::Overlap);
    S.bottomRightCorner(n, n) = spsp / (4.0 * c * c);
    H.topLeftCorner(n, n) = SpinorOneElectron(*cint, OneElectron::Nuclear);
    H.topRightCorner(n, n) = H.bottomLeftCorner(n, n) = 0.5 * spsp;
    H.bottomRightCorner(n, n) =
        SpinorOneElectron(*cint, OneElectron::SpNucSp) / (4.0 * c * c) - 0.5 * spsp;
    const Eigen::GeneralizedSelfAdjointEigenSolver<Eigen::MatrixXcd> eig(H, S);

    HF::QEDOptions options;
    options.vacuumPolarisation = HF::QEDVacuumPolarisation::UehlingWichmannKroll;
    options.selfEnergy = HF::QEDSelfEnergy::FlambaumGinges;
    const HF::QEDOperator fg = HF::BuildQEDOperator(cint, options);
    options.selfEnergy = HF::QEDSelfEnergy::ModelOperator;
    const HF::QEDOperator sty = HF::BuildQEDOperator(cint, options);
    const Q::Nucleus nucleus = Gaussian(54);
    const Q::NucleusPotentials potentials(nucleus);
    const Q::STYModel model(nucleus);
    for (const auto &[kappa, index, name] :
         {std::tuple{-1, 0, "1s"}, {-1, 1, "2s"}, {1, 0, "2p1/2"}, {-2, 0, "2p3/2"}}) {
      const auto state = Q::SolveHydrogenic(nucleus, kappa, index + 1)[index];
      Eigen::Index best = 0;
      for (Eigen::Index i = 0; i < eig.eigenvalues().size(); i++)
        if (std::abs(eig.eigenvalues()(i) - state.energy) <
            std::abs(eig.eigenvalues()(best) - state.energy))
          best = i;
      const Eigen::VectorXcd v = eig.eigenvectors().col(best);
      auto Grid = [&](const Eigen::MatrixXcd &M) {
        return (v.adjoint() * M * v)(0, 0).real();
      };
      const double vp = Q::RadialIntegral(nucleus, [&](double r) {
        return (potentials.Uehling(r) + potentials.WichmannKroll(r)) * Density(state)(r);
      });
      const double fgSE = Q::RadialIntegral(nucleus, [&](double r) {
        return potentials.FlambaumGingesLocal(r) * Density(state)(r) +
               2.0 * potentials.FlambaumGingesMagneticDerivative(r) * state.P(r) * state.Q(r);
      });
      const double stySE = model.Expectation(state);
      CheckEnergy(fmt::format("Xe53+ {} grid / radial VP", name).c_str(),
                  Grid(fg.VP) / vp, 1.0, 1e-3);
      CheckEnergy(fmt::format("Xe53+ {} grid / radial FG SE", name).c_str(),
                  Grid(fg.SE) / fgSE, 1.0, 1e-3);
      CheckEnergy(fmt::format("Xe53+ {} grid / radial STY SE", name).c_str(),
                  Grid(sty.SE) / stySE, 1.0, 2e-3);
    }
  }

  fmt::print(fmt::emphasis::bold, "\n--- QED: DHF + QED ---\n");
  {
    // Xe / x2c-SVPall (a contracted basis: the core is prolapsed, so these
    // are regression values only), one set of integrals for every run
    const Molecule xenon = Molecule::GenerateXenonAtom();
    const BasisSet basis("x2c-SVPall", xenon);
    auto cint = std::make_shared<const CintBasis>(
        BuildCintBasis(basis, xenon, NuclearModel::Gaussian));
    const HF::DiracInts ints = HF::EvaluateDiracIntegrals(*cint, true);
    auto Run = [&](HF::QEDVacuumPolarisation vp, HF::QEDSelfEnergy se,
                   bool relax, bool projection = true, int radialPoints = 200) {
      HF::DHFOptions options;
      options.nuclearModel = NuclearModel::Gaussian;
      options.convergeLimit = 1e-11;
      options.qed.vacuumPolarisation = vp;
      options.qed.selfEnergy = se;
      options.qed.relax = relax;
      options.qed.positiveProjection = projection;
      options.qed.radialPoints = radialPoints;
      std::stringstream ss;
      return HF::DHF(ints, cint, xenon.GetNoElectrons(), 0.0, options, nullptr, &ss);
    };
    using VP = HF::QEDVacuumPolarisation;
    using SE = HF::QEDSelfEnergy;
    const HF::DHF_Wfn fg = Run(VP::UehlingWichmannKroll, SE::FlambaumGinges, false);
    CheckEnergy("Xe / x2c-SVPall E1(Uehling + WK)", fg.qed.E1_VP,
                Reference::Xe_X2C_QED_E1_UEHLING + Reference::Xe_X2C_QED_E1_WK, 1e-8);
    CheckEnergy("Xe / x2c-SVPall E1(WK)", fg.qed.E1_WK,
                Reference::Xe_X2C_QED_E1_WK, 1e-9);
    CheckEnergy("Xe / x2c-SVPall E1(SE, FG)", fg.qed.E1_SE,
                Reference::Xe_X2C_QED_E1_FG, 1e-8);
    CheckEnergy("Xe / x2c-SVPall first order E(DHF) + E1(QED)", fg.E_DHF,
                fg.qed.E_NoQED + fg.qed.E1(), 1e-10);
    // The radial grid is converged
    const HF::DHF_Wfn fine = Run(VP::UehlingWichmannKroll, SE::FlambaumGinges, false, true, 300);
    CheckEnergy("Xe / x2c-SVPall E1(QED), 300 / 200 radial points",
                fine.qed.E1(), fg.qed.E1(), 1e-8);

    const HF::DHF_Wfn sty = Run(VP::UehlingWichmannKroll, SE::ModelOperator, true);
    CheckEnergy("Xe / x2c-SVPall E1(SE, STY)", sty.qed.E1_SE,
                Reference::Xe_X2C_QED_E1_STY, 1e-8);
    CheckEnergy("Xe / x2c-SVPall E(DHF + Uehling + WK + STY), relaxed",
                sty.E_DHF, Reference::Xe_X2C_DHF_QED_UEHLING_WK_STY, 1e-8);
    // Relaxing within the electronic spinors lowers the energy (the
    // projection leaves the first order energy unchanged)
    CheckEnergy("Xe / x2c-SVPall E(QED relaxation) <= 0",
                std::max(sty.qed.E_relaxation, 0.0), 0.0, 1e-12);
    const HF::DHF_Wfn unprojected =
        Run(VP::UehlingWichmannKroll, SE::ModelOperator, false, false);
    CheckEnergy("Xe / x2c-SVPall E1(QED) without the positive energy projection",
                unprojected.qed.E1(), sty.qed.E1(), 1e-9);

    // HBr: two atoms (H has VP but no SE), relaxed QED in DC-MP2. The
    // relaxed Fock matrix gives E(DHF) back from the spinor integrals.
    const Molecule hbr({Atom("Br", Eigen::Vector3d::Zero()),
                        Atom("H", Eigen::Vector3d(0.0, 0.0, 1.414) * ANGSTROM_2_BOHR)});
    HF::DHFOptions options;
    options.nuclearModel = NuclearModel::Gaussian;
    options.convergeLimit = 1e-11;
    options.qed.vacuumPolarisation = VP::Uehling;
    options.qed.selfEnergy = SE::FlambaumGinges;
    std::stringstream ss;
    HF::DiracInts hbrInts;
    const HF::DHF_Wfn dhf = HF::DHF(hbr, BasisSet("x2c-SVPall", hbr), options,
                                    nullptr, &ss, &hbrInts);
    CheckEnergy("HBr / x2c-SVPall E(DHF + Uehling + FG), relaxed", dhf.E_DHF,
                Reference::HBr_X2C_DHF_QED_UEHLING_FG, 1e-8);
    const DC::SpinorIntegrals spinorInts = DC::MakeSpinorIntegrals(hbrInts, dhf, {});
    DC::Complex e = 0.0;
    for (Eigen::Index i = 0; i < spinorInts.nOcc; i++) {
      e += spinorInts.fock(i, i);
      for (Eigen::Index j = 0; j < spinorInts.nOcc; j++)
        e -= 0.5 * spinorInts.oooo(i, j, i, j);
    }
    CheckEnergy("HBr / x2c-SVPall E(DHF + QED) from the spinor integrals",
                e.real() + dhf.Vnn, dhf.E_DHF, 1e-9);
    CheckEnergy("HBr / x2c-SVPall E(DC-MP2 correlation), relaxed QED",
                DC::MP2(spinorInts), Reference::HBr_X2C_DC_MP2_QED_UEHLING_FG, 1e-8);
  }

  return gFailures - failuresBefore;
}
//
int RunRegressionTests() {
  gFailures = 0;

  auto RunRHF = [](const Molecule &mol, const BasisSet &basis,
                   Integrals::MolInts &mints) {
    std::stringstream ss;
    return HF::RHF(mol, basis, 1e-10, 100, &mints, nullptr, &ss);
  };

  fmt::print(fmt::emphasis::bold,
             "\n--- libcint integrals against the CGF integrals ---\n");
  {
    // The libcint functions are linear combinations T of the Cartesian CGFs,
    // so every libcint integral is the CGF integral transformed by T. 6-31G(d)
    // has Cartesian d shells and cc-pVDZ solid harmonic d shells.
    Molecule water = Molecule::GenerateWaterMolecule();
    for (const char *name : {"6-31G(d)", "cc-pVDZ"}) {
      BasisSet basis(name, water);
      const Eigen::MatrixXd &T = basis.CartesianToSpherical();
      const Integrals::MolInts cint =
          Integrals::EvaluateMolecularIntegrals(basis, water.GetAtoms());
      const Integrals::MolInts cgf =
          Integrals::EvaluateMolecularIntegralsCGF(basis, water.GetAtoms());

      auto MaxDiff = [&T](const Eigen::MatrixXd &a, const Eigen::MatrixXd &b) {
        return (T.transpose() * b * T - a).cwiseAbs().maxCoeff();
      };
      const std::string label = std::string(name) + " ";
      CheckEnergy((label + "max |S diff|").c_str(), MaxDiff(cint.S, cgf.S),
                  0.0, 1e-10);
      CheckEnergy((label + "max |T diff|").c_str(), MaxDiff(cint.T, cgf.T),
                  0.0, 1e-10);
      // The CGF Boys function clamps its argument to >= 1e-8, which limits the
      // nuclear attraction and ERIs of functions centred on the same point to
      // about 1e-7 (libcint reproduces PySCF's RHF energy to 1e-8)
      CheckEnergy((label + "max |V diff|").c_str(), MaxDiff(cint.V, cgf.V),
                  0.0, 1e-6);
      const Integrals::TEITensor eri =
          Integrals::Transforms::TransformTEI(cgf.eri, T);
      const Eigen::Tensor<double, 0> eriDiff =
          (eri - cint.eri).abs().maximum();
      CheckEnergy((label + "max |ERI diff|").c_str(), eriDiff(0), 0.0, 1e-7);
    }
  }

  fmt::print(fmt::emphasis::bold, "\n--- Mixed Cartesian and solid harmonic shells "
                                  "(6-31G(d) + cc-pVDZ) ---\n");
  {
    // A Cartesian orbital basis set with a solid harmonic CABS: libcint
    // evaluates every shell over Cartesian functions and transforms the solid
    // harmonic ones. Checked against the CGF integrals (S, T, V and the ERIs
    // with a d function of each kind) and, for the Slater-type geminal, against
    // each basis set alone (6-31G(d) alone uses SCESS's Cartesian geminal).
    Molecule water = Molecule::GenerateWaterMolecule();
    const BasisSet cart("6-31G(d)", water), pure("cc-pVDZ", water);
    std::vector<Shell> shells = cart.GetShells();
    shells.insert(shells.end(), pure.GetShells().begin(),
                  pure.GetShells().end());
    const Integrals::Cint::Basis mixed(shells, water.GetAtoms());
    CheckEnergy("Basis is mixed", mixed.Mixed() ? 1.0 : 0.0, 1.0, 0.0);

    const Eigen::Index nA = (Eigen::Index)cart.GetNoFunctions();
    const Eigen::Index n = nA + (Eigen::Index)pure.GetNoFunctions();
    std::vector<CGF> cgfs = cart.GetCGFs();
    cgfs.insert(cgfs.end(), pure.GetCGFs().begin(), pure.GetCGFs().end());
    const auto nc = (Eigen::Index)cgfs.size();
    const auto ncA = (Eigen::Index)cart.GetNoCGFs();
    Eigen::MatrixXd T = Eigen::MatrixXd::Zero(nc, n);
    T.topLeftCorner(ncA, nA) = cart.CartesianToSpherical();
    T.bottomRightCorner(nc - ncA, n - nA) = pure.CartesianToSpherical();

    Eigen::MatrixXd S(nc, nc), K(nc, nc), V = Eigen::MatrixXd::Zero(nc, nc);
    Integrals::AArray ax, ay, az;
    for (Eigen::Index a = 0; a < nc; a++)
      for (Eigen::Index b = 0; b < nc; b++) {
        S(a, b) = Integrals::OverlapCGF(cgfs[a], cgfs[b]);
        K(a, b) = Integrals::KineticCGF(cgfs[a], cgfs[b]);
        for (const Atom &atom : water.GetAtoms())
          V(a, b) += Integrals::NuclearCGF(cgfs[a], cgfs[b], atom.GetPos(),
                                           atom.GetCharge(), ax, ay, az);
      }
    using Integrals::Cint::OneElectron;
    auto MaxDiff = [&T](const Eigen::MatrixXd &a, const Eigen::MatrixXd &b) {
      return (T.transpose() * b * T - a).cwiseAbs().maxCoeff();
    };
    CheckEnergy("max |S diff|",
                MaxDiff(OneElectronMatrix(mixed, OneElectron::Overlap), S),
                0.0, 1e-10);
    CheckEnergy("max |T diff|",
                MaxDiff(OneElectronMatrix(mixed, OneElectron::Kinetic), K),
                0.0, 1e-10);
    CheckEnergy("max |V diff|",
                MaxDiff(OneElectronMatrix(mixed, OneElectron::Nuclear), V),
                0.0, 1e-6);

    // (cart d, pure d | pure d, s) and the other orders of the bra
    std::vector<Eigen::Index> cartD, pureD;
    for (int s = 0; s < mixed.NumShells(); s++)
      if (shells[s].l == 2)
        for (Eigen::Index f = 0; f < mixed.Size(s); f++)
          ((size_t)s < cart.GetShells().size() ? cartD : pureD)
              .push_back(mixed.First(s) + f);
    const Integrals::TEITensor eri = Integrals::F12::AOTwoElectronTensor(
        shells, shells.size(), Integrals::F12::Operator2e::Coulomb);
    Integrals::BArray bx, by, bz;
    double eriDiff = 0.0;
    for (const auto &[I, J] : {std::pair{&cartD, &pureD}, {&pureD, &cartD}})
      for (Eigen::Index i : *I)
        for (Eigen::Index j : *J)
          for (Eigen::Index k : pureD)
            for (Eigen::Index l : {Eigen::Index(0), nA}) {
              double reference = 0.0;
              for (Eigen::Index a = 0; a < nc; a++) {
                if (T(a, i) == 0.0) continue;
                for (Eigen::Index b = 0; b < nc; b++) {
                  if (T(b, j) == 0.0) continue;
                  for (Eigen::Index c = 0; c < nc; c++) {
                    if (T(c, k) == 0.0) continue;
                    for (Eigen::Index d = 0; d < nc; d++) {
                      if (T(d, l) == 0.0) continue;
                      reference += T(a, i) * T(b, j) * T(c, k) * T(d, l) *
                                   Integrals::ERI_CGF(cgfs[a], cgfs[b], cgfs[c],
                                                      cgfs[d], bx, by, bz);
                    }
                  }
                }
              }
              eriDiff = std::max(eriDiff, std::abs(eri(i, j, k, l) - reference));
            }
    CheckEnergy("max |ERI diff|", eriDiff, 0.0, 1e-7);

    // The geminal over each basis set's own functions
    const auto f12 = Integrals::F12::Operator2e::F12;
    const Integrals::TEITensor all =
        Integrals::F12::AOTwoElectronTensor(shells, shells.size(), f12);
    for (const BasisSet *basis : {&cart, &pure}) {
      const Integrals::TEITensor alone = Integrals::F12::AOTwoElectronTensor(
          basis->GetShells(), basis->GetShells().size(), f12);
      const Eigen::Index off = basis == &cart ? 0 : nA;
      double diff = 0.0;
      for (Eigen::Index i = 0; i < alone.dimension(0); i++)
        for (Eigen::Index j = 0; j < alone.dimension(1); j++)
          for (Eigen::Index k = 0; k < alone.dimension(2); k++)
            for (Eigen::Index l = 0; l < alone.dimension(3); l++)
              diff = std::max(diff, std::abs(all(off + i, off + j, off + k,
                                                 off + l) -
                                             alone(i, j, k, l)));
      CheckEnergy(basis == &cart ? "max |f12 diff|, 6-31G(d) block"
                                 : "max |f12 diff|, cc-pVDZ block",
                  diff, 0.0, 1e-12);
    }
  }

  fmt::print(fmt::emphasis::bold, "\n--- H2 / STO-3G ---\n");
  {
    Molecule mol = Molecule::GenerateHydrogenMolecule();
    BasisSet basis("sto-3g", mol);
    Integrals::MolInts mints;
    HF::HF_Wfn rhf = RunRHF(mol, basis, mints);

    CheckEnergy("E(RHF)", rhf.E_HF, Reference::H2_RHF, 1e-8);
    CheckEnergy("E(MP2 correlation)",
                HF::MP2_RHF_ClosedShellAO(rhf, mints.eri), Reference::H2_MP2,
                1e-8);
    CheckEnergy("E(CCSD correlation)", CC::CCSD_DIIS(rhf, mints).E_CCSD,
                Reference::H2_CCSD, 1e-6);
    CheckEnergy("E(FCI)", CI::CI(rhf, mints, mol.CalculateVnn()).E_CI(0),
                Reference::H2_FCI, 1e-8);
    // Truncated CI at doubles is exact for two electrons
    CheckEnergy("E(CISD)", CI::CI(rhf, mints, mol.CalculateVnn(), 2).E_CI(0),
                Reference::H2_FCI, 1e-8);
  }

  fmt::print(fmt::emphasis::bold, "\n--- H2O / STO-3G ---\n");
  {
    Molecule mol = Molecule::GenerateWaterMolecule();
    BasisSet basis("sto-3g", mol);
    Integrals::MolInts mints;
    HF::HF_Wfn rhf = RunRHF(mol, basis, mints);

    CheckEnergy("E(RHF)", rhf.E_HF, Reference::H2O_RHF, 1e-6);
    CheckEnergy("E(MP2 correlation)",
                HF::MP2_RHF_ClosedShellAO(rhf, mints.eri), Reference::H2O_MP2,
                1e-7);
    const CC::RCCSD_Wfn ccsd = CC::RCCSD_T(rhf, mints);
    CheckEnergy("E(CCSD correlation)", ccsd.E_CCSD, Reference::H2O_CCSD,
                1e-7);
    CheckEnergy("E(T)", ccsd.E_T, Reference::H2O_T, 1e-8);
    // The spin-orbital reference implementation, converged less tightly
    const CC::CCSD_Wfn spinCCSD = CC::CCSD_T(rhf, mints);
    CheckEnergy("E(T), closed-shell vs spin orbitals", ccsd.E_T,
                spinCCSD.E_T, 1e-7);
    // STO-3G coefficients differ slightly from PySCF's (see E(RHF))
    const CC::RCCSDT_Wfn ccsdt = CC::RCCSDT_Q(rhf, mints);
    CheckEnergy("E(CCSDT correlation)", ccsdt.E_CC, Reference::H2O_CCSDT,
                2e-8);
    CheckEnergy("E[Q]", ccsdt.E_Q_Bracket, Reference::H2O_Q_BRACKET, 1e-9);
    CheckEnergy("E(Q)", ccsdt.E_Q, Reference::H2O_Q, 1e-9);
    const CC::RCCSDT_Wfn ccsdtq = CC::RCCSDTQ(rhf, mints);
    CheckEnergy("E(CCSDTQ correlation)", ccsdtq.E_CC, Reference::H2O_CCSDTQ,
                2e-8);
    // The generic CC(n) from generated spin-orbital equations, against the
    // explicit closed-shell codes and (n = 4, which has every excitation of
    // the 4 virtual spin orbitals) full CI
    const CC::Generic::SpinOrbitalSystem so =
        CC::Generic::MakeSpinOrbitalSystem(rhf, mints);
    const CC::Generic::GenericCC_Wfn cc2 = CC::Generic::SolveCC(so, 2, true);
    CheckEnergy("CC(2) vs closed-shell CCSD", cc2.E_CC, ccsd.E_CCSD, 1e-9);
    CheckEnergy("CC(2)(3) vs closed-shell (T)", cc2.E_PT, ccsd.E_T, 1e-9);
    const CC::Generic::GenericCC_Wfn cc3 = CC::Generic::SolveCC(so, 3, true);
    CheckEnergy("CC(3) vs closed-shell CCSDT", cc3.E_CC, ccsdt.E_CC, 1e-9);
    CheckEnergy("CC(3)(4) vs closed-shell (Q)", cc3.E_PT, ccsdt.E_Q, 1e-9);
    const CC::Generic::GenericCC_Wfn cc4 = CC::Generic::SolveCC(so, 4, false);
    CheckEnergy("CC(4) vs closed-shell CCSDTQ", cc4.E_CC, ccsdtq.E_CC, 1e-9);
    CheckEnergy("E(RHF) + CC(4) vs FCI", rhf.E_HF + cc4.E_CC,
                CI::CI(rhf, mints, mol.CalculateVnn()).E_CI(0), 1e-9);
    CheckEnergy("E(FCI)", CI::CI(rhf, mints, mol.CalculateVnn()).E_CI(0),
                Reference::H2O_FCI, 1e-6);

    DFT::KS_Wfn ks =
        DFT::KS_DFT(mol, basis, Quadrature::MolGrid::MEDIUM_RES, nullptr);
    CheckEnergy("E(LDA)", ks.E_KS, Reference::H2O_LDA, 1e-5);
  }

  fmt::print(fmt::emphasis::bold,
             "\n--- LiH / STO-3G CCSDTQ and CC(4) (exact for 4 electrons) ---\n");
  {
    // A loosely converged RHF: the CC methods must use the Fock matrix of
    // the final orbitals, not that of the last SCF iteration
    Molecule mol = Molecule::GenerateLithiumHydrideMolecule();
    BasisSet basis("sto-3g", mol);
    Integrals::MolInts mints;
    const HF::HF_Wfn rhf = HF::RHF(mol, basis, 1e-5, 100, &mints, nullptr);
    const double fci = CI::CI(rhf, mints, mol.CalculateVnn()).E_CI(0);
    CheckEnergy("E(RHF) + E(CCSDTQ) vs FCI",
                rhf.E_HF + CC::RCCSDTQ(rhf, mints).E_CC, fci, 1e-9);
    CheckEnergy("E(RHF) + CC(4) vs FCI",
                rhf.E_HF + CC::Generic::CC(rhf, mints, 4, false).E_CC, fci,
                1e-9);
  }

  fmt::print(fmt::emphasis::bold,
             "\n--- H2O / cc-pVDZ (solid harmonic d functions) ---\n");
  {
    Molecule mol = Molecule::GenerateWaterMolecule();
    BasisSet basis("cc-pVDZ", mol);
    Integrals::MolInts mints;
    HF::HF_Wfn rhf = RunRHF(mol, basis, mints);

    CheckEnergy("E(RHF)", rhf.E_HF, Reference::H2O_DZ_RHF, 1e-8);
    std::stringstream ss;
    CheckEnergy("E(UHF)",
                HF::UHF(mints, 5, 5, mol.CalculateVnn(), 1e-10, 100, nullptr,
                        &ss)
                    .E_HF,
                Reference::H2O_DZ_RHF, 1e-8);
    CheckEnergy("E(MP2 correlation)",
                HF::MP2_RHF_ClosedShellAO(rhf, mints.eri),
                Reference::H2O_DZ_MP2, 1e-8);
    const CC::RCCSD_Wfn ccsd = CC::RCCSD_T(rhf, mints);
    CheckEnergy("E(CCSD correlation)", ccsd.E_CCSD, Reference::H2O_DZ_CCSD,
                1e-7);
    CheckEnergy("E(T)", ccsd.E_T, Reference::H2O_DZ_T, 1e-7);
    const CC::RCCSDT_Wfn ccsdt = CC::RCCSDT_Q(rhf, mints);
    CheckEnergy("E(CCSDT correlation)", ccsdt.E_CC, Reference::H2O_DZ_CCSDT,
                1e-8);
    CheckEnergy("E[Q]", ccsdt.E_Q_Bracket, Reference::H2O_DZ_Q_BRACKET, 1e-9);
    CheckEnergy("E(Q)", ccsdt.E_Q, Reference::H2O_DZ_Q, 1e-9);

    // The grid error is 3e-5 hartrees on the high resolution grid and 8e-6 on
    // the ultrafine grid (PySCF used its level 9 grid)
    DFT::KS_Wfn ks =
        DFT::KS_DFT(mol, basis, Quadrature::MolGrid::ULTRAFINE_RES, nullptr);
    CheckEnergy("E(LDA)", ks.E_KS, Reference::H2O_DZ_LDA, 1e-5);
  }

  fmt::print(fmt::emphasis::bold, "\n--- H2O / 6-31G CI ---\n");
  {
    Molecule mol = Molecule::GenerateWaterMolecule();
    BasisSet basis("6-31G", mol);
    Integrals::MolInts mints;
    HF::HF_Wfn rhf = RunRHF(mol, basis, mints);
    CheckEnergy("E(RHF)", rhf.E_HF, Reference::H2O_631G_RHF, 1e-8);
    // 2241 determinants: Davidson with the sparse Hamiltonian
    CheckEnergy("E(CISD)", CI::CI(rhf, mints, mol.CalculateVnn(), 2).E_CI(0),
                Reference::H2O_631G_CISD, 1e-8);
    // 1656369 determinants: Davidson with string-driven Hamiltonian products
    CheckEnergy("E(FCI)", CI::CI(rhf, mints, mol.CalculateVnn()).E_CI(0),
                Reference::H2O_631G_FCI, 1e-8);
    const CC::RCCSDT_Wfn ccsdt = CC::RCCSDT_Q(rhf, mints);
    CheckEnergy("E(CCSDT correlation)", ccsdt.E_CC,
                Reference::H2O_631G_CCSDT, 1e-8);
    CheckEnergy("E[Q]", ccsdt.E_Q_Bracket, Reference::H2O_631G_Q_BRACKET,
                1e-9);
    CheckEnergy("E(Q)", ccsdt.E_Q, Reference::H2O_631G_Q, 1e-9);
    CheckEnergy("E(CCSDTQ correlation)", CC::RCCSDTQ(rhf, mints).E_CC,
                Reference::H2O_631G_CCSDTQ, 1e-8);
  }

  fmt::print(fmt::emphasis::bold, "\n--- H2 / STO-3G MP2-F12 (cc-pVDZ CABS) ---\n");
  {
    Molecule mol = Molecule::GenerateHydrogenMolecule();
    const F12::F12Calculation calc =
        F12::PrepareF12Calculation("sto-3g", "cc-pVDZ", mol);
    CheckEnergy("E(CABS singles)", calc.E_CABSSingles,
                Reference::H2_CABS_SINGLES, 1e-7);
    auto RunF12 = [&](bool optimise) {
      return optimise ? F12::MP2_F12_Optimise(calc.hfWfn, calc.ints, calc.idxs)
                      : F12::MP2_F12_Fixed(calc.hfWfn, calc.ints, calc.idxs);
    };

    F12::MP2F12Result fixed = RunF12(false);
    CheckEnergy("E(MP2)", fixed.E_MP2, Reference::H2_MP2, 1e-8);
    CheckEnergy("E(F12 MP2, fixed)", fixed.E_F12_MP2,
                Reference::H2_MP2_F12_FIXED, 1e-8);
    CheckEnergy("E(F12 MP2, optimised)", RunF12(true).E_F12_MP2,
                Reference::H2_MP2_F12_OPT, 1e-8);
  }

  fmt::print(fmt::emphasis::bold,
             "\n--- H2 / STO-3G CCSD-F12b (cc-pVDZ CABS) ---\n");
  {
    Molecule mol = Molecule::GenerateHydrogenMolecule();
    const F12::F12Calculation calc =
        F12::PrepareF12Calculation("sto-3g", "cc-pVDZ", mol);
    const F12::CCSD_F12bResult result = F12::CCSD_F12b(calc);
    CheckEnergy("E(CCSD, with geminal coupling)", result.E_CCSD,
                Reference::H2_CCSD_F12B_CCSD, 1e-8);
    CheckEnergy("E(geminal coupling)", result.E_Coupling,
                Reference::H2_CCSD_F12B_COUPLING, 1e-8);
    CheckEnergy("E(F12 geminals)", result.E_F12, Reference::H2_MP2_F12_FIXED,
                1e-8);
  }

  fmt::print(fmt::emphasis::bold,
             "\n--- H2O / STO-3G CCSD-F12b (cc-pVDZ CABS) ---\n");
  {
    // PySCF uses fewer significant figures for the STO-3G coefficients, which
    // shifts these by up to 1e-7
    Molecule mol = Molecule::GenerateWaterMolecule();
    const F12::F12Calculation calc =
        F12::PrepareF12Calculation("sto-3g", "cc-pVDZ", mol);
    const F12::CCSD_F12bResult result = F12::CCSD_F12b(calc);
    CheckEnergy("E(CCSD, with geminal coupling)", result.E_CCSD,
                Reference::H2O_CCSD_F12B_CCSD, 1e-6);
    CheckEnergy("E(geminal coupling)", result.E_Coupling,
                Reference::H2O_CCSD_F12B_COUPLING, 1e-7);
    CheckEnergy("E(F12 geminals)", result.E_F12, Reference::H2O_CCSD_F12B_F12,
                2e-7);
  }

  fmt::print(fmt::emphasis::bold,
             "\n--- Closed-shell (spatial orbital) CCSD ---\n");
  {
    Molecule h2 = Molecule::GenerateHydrogenMolecule();
    BasisSet h2Basis("sto-3g", h2);
    Integrals::MolInts h2Ints;
    HF::HF_Wfn h2RHF = RunRHF(h2, h2Basis, h2Ints);
    CheckEnergy("H2 E(CCSD correlation)",
                CC::RCCSD_DIIS(h2RHF, h2Ints).E_CCSD, Reference::H2_CCSD,
                1e-8);

    Molecule water = Molecule::GenerateWaterMolecule();
    BasisSet waterBasis("sto-3g", water);
    Integrals::MolInts waterInts;
    HF::HF_Wfn waterRHF = RunRHF(water, waterBasis, waterInts);
    const double E_RCCSD = CC::RCCSD_DIIS(waterRHF, waterInts).E_CCSD;
    CheckEnergy("H2O E(CCSD correlation)", E_RCCSD, Reference::H2O_CCSD, 1e-7);
    // Same integrals and orbitals, so the spin-orbital CCSD must agree to its
    // convergence threshold
    CheckEnergy("H2O E(CCSD), spatial vs spin orbitals", E_RCCSD,
                CC::CCSD_DIIS(waterRHF, waterInts).E_CCSD, 1e-6);
  }

  fmt::print(fmt::emphasis::bold, "\n--- Basis set library ---\n");
  {
    auto CheckName = [](const char *label, const std::string &value,
                        const std::string &reference) {
      const bool pass = value == reference;
      fmt::print(pass ? fg(fmt::color::green) : fg(fmt::color::crimson),
                 "  [{}] {}: {} (reference {})\n", pass ? "PASS" : "FAIL",
                 label, value, reference);
      if (!pass)
        gFailures++;
    };
    auto Found = [](const char *name) -> std::string {
      const BasisSetInfo *info = BasisLibrary::Find(name);
      return info ? info->name : "<not found>";
    };
    CheckName("Find(6-31g**)", Found("6-31g**"), "6-31G(d,p)");
    CheckName("Find(CC-PVDZ)", Found("CC-PVDZ"), "cc-pVDZ");
    CheckName("DefaultCABS(cc-pVTZ-F12)",
              BasisLibrary::DefaultCABS("cc-pVTZ-F12"), "cc-pVTZ-F12-OptRI");
    CheckName("DefaultCABS(cc-pVDZ)", BasisLibrary::DefaultCABS("cc-pVDZ"),
              "aug-cc-pVDZ-OptRI");
    CheckName("DefaultCABS(sto-3g)", BasisLibrary::DefaultCABS("sto-3g"), "");
  }

  // A distorted methyl radical (9 electrons, so UHF). Not e.g. OH: from its
  // core Hamiltonian guess SCESS's UHF converges to an excited state of OH.
  const double A = ANGSTROM_2_BOHR;
  const Molecule methyl({Atom("C", {0.0, 0.0, 0.0}),
                         Atom("H", {1.08 * A, 0.0, 0.1 * A}),
                         Atom("H", {-0.55 * A, 0.95 * A, 0.0}),
                         Atom("H", {-0.52 * A, -0.92 * A, -0.05 * A})});
  // Energy and analytic gradient of an SCF wavefunction
  auto SCFPoint = [](const Molecule &mol, const char *basisName, bool uhf)
      -> std::optional<Optimise::Point> {
    const BasisSet basis(basisName, mol);
    std::stringstream ss;
    const HF::HF_Wfn wfn =
        uhf ? HF::UHF(mol, basis, 1e-12, 200, nullptr, nullptr, &ss)
            : HF::RHF(mol, basis, 1e-12, 200, nullptr, nullptr, &ss);
    const std::optional<Gradients::Gradient> gradient =
        Gradients::SCF(mol, basis, wfn);
    if (!gradient)
      return std::nullopt;
    return Optimise::Point{wfn.E_HF, *gradient};
  };

  fmt::print(fmt::emphasis::bold, "\n--- Analytic SCF gradients ---\n");
  {
    // Against central differences of the SCF energy (a smaller step than the
    // default, as the energies are converged to 1e-12) and PySCF
    auto Check = [&](const char *label, const Molecule &mol,
                     const char *basisName, bool uhf, int component,
                     size_t atom, double reference) {
      const Gradients::Gradient analytic =
          SCFPoint(mol, basisName, uhf)->gradient;
      const Gradients::Gradient numerical = *Gradients::FiniteDifference(
          mol,
          [&](const Molecule &m) -> std::optional<double> {
            return SCFPoint(m, basisName, uhf)->energy;
          },
          1e-3);
      CheckEnergy((std::string(label) + " max |analytic - finite diff.|").c_str(),
                  (analytic - numerical).cwiseAbs().maxCoeff(), 0.0, 2e-6);
      CheckEnergy((std::string(label) + " gradient vs PySCF").c_str(),
                  analytic(component, (Eigen::Index)atom), reference, 1e-6);
      CheckEnergy((std::string(label) + " |sum of gradient|").c_str(),
                  analytic.rowwise().sum().norm(), 0.0, 1e-8);
    };
    const Molecule water = Molecule::GenerateWaterMolecule();
    Check("H2O / STO-3G RHF dE/dx(H)", water, "sto-3g", false, 0, 0,
          Reference::H2O_RHF_GRAD_HX);
    Check("H2O / STO-3G RHF dE/dy(H)", water, "sto-3g", false, 1, 0,
          Reference::H2O_RHF_GRAD_HY);
    Check("H2O / cc-pVDZ RHF dE/dx(H)", water, "cc-pvdz", false, 0, 0,
          Reference::H2O_DZ_RHF_GRAD_HX);
    Check("H2O / cc-pVDZ RHF dE/dy(H)", water, "cc-pvdz", false, 1, 0,
          Reference::H2O_DZ_RHF_GRAD_HY);
    Check("CH3 / 6-31G UHF dE/dx(H)", methyl, "6-31g", true, 0, 1,
          Reference::CH3_UHF_GRAD_HX);
    Check("CH3 / 6-31G UHF dE/dy(C)", methyl, "6-31g", true, 1, 0,
          Reference::CH3_UHF_GRAD_CY);
  }

  fmt::print(fmt::emphasis::bold, "\n--- GDIIS geometry optimisation ---\n");
  {
    auto Distance = [](const Molecule &m, size_t a, size_t b) {
      return (m.GetAtom(a).GetPos() - m.GetAtom(b).GetPos()).norm() /
             ANGSTROM_2_BOHR;
    };
    auto Angle = [](const Molecule &m, size_t a, size_t centre, size_t b) {
      const Eigen::Vector3d u = m.GetAtom(a).GetPos() - m.GetAtom(centre).GetPos();
      const Eigen::Vector3d v = m.GetAtom(b).GetPos() - m.GetAtom(centre).GetPos();
      return std::acos(u.dot(v) / (u.norm() * v.norm())) * 180.0 / M_PI;
    };
    auto Report = [](const char *label, const Optimise::Result &result) {
      fmt::print(result.Converged() ? fg(fmt::color::green)
                                    : fg(fmt::color::crimson),
                 "  [{}] {}: {} after {} geometries\n",
                 result.Converged() ? "PASS" : "FAIL", label,
                 result.Converged() ? "converged" : "not converged",
                 result.history.size());
      if (!result.Converged())
        gFailures++;
    };

    Optimise::Settings tight;
    tight.criteria = Optimise::GetCriteria(Optimise::Convergence::Tight);

    const Optimise::Result water = Optimise::GDIIS(
        Molecule::GenerateWaterMolecule(),
        [&](const Molecule &m) { return SCFPoint(m, "sto-3g", false); }, tight);
    Report("H2O / STO-3G RHF", water);
    CheckEnergy("H2O / STO-3G RHF minimum", water.energy, Reference::H2O_RHF_MIN,
                1e-7);
    CheckEnergy("r(OH) / angstrom", Distance(water.geometry, 0, 1),
                Reference::H2O_RHF_MIN_R, 1e-4);
    CheckEnergy("angle(HOH) / degrees", Angle(water.geometry, 0, 1, 2),
                Reference::H2O_RHF_MIN_ANGLE, 1e-2);

    const Optimise::Result ch3 = Optimise::GDIIS(
        methyl, [&](const Molecule &m) { return SCFPoint(m, "6-31g", true); },
        tight);
    Report("CH3 / 6-31G UHF", ch3);
    CheckEnergy("CH3 / 6-31G UHF minimum", ch3.energy, Reference::CH3_UHF_MIN,
                1e-7);
    CheckEnergy("r(CH) / angstrom", Distance(ch3.geometry, 0, 1),
                Reference::CH3_UHF_MIN_R, 1e-4);

    // MP2 has no analytic gradient, so this exercises the finite differences
    auto MP2Energy = [](const Molecule &m) -> std::optional<double> {
      const BasisSet basis("sto-3g", m);
      Integrals::MolInts mints;
      std::stringstream ss;
      const HF::HF_Wfn rhf =
          HF::RHF(m, basis, 1e-12, 200, &mints, nullptr, &ss);
      return rhf.E_HF + HF::MP2_RHF_ClosedShellAO(rhf, mints.eri);
    };
    const Optimise::Result mp2 = Optimise::GDIIS(
        Molecule::GenerateWaterMolecule(),
        [&](const Molecule &m) -> std::optional<Optimise::Point> {
          const std::optional<double> energy = MP2Energy(m);
          const auto gradient = Gradients::FiniteDifference(m, MP2Energy);
          if (!energy || !gradient)
            return std::nullopt;
          return Optimise::Point{*energy, *gradient};
        });
    Report("H2O / STO-3G MP2 (finite-difference gradients)", mp2);
    CheckEnergy("H2O / STO-3G MP2 minimum", mp2.energy, Reference::H2O_MP2_MIN,
                1e-6);
  }

  fmt::print(fmt::emphasis::bold,
             "\n--- Dirac-Hartree-Fock (libcint spinor integrals) ---\n");
  {
    using namespace Integrals::LibCint;
    auto Norm = [](const ComplexTEI &t) {
      return Eigen::Map<const Eigen::VectorXcd>(t.data(), t.size()).norm();
    };
    // Einsum with complex tensors (as in the DHF Coulomb and exchange
    // matrices) against explicit sums
    {
      enum { P, Q, R, T };
      ComplexTEI t(4, 5, 6, 3);
      Eigen::Tensor<Complex, 2> d(5, 6);
      t.setRandom();
      d.setRandom();
      const Eigen::Tensor<Complex, 2> k =
          Einsum<Indices<P, Q, R, T>, Indices<Q, R>, Indices<P, T>>(t, d);
      double maxDiff = 0.0;
      for (Eigen::Index p = 0; p < 4; p++)
        for (Eigen::Index l = 0; l < 3; l++) {
          Complex sum = 0.0;
          for (Eigen::Index q = 0; q < 5; q++)
            for (Eigen::Index r = 0; r < 6; r++)
              sum += t(p, q, r, l) * d(q, r);
          maxDiff = std::max(maxDiff, std::abs(sum - k(p, l)));
        }
      CheckEnergy("complex Einsum (ij|kl) D_jk -> K_il max |diff|", maxDiff,
                  0.0, 1e-12);
    }

    auto RunDHF = [](const Molecule &mol, const BasisSet &basis,
                     HF::DHFOptions options = {}) {
      options.convergeLimit = 1e-10;
      std::stringstream ss;
      return HF::DHF(mol, basis, options, nullptr, &ss);
    };

    // The spinor integrals of the basis SCESS hands libcint against PySCF's:
    // checks the shells and their (renormalised) contraction coefficients
    const Molecule water = Molecule::GenerateWaterMolecule();
    const BasisSet basis("cc-pVDZ", water);
    auto cint = std::make_shared<const CintBasis>(
        BuildCintBasis(basis, water, NuclearModel::Point));
    const Eigen::MatrixXcd S = SpinorOneElectron(*cint, OneElectron::Overlap);
    CheckEnergy("H2O / cc-pVDZ max |<i|i> - 1|",
                (S.diagonal().array() - 1.0).abs().maxCoeff(), 0.0, 1e-12);
    CheckEnergy("H2O / cc-pVDZ |<i|j>|", S.norm(),
                Reference::H2O_DZ_NORM_OVLP, 1e-9);
    CheckEnergy("H2O / cc-pVDZ |<sp i|sp j>|",
                SpinorOneElectron(*cint, OneElectron::SpSp).norm(),
                Reference::H2O_DZ_NORM_SPSP, 1e-8);
    CheckEnergy("H2O / cc-pVDZ |<i|V|j>|",
                SpinorOneElectron(*cint, OneElectron::Nuclear).norm(),
                Reference::H2O_DZ_NORM_NUC, 1e-8);
    CheckEnergy("H2O / cc-pVDZ |<sp i|V|sp j>|",
                SpinorOneElectron(*cint, OneElectron::SpNucSp).norm(),
                Reference::H2O_DZ_NORM_SPNUCSP, 1e-6);
    CheckEnergy("H2O / cc-pVDZ |(LL|LL)|",
                Norm(SpinorTwoElectron(*cint, TwoElectron::LLLL, 1.0)),
                Reference::H2O_DZ_NORM_LLLL, 1e-8);
    CheckEnergy("H2O / cc-pVDZ |(SS|LL)|",
                Norm(SpinorTwoElectron(*cint, TwoElectron::SSLL, 1.0)),
                Reference::H2O_DZ_NORM_SSLL, 1e-7);
    CheckEnergy("H2O / cc-pVDZ |(SS|SS)|",
                Norm(SpinorTwoElectron(*cint, TwoElectron::SSSS, 1.0)),
                Reference::H2O_DZ_NORM_SSSS, 1e-5);

    // The spinor plots: the large component functions and their sigma.p
    // evaluated on a molecular grid reproduce libcint's overlap integrals
    // (checks the Cartesian to spinor transformation, its s and p factors and
    // the small component formula)
    {
      Quadrature::MolGrid grid(&water, &basis);
      grid.Create(Quadrature::MolGrid::ULTRAFINE_RES);
      const Eigen::VectorXd &weights = grid.GetWeights();
      const HF::SpinorEvaluator evaluator(cint);
      const Eigen::Index n = cint->n2c;
      Eigen::MatrixXcd gridS = Eigen::MatrixXcd::Zero(n, n);
      Eigen::MatrixXcd gridSpSp = Eigen::MatrixXcd::Zero(n, n);
      Eigen::VectorXcd la, lb, sa, sb;
      Eigen::Index point = 0;
      for (const auto &atomGrid : grid.GetAtomicGrids()) {
        const Eigen::MatrixXd positions = atomGrid.GetPositions();
        for (Eigen::Index p = 0; p < positions.rows(); p++, point++) {
          evaluator.EvaluateBasis(positions.row(p).transpose(), la, lb, sa, sb);
          const double w = weights(point);
          gridS.noalias() += w * (la.conjugate() * la.transpose() +
                                  lb.conjugate() * lb.transpose());
          gridSpSp.noalias() += w * (sa.conjugate() * sa.transpose() +
                                     sb.conjugate() * sb.transpose());
        }
      }
      const Eigen::MatrixXcd spsp = SpinorOneElectron(*cint, OneElectron::SpSp);
      // Limited by the quadrature of the tight oxygen 1s functions (an error
      // in the transformation would be of order 1)
      CheckEnergy("H2O / cc-pVDZ spinor grid max |<i|j> diff|",
                  (gridS - S).cwiseAbs().maxCoeff(), 0.0, 1e-4);
      CheckEnergy("H2O / cc-pVDZ spinor grid max |<sp i|sp j> diff| (rel.)",
                  (gridSpSp - spsp).cwiseAbs().maxCoeff() /
                      spsp.cwiseAbs().maxCoeff(),
                  0.0, 1e-4);
    }

    // One set of integrals for both water energies: leaving (SS|SS) out only
    // changes the SCF
    const HF::DiracInts ints = HF::EvaluateDiracIntegrals(*cint, true);
    HF::DHFOptions options;
    options.convergeLimit = 1e-10;
    std::stringstream ss;
    const HF::DHF_Wfn waterDHF =
        HF::DHF(ints, cint, water.GetNoElectrons(), water.CalculateVnn(),
                options, nullptr, &ss);
    CheckEnergy("H2O / cc-pVDZ E(DHF)", waterDHF.E_DHF, Reference::H2O_DZ_DHF,
                1e-8);

    // The field plotted for a spinor: |psi|^2 of the HOMO (all four
    // components, including the 1/2c of the small component) integrates to 1
    {
      Quadrature::MolGrid grid(&water, &basis);
      grid.Create(Quadrature::MolGrid::ULTRAFINE_RES);
      const Eigen::VectorXd &weights = grid.GetWeights();
      const Eigen::Index homo =
          waterDHF.nNegative + (Eigen::Index)water.GetNoElectrons() - 1;
      const auto field = HF::SpinorEvaluator::Field(
          std::make_shared<const HF::SpinorEvaluator>(cint),
          waterDHF.C.col(homo), HF::SpinorComponent::Magnitude,
          HF::SPEED_OF_LIGHT);
      double norm = 0.0;
      Eigen::Index point = 0;
      for (const auto &atomGrid : grid.GetAtomicGrids()) {
        const Eigen::MatrixXd positions = atomGrid.GetPositions();
        for (Eigen::Index p = 0; p < positions.rows(); p++, point++) {
          const double psi = field((float)positions(p, 0),
                                   (float)positions(p, 1),
                                   (float)positions(p, 2));
          norm += weights(point) * psi * psi;
        }
      }
      // The field is single precision
      CheckEnergy("H2O / cc-pVDZ HOMO spinor integral of |psi|^2", norm, 1.0,
                  1e-5);
    }
    options.includeSSSS = false;
    CheckEnergy("H2O / cc-pVDZ E(DHF) without (SS|SS)",
                HF::DHF(ints, cint, water.GetNoElectrons(),
                        water.CalculateVnn(), options, nullptr, &ss)
                    .E_DHF,
                Reference::H2O_DZ_DHF_NO_SSSS, 1e-8);

    // One electron: no two electron energy, and an odd number of electrons
    const Molecule hydrogen({Atom("H", Eigen::Vector3d::Zero())});
    CheckEnergy("H / cc-pVDZ E(DHF)",
                RunDHF(hydrogen, BasisSet("cc-pVDZ", hydrogen)).E_DHF,
                Reference::H_DZ_DHF, 1e-8);

    const Molecule hbr({Atom("Br", Eigen::Vector3d::Zero()),
                        Atom("H", Eigen::Vector3d(0.0, 0.0, 1.414) *
                                      ANGSTROM_2_BOHR)});
    CheckEnergy("HBr / STO-3G E(DHF)",
                RunDHF(hbr, BasisSet("sto-3g", hbr)).E_DHF,
                Reference::HBr_STO3G_DHF, 1e-8);

    HF::DHFOptions noSSSS;
    noSSSS.includeSSSS = false;
    const Molecule xenon = Molecule::GenerateXenonAtom();
    CheckEnergy("Xe / x2c-SVPall E(DHF) without (SS|SS)",
                RunDHF(xenon, BasisSet("x2c-SVPall", xenon), noSSSS).E_DHF,
                Reference::Xe_X2C_DHF_NO_SSSS, 1e-8);

    HF::DHFOptions gaussian;
    gaussian.nuclearModel = NuclearModel::Gaussian;
    const Molecule krypton = Molecule::GenerateKryptonAtom();
    CheckEnergy("Kr / cc-pVDZ E(DHF), Gaussian nucleus",
                RunDHF(krypton, BasisSet("cc-pVDZ", krypton), gaussian).E_DHF,
                Reference::Kr_DZ_DHF_GAUSSIAN, 1e-8);
  }

  fmt::print(fmt::emphasis::bold,
             "\n--- Dirac-Coulomb MP2, CCSD and CCSD(T) ---\n");
  {
    // DC-MP2, DC-CCSD and DC-(T) of a molecule from a tightly converged DHF
    // reference (MP2 depends on the orbitals to first order)
    auto CheckDC = [](const std::string &label, const Molecule &mol,
                      const char *basisName, bool includeSSSS,
                      const DC::ActiveSpace &active, double mp2Ref,
                      double ccsdRef, double tRef, double refDHF = 0.0) {
      const BasisSet basis(basisName, mol);
      HF::DHFOptions options;
      options.includeSSSS = includeSSSS;
      options.convergeLimit = 1e-12;
      options.maxIterations = 200;
      std::stringstream ss;
      HF::DiracInts ints;
      const HF::DHF_Wfn dhf =
          HF::DHF(mol, basis, options, nullptr, &ss, &ints);
      if (refDHF != 0.0)
        CheckEnergy((label + " E(DHF)").c_str(), dhf.E_DHF, refDHF, 1e-8);
      const DC::SpinorIntegrals spinorInts =
          DC::MakeSpinorIntegrals(ints, dhf, active);
      if (active.frozenCore == 0 && !std::isfinite(active.virtualCutoff)) {
        // E(DHF) = sum_i f_ii - 1/2 sum_ij <ij||ij> + Vnn checks the spinor
        // integral transformation (with the (SS|LL) and (LL|SS) blocks)
        DC::Complex e = 0.0;
        for (Eigen::Index i = 0; i < spinorInts.nOcc; i++) {
          e += spinorInts.fock(i, i);
          for (Eigen::Index j = 0; j < spinorInts.nOcc; j++)
            e -= 0.5 * spinorInts.oooo(i, j, i, j);
        }
        CheckEnergy((label + " E(DHF) from the spinor integrals").c_str(),
                    e.real() + dhf.Vnn, dhf.E_DHF, 1e-9);
      }
      CheckEnergy((label + " E(DC-MP2 correlation)").c_str(),
                  DC::MP2(spinorInts), mp2Ref, 1e-8);
      const DC::CCSDResult cc = DC::CCSD(spinorInts, 1e-11, 200);
      CheckEnergy((label + " E(DC-CCSD correlation)").c_str(), cc.E_CCSD,
                  ccsdRef, 1e-8);
      CheckEnergy((label + " Im E(DC-CCSD)").c_str(), cc.E_CCSD_Imag, 0.0,
                  1e-10);
      CheckEnergy((label + " E(DC-(T))").c_str(),
                  DC::TriplesCorrection(spinorInts, cc.t1, cc.t2), tRef,
                  1e-9);
    };

    const Molecule water = Molecule::GenerateWaterMolecule();
    CheckDC("H2O / cc-pVDZ", water, "cc-pVDZ", true, {},
            Reference::H2O_DZ_DC_MP2, Reference::H2O_DZ_DC_CCSD,
            Reference::H2O_DZ_DC_T);
    DC::ActiveSpace reduced;
    reduced.frozenCore = 2;
    reduced.virtualCutoff = 2.0;
    CheckDC("H2O / cc-pVDZ (no (SS|SS), frozen core, cutoff)", water,
            "cc-pVDZ", false, reduced, Reference::H2O_DZ_DC_FC_MP2,
            Reference::H2O_DZ_DC_FC_CCSD, Reference::H2O_DZ_DC_FC_T);
    DC::ActiveSpace argonCore;
    argonCore.frozenCore = 10;
    CheckDC("Ar / x2c-SVPall (10 frozen)", Molecule::GenerateArgonAtom(),
            "x2c-SVPall", true, argonCore, Reference::Ar_X2C_DC_MP2,
            Reference::Ar_X2C_DC_CCSD, Reference::Ar_X2C_DC_T);
    // Open shell: an odd number of electrons in Kramers-unrestricted DHF
    CheckDC("Li / cc-pVDZ (open shell)",
            Molecule::GenerateAtom("Li"), "cc-pVDZ", true, {},
            Reference::Li_DZ_DC_MP2, Reference::Li_DZ_DC_CCSD,
            Reference::Li_DZ_DC_T, Reference::Li_DZ_DHF);
  }

  RunQEDTests();

  RunForceFieldTests();

  // These count their failures separately
  gFailures += RunStructureTests();
  gFailures += RunFileFormatTests();
  gFailures += RunSolverTests();
  gFailures += RunDensityTests();
  gFailures += RunExcitedTests();

  if (gFailures == 0)
    fmt::print(fg(fmt::color::green), "\nAll regression tests passed\n");
  else
    fmt::print(fg(fmt::color::crimson), "\n{} regression test(s) failed\n",
               gFailures);

  RunMCSCFTests();

  return gFailures;
}
//
//
} // namespace SCESS::Tests
