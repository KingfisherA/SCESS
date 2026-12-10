// Tests of the one-particle densities, their natural orbitals, the dipole
// moments, the basis functions on grids and the cube files
// (Quantum/Properties, Quantum/IO/Cube): "SCESS test density"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <Eigen/Dense>
#include <fmt/color.h>
#include <fmt/format.h>
//
#include "Quantum/Basis/BasisSet.h"
#include "Quantum/HF/HF.h"
#include "Quantum/IO/Cube.h"
#include "Quantum/Integrals/Grid/MolGrid.h"
#include "Quantum/Integrals/Integrals.h"
#include "Quantum/Molecule.h"
#include "Quantum/Properties/Density.h"
#include "Quantum/Properties/GridEvaluator.h"
#include "Tests.h"

//
//
namespace SCESS::Tests {
//
//
namespace {
int gDensityFailures = 0;
//
bool Check(bool pass, const std::string &label) {
  fmt::print(pass ? fg(fmt::color::green) : fg(fmt::color::crimson),
             "  [{}] {}\n", pass ? "PASS" : "FAIL", label);
  if (!pass)
    gDensityFailures++;
  return pass;
}
//
bool CheckValue(const std::string &label, double value, double reference,
                double tolerance) {
  const double diff = std::abs(value - reference);
  return Check(diff <= tolerance,
               fmt::format("{}: {:.10g} (reference {:.10g}, |diff| = {:.1e}, "
                           "tolerance {:.0e})",
                           label, value, reference, diff, tolerance));
}
//
// PySCF 2.14.0, Scripts/verification/density_check.py: RHF of the built-in
// water molecule. The SCESS RHF stops once the commutator is below
// sqrt(convergeLimit) (1e-6 here), which limits the density to about 1e-6.
namespace Reference {
struct WaterDensity {
  const char *basis;
  double dipoleY;
  std::array<double, 5> rho;
};
constexpr WaterDensity WATER[] = {
    {"cc-pVDZ",
     -8.0934267294e-01,
     {2.971886004659e+02, 8.617884996914e-01, 3.629029880758e-01,
      2.335256385178e-01, 1.195556149323e-02}},
    {"6-31G(d)",
     -8.7571410898e-01,
     {2.903193118761e+02, 8.625353006693e-01, 3.900161868882e-01,
      2.247589593078e-01, 1.276312587556e-02}},
};
} // namespace Reference
//
// The points the density is compared at (bohr)
Eigen::Matrix3Xd FixedPoints() {
  Eigen::Matrix3Xd points(3, 5);
  points.col(0) << 0.0, 0.0, 0.0;
  points.col(1) << 0.5, 0.3, 0.1;
  points.col(2) << 0.7569520 * ANGSTROM_2_BOHR, -0.586349 * ANGSTROM_2_BOHR,
      0.0;
  points.col(3) << 1.0, -1.0, 0.5;
  points.col(4) << -2.0, 1.0, 0.3;
  return points;
}
//
//
} // namespace
//
//
int RunDensityTests() {
  gDensityFailures = 0;
  const Molecule water = Molecule::GenerateWaterMolecule();

  for (const Reference::WaterDensity &ref : Reference::WATER) {
    fmt::print(fmt::emphasis::bold, "\n--- H2O / {} RHF density ---\n",
               ref.basis);
    const BasisSet basis(ref.basis, water);
    Integrals::MolInts mints;
    std::stringstream console;
    const HF::HF_Wfn rhf =
        HF::RHF(water, basis, 1e-12, 100, &mints, nullptr, &console);
    const Properties::OneParticleDensity density =
        Properties::FromRHF(rhf, mints.S);
    const Properties::BasisGridEvaluator evaluator(basis);

    CheckValue("tr(P S)", density.Electrons(mints.S), 10.0, 1e-10);
    CheckValue("sum of the natural occupations",
               density.natural.occupations.sum(), 10.0, 1e-10);
    double worst = 0.0;
    for (Eigen::Index k = 0; k < density.natural.occupations.size(); k++)
      worst = std::max(worst, std::abs(density.natural.occupations(k) -
                                       (k < 5 ? 2.0 : 0.0)));
    CheckValue("max |n - (2 or 0)| of the natural occupations", worst, 0.0,
               1e-10);
    CheckValue("natural orbitals S-orthonormal",
               (density.natural.C.transpose() * mints.S * density.natural.C -
                Eigen::MatrixXd::Identity(mints.S.rows(), mints.S.cols()))
                   .norm(),
               0.0, 1e-9);
    CheckValue("Integrals::OverlapMatrix equals the SCF overlap",
               (Integrals::OverlapMatrix(basis) - mints.S).norm(), 0.0, 1e-12);

    // The basis functions against the DFT grid's (unscreened) values
    Quadrature::MolGrid grid(&water, &basis);
    grid.Create(Quadrature::MolGrid::HIGH_RES);
    Eigen::Matrix3Xd gridPoints(3, (Eigen::Index)grid.GetGridSize());
    Eigen::Index offset = 0;
    for (const Quadrature::AtomicGrid &atomic : grid.GetAtomicGrids()) {
      const Eigen::MatrixXd positions = atomic.GetPositions();
      gridPoints.middleCols(offset, positions.rows()) = positions.transpose();
      offset += positions.rows();
    }
    const Eigen::MatrixXd values = evaluator.Values(gridPoints);
    CheckValue("max |basis function - DFT grid value|",
               (values - grid.GetAmplitudes()).cwiseAbs().maxCoeff(), 0.0,
               1e-9);
    const Eigen::VectorXd rhoGrid =
        evaluator.DensityBlocked(gridPoints, density.total);
    CheckValue("integral of rho on the DFT grid", grid.GetWeights().dot(rhoGrid),
               10.0, 1e-4);

    // Against PySCF
    const std::array<Eigen::MatrixXd, 3> mu = Integrals::DipoleIntegrals(basis);
    const Eigen::Vector3d dipole =
        Properties::DipoleMoment(density.total, mu, water);
    CheckValue("dipole x (au)", dipole.x(), 0.0, 1e-8);
    CheckValue("dipole y (au)", dipole.y(), ref.dipoleY, 1e-6);
    CheckValue("dipole z (au)", dipole.z(), 0.0, 1e-8);
    const Eigen::VectorXd rho = evaluator.Density(FixedPoints(), density.total);
    for (Eigen::Index p = 0; p < rho.size(); p++)
      CheckValue(fmt::format("rho at point {} (relative)", p),
                 rho(p) / ref.rho[(size_t)p], 1.0, 1e-6);

    // The density from the MO representation and back
    const Eigen::MatrixXd gammaMO =
        Properties::ToMO(density.total, rhf.C_Alpha, mints.S);
    const Properties::OneParticleDensity fromMO =
        Properties::FromMO("MO", gammaMO, rhf.C_Alpha, mints.S);
    CheckValue("FromMO(ToMO(P)) = P", (fromMO.total - density.total).norm(),
               0.0, 1e-10);
  }

  fmt::print(fmt::emphasis::bold, "\n--- Cube files ---\n");
  {
    const BasisSet basis("cc-pVDZ", water);
    Integrals::MolInts mints;
    std::stringstream console;
    const HF::HF_Wfn rhf =
        HF::RHF(water, basis, 1e-10, 100, &mints, nullptr, &console);
    const Properties::BasisGridEvaluator evaluator(basis);
    const IO::CubeGrid grid = IO::MakeCubeGrid(water, 0.1, 6.0);
    const Eigen::Matrix3Xd points = IO::CubePoints(grid);
    const Eigen::VectorXd rho = evaluator.DensityBlocked(points, rhf.D_Alpha);
    CheckValue("cube density x voxel volume (0.1 bohr)",
               rho.sum() * grid.VoxelVolume(), 10.0, 2e-2);
    CheckValue("orbitals blocked = unblocked",
               (evaluator.OrbitalsBlocked(points.leftCols(5000), rhf.C_Alpha) -
                evaluator.Orbitals(points.leftCols(5000), rhf.C_Alpha))
                   .norm(),
               0.0, 1e-12);

    // Written and read back
    const IO::CubeGrid small = IO::MakeCubeGrid(water, 0.5, 2.0);
    const Eigen::Matrix3Xd smallPoints = IO::CubePoints(small);
    const Eigen::VectorXd smallRho = evaluator.Density(smallPoints, rhf.D_Alpha);
    const std::filesystem::path path =
        std::filesystem::temp_directory_path() / "scess_test_density.cube";
    IO::WriteCube(path, water, small, smallRho, "test", "density");
    std::ifstream in(path);
    std::string line;
    for (int i = 0; i < 6 + (int)water.GetAtoms().size(); i++)
      std::getline(in, line);
    Eigen::Index count = 0;
    double value, maxDiff = 0.0;
    while (in >> value) {
      if (count < smallRho.size())
        maxDiff = std::max(maxDiff, std::abs(value - smallRho(count)) /
                                        std::max(1e-10, std::abs(smallRho(count))));
      count++;
    }
    Check(count == small.Size(),
          fmt::format("cube file has {} values ({} expected)", count,
                      small.Size()));
    CheckValue("cube file values (relative, 6 significant figures)", maxDiff,
               0.0, 1e-5);
    // Closed first: Windows does not remove a file that is still open
    in.close();
    std::filesystem::remove(path);
  }

  if (gDensityFailures == 0)
    fmt::print(fg(fmt::color::green), "\nAll density tests passed\n");
  else
    fmt::print(fg(fmt::color::crimson), "\n{} density test(s) FAILED\n",
               gDensityFailures);
  return gDensityFailures;
}
//
//
} // namespace SCESS::Tests
