// Tests of the iterative eigensolvers (Quantum/Solvers) and the excited state
// root selection (Quantum/Excited): "SCESS test solvers"
#include <algorithm>
#include <cmath>
#include <complex>
#include <random>
#include <string>
#include <vector>
#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <fmt/color.h>
#include <fmt/format.h>
//
#include "Quantum/Excited/ExcitedStates.h"
#include "Quantum/Solvers/Davidson.h"
#include "Tests.h"

//
//
namespace SCESS::Tests {
//
//
namespace {
int gSolverFailures = 0;
//
bool Check(bool pass, const std::string &label) {
  fmt::print(pass ? fg(fmt::color::green) : fg(fmt::color::crimson),
             "  [{}] {}\n", pass ? "PASS" : "FAIL", label);
  if (!pass)
    gSolverFailures++;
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
Eigen::MatrixXd RandomMatrix(Eigen::Index rows, Eigen::Index cols,
                             std::mt19937 &rng) {
  std::uniform_real_distribution<double> uniform(-1.0, 1.0);
  Eigen::MatrixXd m(rows, cols);
  for (Eigen::Index j = 0; j < cols; j++)
    for (Eigen::Index i = 0; i < rows; i++)
      m(i, j) = uniform(rng);
  return m;
}
//
// Unit vectors on the lowest diagonal elements
Eigen::MatrixXd LowestDiagonalGuess(const Eigen::VectorXd &diagonal,
                                    Eigen::Index nGuess) {
  std::vector<Eigen::Index> order((size_t)diagonal.size());
  for (Eigen::Index i = 0; i < diagonal.size(); i++)
    order[(size_t)i] = i;
  std::ranges::stable_sort(order, [&](Eigen::Index a, Eigen::Index b) {
    return diagonal(a) < diagonal(b);
  });
  Eigen::MatrixXd guess = Eigen::MatrixXd::Zero(diagonal.size(), nGuess);
  for (Eigen::Index k = 0; k < nGuess; k++)
    guess(order[(size_t)k], k) = 1.0;
  return guess;
}
//
// A = P B P^-1 with P close to the identity, so that A is non-symmetric, has
// the eigenvalues of B and is diagonally dominant
Eigen::MatrixXd Similar(const Eigen::MatrixXd &B, std::mt19937 &rng,
                        double scale = 0.05) {
  const Eigen::Index n = B.rows();
  const Eigen::MatrixXd P =
      Eigen::MatrixXd::Identity(n, n) + scale * RandomMatrix(n, n, rng) / std::sqrt((double)n);
  return P * B * P.inverse();
}
//
Solvers::Sigma Product(const Eigen::MatrixXd &A) {
  return [&A](const Eigen::MatrixXd &x) { return Eigen::MatrixXd(A * x); };
}
//
// The lowest nRoots eigenvalues of A by real part, with their imaginary parts
std::vector<std::complex<double>> LowestEigenvalues(const Eigen::MatrixXd &A,
                                                    size_t nRoots) {
  const Eigen::EigenSolver<Eigen::MatrixXd> eig(A, false);
  std::vector<std::complex<double>> values;
  for (Eigen::Index k = 0; k < eig.eigenvalues().size(); k++)
    if (eig.eigenvalues()(k).imag() >= -1e-12)
      values.push_back(eig.eigenvalues()(k));
  std::ranges::sort(values, [](auto a, auto b) { return a.real() < b.real(); });
  values.resize(std::min(nRoots, values.size()));
  return values;
}
//
//
} // namespace
//
//
int RunSolverTests() {
  gSolverFailures = 0;
  std::mt19937 rng(20261130);

  fmt::print(fmt::emphasis::bold, "\n--- Symmetric Davidson ---\n");
  {
    const Eigen::Index n = 400;
    Eigen::MatrixXd A = 0.02 * RandomMatrix(n, n, rng);
    A = 0.5 * (A + A.transpose()).eval();
    for (Eigen::Index i = 0; i < n; i++)
      A(i, i) += 0.1 * (double)(i % 97) + 0.003 * (double)i;
    const Eigen::VectorXd exact =
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd>(A).eigenvalues();
    const Eigen::VectorXd diagonal = A.diagonal();

    Solvers::DavidsonOptions options;
    options.residualTolerance = 1e-8;
    const Solvers::DavidsonResult r = Solvers::SymmetricDavidson(
        Product(A), diagonal, LowestDiagonalGuess(diagonal, 5), 5, options);
    Check(r.converged, "5 roots converged");
    for (Eigen::Index k = 0; k < 5; k++)
      CheckValue(fmt::format("root {}", k), r.eigenvalues(k), exact(k), 1e-9);
    const double residual =
        (A * r.eigenvectors - r.eigenvectors * r.eigenvalues.asDiagonal())
            .norm();
    CheckValue("|A X - X E|", residual, 0.0, 1e-7);

    // More guess vectors than roots, and a small subspace limit (collapses)
    options.maxSubspace = 8;
    const Solvers::DavidsonResult r2 = Solvers::SymmetricDavidson(
        Product(A), diagonal, LowestDiagonalGuess(diagonal, 6), 3, options);
    Check(r2.converged && r2.eigenvalues.size() == 3,
          "3 roots from 6 guess vectors with collapses converged");
    for (Eigen::Index k = 0; k < 3; k++)
      CheckValue(fmt::format("root {} (6 guesses, subspace 8)", k),
                 r2.eigenvalues(k), exact(k), 1e-9);
  }

  fmt::print(fmt::emphasis::bold, "\n--- Non-symmetric Davidson ---\n");
  {
    const Eigen::Index n = 300;
    // Eigenvalues 0.1, 0.2 (twice: a degenerate pair), 0.35, ...
    Eigen::VectorXd d(n);
    for (Eigen::Index i = 0; i < n; i++)
      d(i) = 0.1 + 0.05 * (double)i + 0.0005 * (double)(i * i);
    d(2) = d(1);
    const Eigen::MatrixXd A = Similar(d.asDiagonal(), rng);
    const Eigen::MatrixXd At = A.transpose();
    const Eigen::VectorXd diagonal = A.diagonal();
    const auto exact = LowestEigenvalues(A, 5);

    Solvers::DavidsonOptions options;
    options.residualTolerance = 1e-9;
    const Solvers::DavidsonResult right = Solvers::NonSymmetricDavidson(
        Product(A), diagonal, LowestDiagonalGuess(diagonal, 5), 5, options);
    const Solvers::DavidsonResult left = Solvers::NonSymmetricDavidson(
        Product(At), diagonal, LowestDiagonalGuess(diagonal, 5), 5, options);
    Check(right.converged && left.converged, "right and left converged");
    for (Eigen::Index k = 0; k < 5; k++) {
      CheckValue(fmt::format("right root {}", k), right.eigenvalues(k),
                 exact[(size_t)k].real(), 1e-9);
      CheckValue(fmt::format("left root {}", k), left.eigenvalues(k),
                 right.eigenvalues(k), 1e-9);
    }
    CheckValue("|A R - R E|",
               (A * right.eigenvectors -
                right.eigenvectors * right.eigenvalues.asDiagonal())
                   .norm(),
               0.0, 1e-8);

    Eigen::MatrixXd L = left.eigenvectors;
    Solvers::Biorthonormalise(L, right.eigenvectors, right.eigenvalues);
    CheckValue("|L^T R - I| (with a degenerate pair)",
               (L.transpose() * right.eigenvectors -
                Eigen::MatrixXd::Identity(5, 5))
                   .norm(),
               0.0, 1e-8);
    CheckValue("|L^T A - E L^T|",
               (L.transpose() * A - right.eigenvalues.asDiagonal() * L.transpose())
                   .norm(),
               0.0, 1e-7);

    // A lower bound skips the lowest root
    options.lowerBound = 0.15;
    const Solvers::DavidsonResult bounded = Solvers::NonSymmetricDavidson(
        Product(A), diagonal, LowestDiagonalGuess(diagonal, 4), 3, options);
    Check(bounded.converged, "lower bound: converged");
    CheckValue("lower bound: lowest root above it", bounded.eigenvalues(0),
               exact[1].real(), 1e-9);
  }

  fmt::print(fmt::emphasis::bold,
             "\n--- Non-symmetric Davidson with a complex pair ---\n");
  {
    // The lowest eigenvalues are the pair 0.05 +- 0.02 i, then 0.3, 0.4, ...
    const Eigen::Index n = 200;
    Eigen::MatrixXd B = Eigen::MatrixXd::Zero(n, n);
    B(0, 0) = B(1, 1) = 0.05;
    B(0, 1) = 0.02;
    B(1, 0) = -0.02;
    for (Eigen::Index i = 2; i < n; i++)
      B(i, i) = 0.1 * (double)(i + 1);
    const Eigen::MatrixXd A = Similar(B, rng);
    const Eigen::VectorXd diagonal = A.diagonal();

    Solvers::DavidsonOptions options;
    options.residualTolerance = 1e-9;
    const Solvers::DavidsonResult r = Solvers::NonSymmetricDavidson(
        Product(A), diagonal, LowestDiagonalGuess(diagonal, 4), 3, options);
    Check(r.converged, "converged");
    CheckValue("pair: real part", r.eigenvalues(0), 0.05, 1e-9);
    CheckValue("pair: |imaginary part|", std::abs(r.imaginary(0)), 0.02, 1e-9);
    CheckValue("next root (real)", r.eigenvalues(1), 0.3, 1e-9);
    CheckValue("next root: imaginary part", r.imaginary(1), 0.0, 1e-12);
    CheckValue("third root (real)", r.eigenvalues(2), 0.4, 1e-9);
  }

  fmt::print(fmt::emphasis::bold, "\n--- Excited state root selection ---\n");
  {
    using namespace Excited;
    // A diagonal "Hamiltonian" of excitation energies 1, 2, 3, 3, 5, 6, ...
    // eV; solve returns its lowest n roots
    const Eigen::Index n = 40;
    Eigen::VectorXd omegas(n);
    for (Eigen::Index i = 0; i < n; i++)
      omegas(i) = (double)(i + 1) / HARTREE_TO_EV;
    omegas(3) = omegas(2);
    int solves = 0;
    const RootSolve solve = [&](Eigen::Index nRoots, const Eigen::MatrixXd *) {
      solves++;
      RootBatch batch;
      batch.omegas = omegas.head(nRoots);
      batch.vectors = Eigen::MatrixXd::Identity(n, nRoots);
      batch.converged.assign((size_t)nRoots, true);
      return batch;
    };

    ExcitedStateOptions options;
    options.nRoots = 4;
    Check(SolveUpTo(options, n, 0, solve).omegas.size() == 4,
          "nRoots = 4 gives 4 roots");

    options.nRoots = 0;
    options.emax_eV = 12.5;
    solves = 0;
    const RootBatch upTo = SolveUpTo(options, n, 2, solve);
    Check(upTo.omegas.size() == 12,
          fmt::format("emax = 12.5 eV gives the 12 roots below it (got {}, "
                      "after {} solves)",
                      upTo.omegas.size(), solves));
    Check(solves == 4, "emax: the number of roots doubles from 2 to 16");

    // The cut at 3 eV falls between the degenerate pair (3, 3): both are kept
    options.emax_eV = 3.0 + 1e-7;
    Check(SolveUpTo(options, n, 1, solve).omegas.size() == 4,
          "emax keeps both members of a degenerate pair");

    options.nRoots = 10;
    options.emax_eV = 4.5;
    Check(SolveUpTo(options, n, 0, solve).omegas.size() == 4,
          "nRoots = 10 with emax = 4.5 eV gives the 4 roots below emax");

    Check(DescribeOrbital(4, 5) == "5 (H)" && DescribeOrbital(3, 5) == "4 (H-1)" &&
              DescribeOrbital(5, 5) == "6 (L)" && DescribeOrbital(7, 5) == "8 (L+2)",
          "orbital labels");

    ExcitedStateSet set;
    set.states.push_back({.multiplicity = 3, .omega = 0.2});
    set.states.push_back({.multiplicity = 1, .omega = 0.3});
    set.states.push_back({.multiplicity = 1, .omega = 0.1});
    set.SortAndLabel();
    Check(set.states[0].label == "S1" && set.states[1].label == "T1" &&
              set.states[2].label == "S2" && set.Find("t1") == &set.states[1],
          "state labels by multiplicity");
  }

  if (gSolverFailures == 0)
    fmt::print(fg(fmt::color::green), "\nAll solver tests passed\n");
  else
    fmt::print(fg(fmt::color::crimson), "\n{} solver test(s) FAILED\n",
               gSolverFailures);
  return gSolverFailures;
}
//
//
} // namespace SCESS::Tests
