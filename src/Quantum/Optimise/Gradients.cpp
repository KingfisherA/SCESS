#include <Quantum/Q_PCH.h>
//
#include "Gradients.h"
//
#include "Dahlia/Tools/Threading.h"
#include "Quantum/Basis/BasisSet.h"
#include "Quantum/HF/HF.h"
#include "Quantum/Integrals/IntegralsCint.h"
#include "Quantum/Molecule.h"
#include "Tensor/TensorParallel.h"
#include "Utilities/Profiler.h"

//
//
namespace SCESS::Gradients {
    //
    //
    using namespace Eigen;
    using Integrals::Cint::OneElectron;
    //
    //
    namespace {
        //Shell quartets whose Schwarz bound times the largest density product is below this are skipped
        constexpr double SCREENING_THRESHOLD = 1e-13;
        //
        //A basis function centred on atom A depends on R_A as phi(r - R_A), so d<i|O|j>/dR_A = -<nabla i|O|j> for i
        //on A (and likewise for j). For a symmetric M this adds -2 sum_{i on A, j} M_ij <nabla i|O|j> to the gradient,
        //from the matrices of an Ip operator.
        void AddCentreDerivatives(const Integrals::Cint::Basis &basis, const MatrixXd &M, OneElectron ipOperator,
                                  Gradient &gradient) {
            const std::vector<MatrixXd> D = Integrals::Cint::OneElectronMatrices(basis, ipOperator);
            for (int s = 0; s < basis.NumShells(); s++) {
                const Index first = basis.First(s), n = basis.Size(s);
                for (int x = 0; x < 3; x++)
                    gradient(x, basis.Atom(s)) -= 2.0 * M.middleRows(first, n).cwiseProduct(
                        D[x].middleRows(first, n)).sum();
            }
        }
        //
        //The nuclear attraction operator -Z_C / |r - R_C| also moves with nucleus C. By translational invariance its
        //derivative is minus those of the two functions: -Z_C (<nabla i|1/r_C|j> + <i|1/r_C|nabla j>), which adds
        //-2 Z_C sum_ij M_ij <nabla i|1/r_C|j> for a symmetric M.
        void AddNuclearOperatorDerivatives(const Integrals::Cint::Basis &basis, const Molecule &molecule,
                                           const MatrixXd &M, Gradient &gradient) {
            for (size_t c = 0; c < molecule.GetNoAtoms(); c++) {
                const Atom &atom = molecule.GetAtom(c);
                const std::vector<MatrixXd> D = Integrals::Cint::OneElectronMatrices(basis, OneElectron::IpRinv,
                                                                                    atom.GetPos());
                for (int x = 0; x < 3; x++)
                    gradient(x, (Index) c) -= 2.0 * atom.GetCharge() * M.cwiseProduct(D[x]).sum();
            }
        }
        //
        //Largest |D| over the functions of each pair of shells
        MatrixXd ShellMaxima(const Integrals::Cint::Basis &basis, const MatrixXd &D) {
            const int nShells = basis.NumShells();
            MatrixXd maxima(nShells, nShells);
            for (int s1 = 0; s1 < nShells; s1++)
                for (int s2 = 0; s2 < nShells; s2++)
                    maxima(s1, s2) = D.block(basis.First(s1), basis.First(s2), basis.Size(s1), basis.Size(s2))
                            .cwiseAbs().maxCoeff();
            return maxima;
        }
        //
        //Q(s1, s2) = sqrt(max |(ab|ab)|) over the quartet (s1 s2|s1 s2), which bounds |(ab|cd)| <= Q(s1 s2) Q(s3 s4)
        MatrixXd SchwarzFactors(const Integrals::Cint::Basis &basis) {
            const int nShells = basis.NumShells();
            const Integrals::Cint::TwoElectronEvaluator eri(basis, Integrals::Cint::TwoElectron::Coulomb);
            std::vector<std::vector<double> > buffers(NumComputeThreads()), caches(NumComputeThreads());

            MatrixXd Q = MatrixXd::Zero(nShells, nShells);
            ParallelForDynamic((size_t) nShells, [&](size_t item, int thread) {
                const int s1 = (int) item;
                std::vector<double> &buffer = buffers[thread], &cache = caches[thread];
                cache.resize(eri.CacheSize());
                for (int s2 = 0; s2 <= s1; s2++) {
                    const Index n = basis.Size(s1) * basis.Size(s2);
                    buffer.resize((size_t) (n * n));
                    double largest = 0.0;
                    if (eri.Compute(s1, s2, s1, s2, buffer.data(), cache.data()))
                        for (const double x: buffer)
                            largest = std::max(largest, std::abs(x));
                    Q(s1, s2) = Q(s2, s1) = std::sqrt(largest);
                }
            });
            return Q;
        }
        //
        //1/2 sum Gamma(mn, ls) d(mn|ls)/dx with the (symmetrised) two-particle density of a determinant,
        //  Gamma = Dt_mn Dt_ls - 1/2 sum_spin (Ds_ml Ds_ns + Ds_ms Ds_nl),
        //which has the 8-fold symmetry of the integrals. The derivatives of the four functions then contribute alike,
        //so the gradient at A is -2 sum_{m on A} sum_nls Gamma(mn, ls) (nabla m n|ls). (nabla m n|ls) = (nabla m n|sl),
        //so the quartets with s3 >= s4 are enough.
        bool AddTwoElectron(const Integrals::Cint::Basis &basis, const MatrixXd &Da, const MatrixXd &Db,
                            Gradient &gradient, const DH::Thread *thread) {
            const int nShells = basis.NumShells();
            const MatrixXd Dt = Da + Db;
            const MatrixXd Q = SchwarzFactors(basis);
            const MatrixXd Dmax = ShellMaxima(basis, Dt);

            const Integrals::Cint::TwoElectronEvaluator ip(basis, Integrals::Cint::TwoElectron::IpCoulomb);
            std::vector<std::vector<double> > buffers(NumComputeThreads()), caches(NumComputeThreads());
            std::vector<Gradient> partial(NumComputeThreads(), Gradient::Zero(3, gradient.cols()));

            //Each item is a bra shell pair (s1, s2), the largest (most expensive) first
            const size_t nPairs = (size_t) nShells * nShells;
            ParallelForDynamic(nPairs, [&](size_t item, int threadIdx) {
                if (thread && thread->ShouldStop())
                    return;
                const int pair = (int) (nPairs - 1 - item);
                const int s1 = pair / nShells, s2 = pair % nShells;
                std::vector<double> &buffer = buffers[threadIdx], &cache = caches[threadIdx];
                cache.resize(ip.CacheSize());
                const Index n1 = basis.Size(s1), bf1 = basis.First(s1);
                const Index n2 = basis.Size(s2), bf2 = basis.First(s2);
                double sums[3] = {};

                for (int s3 = 0; s3 < nShells; s3++) {
                    const Index n3 = basis.Size(s3), bf3 = basis.First(s3);
                    for (int s4 = 0; s4 <= s3; s4++) {
                        const Index n4 = basis.Size(s4), bf4 = basis.First(s4);
                        const double densityBound = std::max({
                            Dmax(s1, s2) * Dmax(s3, s4), Dmax(s1, s3) * Dmax(s2, s4), Dmax(s1, s4) * Dmax(s2, s3)
                        });
                        if (Q(s1, s2) * Q(s3, s4) * densityBound < SCREENING_THRESHOLD)
                            continue;

                        const Index size = n1 * n2 * n3 * n4;
                        buffer.resize((size_t) (3 * size));
                        if (!ip.Compute(s1, s2, s3, s4, buffer.data(), cache.data()))
                            continue;
                        const double degeneracy = s3 == s4 ? 1.0 : 2.0;

                        for (Index f4 = 0, f = 0; f4 < n4; f4++) {
                            const Index s = bf4 + f4;
                            for (Index f3 = 0; f3 < n3; f3++) {
                                const Index l = bf3 + f3;
                                for (Index f2 = 0; f2 < n2; f2++) {
                                    const Index n = bf2 + f2;
                                    for (Index f1 = 0; f1 < n1; f1++, f++) {
                                        const Index m = bf1 + f1;
                                        const double gamma = degeneracy * (
                                                                 Dt(m, n) * Dt(l, s) - 0.5 * (
                                                                     Da(m, l) * Da(n, s) + Da(m, s) * Da(n, l) +
                                                                     Db(m, l) * Db(n, s) + Db(m, s) * Db(n, l)));
                                        for (int x = 0; x < 3; x++)
                                            sums[x] += gamma * buffer[(size_t) (x * size + f)];
                                    }
                                }
                            }
                        }
                    }
                }
                for (int x = 0; x < 3; x++)
                    partial[threadIdx](x, basis.Atom(s1)) -= 2.0 * sums[x];
            });

            if (thread && thread->ShouldStop())
                return false;
            for (const Gradient &g: partial)
                gradient += g;
            return true;
        }
        //
    //sum over the occupied orbitals of w_i C_i C_i^T
        MatrixXd WeightedDensity(const MatrixXd &C, const VectorXd &weights) {
            return C * weights.asDiagonal() * C.transpose();
        }
    }
    //
    //
    Gradient NuclearRepulsion(const Molecule &molecule) {
        const size_t nAtoms = molecule.GetNoAtoms();
        Gradient gradient = Gradient::Zero(3, (Index) nAtoms);
        for (size_t a = 0; a < nAtoms; a++)
            for (size_t b = 0; b < nAtoms; b++) {
                if (a == b)
                    continue;
                const Vector3d r = molecule.GetAtom(a).GetPos() - molecule.GetAtom(b).GetPos();
                const double distance = r.norm();
                if (distance > 0.0)
                    gradient.col((Index) a) -= molecule.GetAtom(a).GetCharge() * molecule.GetAtom(b).GetCharge() *
                            r / (distance * distance * distance);
            }
        return gradient;
    }
    //
    std::optional<Gradient> SCF(const Molecule &molecule, const BasisSet &basis, const HF::HF_Wfn &wfn,
                                const DH::Thread *thread) {
        SCESS_PROFILE_SCOPE("Gradients/SCF gradient");
        if (!basis.HasShells())
            throw std::invalid_argument("SCF gradient: the basis set must be loaded by name (with shells)");

        //Shell::atom indexes the molecule's atoms, as the basis set was loaded on them
        const Integrals::Cint::Basis cintBasis(basis.GetShells(), molecule.GetAtoms());
        const auto nbf = (Index) basis.GetNoFunctions();
        if (wfn.C_Alpha.rows() != nbf)
            throw std::invalid_argument("SCF gradient: the wavefunction is not in this basis set");

        //Spin densities and the energy-weighted density W = sum_spin sum_i e_i C_i C_i^T. A restricted
        //wavefunction has the same orbitals for both spins.
        const MatrixXd &Ca = wfn.C_Alpha;
        const MatrixXd &Cb = wfn.isUHF ? wfn.C_Beta : wfn.C_Alpha;
        const VectorXd &ea = wfn.Ep_Alpha;
        const VectorXd &eb = wfn.isUHF ? wfn.Ep_Beta : wfn.Ep_Alpha;
        const VectorXd occA = wfn.Occ_Alpha.head(Ca.cols()).cast<double>();
        const VectorXd occB = wfn.Occ_Beta.head(Cb.cols()).cast<double>();

        const MatrixXd Da = WeightedDensity(Ca, occA), Db = WeightedDensity(Cb, occB);
        const MatrixXd Dt = Da + Db;
        const MatrixXd W = WeightedDensity(Ca, occA.cwiseProduct(ea)) + WeightedDensity(Cb, occB.cwiseProduct(eb));

        //The one-electron energy sum Dt (T + V) and the orthonormality of the orbitals, -sum W S
        Gradient gradient = NuclearRepulsion(molecule);
        AddCentreDerivatives(cintBasis, Dt, OneElectron::IpKinetic, gradient);
        AddCentreDerivatives(cintBasis, Dt, OneElectron::IpNuclear, gradient);
        AddNuclearOperatorDerivatives(cintBasis, molecule, Dt, gradient);
        AddCentreDerivatives(cintBasis, -W, OneElectron::IpOverlap, gradient);
        if (thread && thread->ShouldStop())
            return std::nullopt;

        if (!AddTwoElectron(cintBasis, Da, Db, gradient, thread))
            return std::nullopt;
        return gradient;
    }
    //
    std::optional<Gradient> FiniteDifference(const Molecule &molecule, const EnergyFunction &energy, double step,
                                             const DH::Thread *thread, std::ostream *console) {
        SCESS_PROFILE_SCOPE("Gradients/Finite-difference gradient");
        const size_t nAtoms = molecule.GetNoAtoms();
        Gradient gradient = Gradient::Zero(3, (Index) nAtoms);
        Molecule displaced = molecule;

        for (size_t a = 0; a < nAtoms; a++) {
            const Vector3d origin = molecule.GetAtom(a).GetPos();
            for (int x = 0; x < 3; x++) {
                double E[2];
                for (int sign = 0; sign < 2; sign++) {
                    if (thread && thread->ShouldStop())
                        return std::nullopt;
                    Vector3d position = origin;
                    position[x] += sign == 0 ? step : -step;
                    displaced.GetAtom(a).SetPos(position);
                    const std::optional<double> value = energy(displaced);
                    if (!value || !std::isfinite(*value))
                        return std::nullopt;
                    E[sign] = *value;
                }
                gradient(x, (Index) a) = (E[0] - E[1]) / (2.0 * step);
            }
            displaced.GetAtom(a).SetPos(origin);
            if (console)
                *console << "  Finite-difference gradient: atom " << a + 1 << " of " << nAtoms << " done\n";
        }
        return gradient;
    }
    //
    //
}
