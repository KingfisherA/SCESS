#include <Quantum/Q_PCH.h>
//
#include "Gradients.h"
//
#include <libint2.hpp>
//
#include "Dahlia/Tools/Threading.h"
#include "Quantum/Basis/BasisSet.h"
#include "Quantum/HF/HF.h"
#include "Quantum/Molecule.h"
#include "Tensor/TensorParallel.h"
#include "Utilities/Profiler.h"

//
//
namespace SCESS::Gradients {
    //
    //
    using namespace Eigen;
    using libint2::Shell;
    using libint2::Operator;
    //
    //
    namespace {
        //Shell quartets whose Schwarz bound times the largest density product is below this are skipped
        constexpr double SCREENING_THRESHOLD = 1e-13;
        //
        //What the SCF gradient needs from the shells
        struct ShellData {
            std::vector<Shell> shells;
            std::vector<size_t> first;
            std::vector<long> atom;
            size_t maxNprim = 0;
            int maxL = 0;
        };
        //
        ShellData MakeShellData(const BasisSet &basis, const Molecule &molecule) {
            ShellData data;
            data.shells = basis.GetShells();
            const libint2::BasisSet obs(data.shells);
            data.first = obs.shell2bf();
            data.atom = obs.shell2atom(molecule.GetAtomsLibInt());
            data.maxNprim = obs.max_nprim();
            data.maxL = (int) obs.max_l();
            for (const long a: data.atom)
                if (a < 0)
                    throw std::runtime_error("SCF gradient: a basis function is not centred on an atom");
            return data;
        }
        //
        //sum over the functions of D (or W) times the first derivatives of a one-electron operator, added to the
        //gradient. The derivative shell sets are those of the two basis function centres followed by those of any
        //point charges (the nuclei of the nuclear attraction operator).
        template<typename... Params>
        void AddOneElectron(const ShellData &data, const MatrixXd &M, Operator op, Gradient &gradient,
                            const Params &... params) {
            const size_t nShells = data.shells.size();
            const libint2::Engine prototype(op, data.maxNprim, data.maxL, 1, std::numeric_limits<double>::epsilon(),
                                            params...);
            std::vector<libint2::Engine> engines(NumComputeThreads(), prototype);
            std::vector<Gradient> partial(NumComputeThreads(), Gradient::Zero(3, gradient.cols()));

            ParallelForDynamic(nShells, [&](size_t s1, int thread) {
                libint2::Engine &engine = engines[thread];
                const auto &results = engine.results();
                Gradient &g = partial[thread];
                const Index n1 = (Index) data.shells[s1].size(), bf1 = (Index) data.first[s1];

                for (size_t s2 = 0; s2 <= s1; s2++) {
                    const Index n2 = (Index) data.shells[s2].size(), bf2 = (Index) data.first[s2];
                    engine.compute(data.shells[s1], data.shells[s2]);
                    //The (s2, s1) block is the transpose, so it adds the same amount
                    const double degeneracy = s1 == s2 ? 1.0 : 2.0;

                    for (size_t d = 0; d < results.size(); d++) {
                        const double *ints = results[d];
                        if (ints == nullptr)
                            continue;
                        double sum = 0.0;
                        for (Index f1 = 0, f12 = 0; f1 < n1; f1++)
                            for (Index f2 = 0; f2 < n2; f2++, f12++)
                                sum += M(bf1 + f1, bf2 + f2) * ints[f12];

                        const size_t centre = d / 3;
                        const Index atom = centre == 0 ? data.atom[s1] : centre == 1 ? data.atom[s2] : centre - 2;
                        g((Index) (d % 3), atom) += degeneracy * sum;
                    }
                }
            });

            for (const Gradient &g: partial)
                gradient += g;
        }
        //
        //Largest |D| over the functions of each pair of shells
        MatrixXd ShellMaxima(const ShellData &data, const MatrixXd &D) {
            const Index nShells = (Index) data.shells.size();
            MatrixXd maxima(nShells, nShells);
            for (Index s1 = 0; s1 < nShells; s1++)
                for (Index s2 = 0; s2 < nShells; s2++)
                    maxima(s1, s2) = D.block((Index) data.first[s1], (Index) data.first[s2],
                                             (Index) data.shells[s1].size(), (Index) data.shells[s2].size())
                            .cwiseAbs().maxCoeff();
            return maxima;
        }
        //
        //Q(s1, s2) = sqrt(max |(ab|ab)|) over the quartet (s1 s2|s1 s2), which bounds |(ab|cd)| <= Q(s1 s2) Q(s3 s4)
        MatrixXd SchwarzFactors(const ShellData &data) {
            const size_t nShells = data.shells.size();
            const libint2::Engine prototype(Operator::coulomb, data.maxNprim, data.maxL, 0,
                                            std::numeric_limits<double>::epsilon());
            std::vector<libint2::Engine> engines(NumComputeThreads(), prototype);

            MatrixXd Q = MatrixXd::Zero((Index) nShells, (Index) nShells);
            ParallelForDynamic(nShells, [&](size_t s1, int thread) {
                libint2::Engine &engine = engines[thread];
                for (size_t s2 = 0; s2 <= s1; s2++) {
                    engine.compute(data.shells[s1], data.shells[s2], data.shells[s1], data.shells[s2]);
                    const double *ints = engine.results()[0];
                    double largest = 0.0;
                    if (ints != nullptr) {
                        const size_t n = data.shells[s1].size() * data.shells[s2].size();
                        for (size_t f = 0; f < n * n; f++)
                            largest = std::max(largest, std::abs(ints[f]));
                    }
                    Q((Index) s1, (Index) s2) = Q((Index) s2, (Index) s1) = std::sqrt(largest);
                }
            });
            return Q;
        }
        //
        //1/2 sum Gamma(mn, ls) d(mn|ls)/dx with the (symmetrised) two-particle density of a determinant,
        //  Gamma = Dt_mn Dt_ls - 1/2 sum_spin (Ds_ml Ds_ns + Ds_ms Ds_nl)
        //over the unique shell quartets, each weighted by its permutational degeneracy
        bool AddTwoElectron(const ShellData &data, const MatrixXd &Da, const MatrixXd &Db, Gradient &gradient,
                            const DH::Thread *thread) {
            const size_t nShells = data.shells.size();
            const MatrixXd Dt = Da + Db;
            const MatrixXd Q = SchwarzFactors(data);
            const MatrixXd Dmax = ShellMaxima(data, Dt);

            const libint2::Engine prototype(Operator::coulomb, data.maxNprim, data.maxL, 1,
                                            std::numeric_limits<double>::epsilon());
            std::vector<libint2::Engine> engines(NumComputeThreads(), prototype);
            std::vector<Gradient> partial(NumComputeThreads(), Gradient::Zero(3, gradient.cols()));

            //The largest (most expensive) items are handed out first
            ParallelForDynamic(nShells, [&](size_t item, int threadIdx) {
                if (thread && thread->ShouldStop())
                    return;
                const size_t s1 = nShells - 1 - item;
                libint2::Engine &engine = engines[threadIdx];
                const auto &results = engine.results();
                Gradient &g = partial[threadIdx];
                const Index n1 = (Index) data.shells[s1].size(), bf1 = (Index) data.first[s1];

                for (size_t s2 = 0; s2 <= s1; s2++) {
                    const Index n2 = (Index) data.shells[s2].size(), bf2 = (Index) data.first[s2];
                    for (size_t s3 = 0; s3 <= s1; s3++) {
                        const Index n3 = (Index) data.shells[s3].size(), bf3 = (Index) data.first[s3];
                        const size_t s4Max = s3 == s1 ? s2 : s3;
                        for (size_t s4 = 0; s4 <= s4Max; s4++) {
                            const Index n4 = (Index) data.shells[s4].size(), bf4 = (Index) data.first[s4];

                            const auto i1 = (Index) s1, i2 = (Index) s2, i3 = (Index) s3, i4 = (Index) s4;
                            const double densityBound = std::max({
                                Dmax(i1, i2) * Dmax(i3, i4), Dmax(i1, i3) * Dmax(i2, i4), Dmax(i1, i4) * Dmax(i2, i3)
                            });
                            if (Q(i1, i2) * Q(i3, i4) * densityBound < SCREENING_THRESHOLD)
                                continue;

                            engine.compute(data.shells[s1], data.shells[s2], data.shells[s3], data.shells[s4]);
                            if (results[0] == nullptr)
                                continue;

                            const double degeneracy = (s1 == s2 ? 1.0 : 2.0) * (s3 == s4 ? 1.0 : 2.0) *
                                                      (s1 == s3 ? (s2 == s4 ? 1.0 : 2.0) : 2.0);

                            //sum over the functions of Gamma times each of the 12 derivative shell sets
                            double sums[12] = {};
                            for (Index f1 = 0, f1234 = 0; f1 < n1; f1++) {
                                const Index m = bf1 + f1;
                                for (Index f2 = 0; f2 < n2; f2++) {
                                    const Index n = bf2 + f2;
                                    for (Index f3 = 0; f3 < n3; f3++) {
                                        const Index l = bf3 + f3;
                                        for (Index f4 = 0; f4 < n4; f4++, f1234++) {
                                            const Index s = bf4 + f4;
                                            const double gamma = Dt(m, n) * Dt(l, s) - 0.5 * (
                                                                     Da(m, l) * Da(n, s) + Da(m, s) * Da(n, l) +
                                                                     Db(m, l) * Db(n, s) + Db(m, s) * Db(n, l));
                                            for (int d = 0; d < 12; d++)
                                                sums[d] += gamma * results[d][f1234];
                                        }
                                    }
                                }
                            }

                            const long centres[4] = {data.atom[s1], data.atom[s2], data.atom[s3], data.atom[s4]};
                            for (int d = 0; d < 12; d++)
                                g(d % 3, centres[d / 3]) += 0.5 * degeneracy * sums[d];
                        }
                    }
                }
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
            throw std::invalid_argument("SCF gradient: the basis set must be loaded by name (libint2 shells)");

        const ShellData data = MakeShellData(basis, molecule);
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

        Gradient gradient = NuclearRepulsion(molecule);
        AddOneElectron(data, Dt, Operator::kinetic, gradient);
        AddOneElectron(data, Dt, Operator::nuclear, gradient, libint2::make_point_charges(molecule.GetAtomsLibInt()));
        AddOneElectron(data, -W, Operator::overlap, gradient);
        if (thread && thread->ShouldStop())
            return std::nullopt;

        if (!AddTwoElectron(data, Da, Db, gradient, thread))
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
