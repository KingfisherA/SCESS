#include <Quantum/Q_PCH.h>
#include <algorithm>
#include <numeric>
#include <set>
#include <stdexcept>
#include <unsupported/Eigen/MatrixFunctions>

#include "MCSCF.h"
#include "Quantum/CI/StringCI.h"
#include "Quantum/HF/HF.h"
#include "Quantum/Integrals/Integrals.h"
#include "Quantum/Integrals/IntegralTransforms.h"
#include "Quantum/Molecule.h"
#include "Tensor/TensorOperations.h"
#include "Tensor/TensorSlice.h"


//
//
namespace SCESS::MCSCF {
    //
    using namespace Eigen;
    //
    //
    OrbitalPartition SelectActiveSpace(size_t nAlpha, size_t nBeta, Index nOrbitals, const CASOptions &options) {
        const int ne = options.nActiveElectrons, no = options.nActiveOrbitals;
        if (ne < 0 || no < 0)
            throw std::invalid_argument("The active space (electrons, orbitals) must be given, e.g. --cas 6,6");
        const long N = (long) (nAlpha + nBeta);
        if (ne > N)
            throw std::invalid_argument("The active space has " + std::to_string(ne) + " electrons but the molecule "
                                        "only " + std::to_string(N));
        if ((N - ne) % 2 != 0)
            throw std::invalid_argument("The " + std::to_string(N - ne) + " electrons outside the active space must "
                                        "pair into doubly occupied orbitals (an even number)");
        if (no > MAX_ACTIVE_ORBITALS)
            throw std::invalid_argument("At most " + std::to_string(MAX_ACTIVE_ORBITALS) + " active orbitals are "
                                        "supported");

        OrbitalPartition partition;
        partition.nInactive = (N - ne) / 2;
        partition.nActive = no;
        partition.nAlphaActive = (int) ((long) nAlpha - partition.nInactive);
        partition.nBetaActive = (int) ((long) nBeta - partition.nInactive);
        if (partition.nBetaActive < 0)
            throw std::invalid_argument("The active space must hold every unpaired electron: at least " +
                                        std::to_string(nAlpha - nBeta) + " active electrons are needed for this "
                                        "multiplicity");
        if (partition.nAlphaActive > no)
            throw std::invalid_argument(std::to_string(ne) + " electrons (" + std::to_string(partition.nAlphaActive) +
                                        " alpha) do not fit in " + std::to_string(no) + " active orbitals");
        if (partition.nInactive + no > nOrbitals)
            throw std::invalid_argument("The " + std::to_string(partition.nInactive) + " inactive and " +
                                        std::to_string(no) + " active orbitals exceed the " +
                                        std::to_string(nOrbitals) + " orbitals of the basis set");
        partition.nVirtual = nOrbitals - partition.nInactive - no;

        if (!options.activeOrbitals.empty()) {
            if ((int) options.activeOrbitals.size() != no)
                throw std::invalid_argument("The list of active orbitals has " +
                                            std::to_string(options.activeOrbitals.size()) + " entries but the active "
                                            "space " + std::to_string(no) + " orbitals");
            std::set<int> unique;
            for (const int orbital: options.activeOrbitals) {
                if (orbital < 0 || orbital >= nOrbitals)
                    throw std::invalid_argument("Active orbital " + std::to_string(orbital + 1) + " is not one of the " +
                                                std::to_string(nOrbitals) + " orbitals");
                if (!unique.insert(orbital).second)
                    throw std::invalid_argument("Active orbital " + std::to_string(orbital + 1) + " is listed twice");
            }
        }

        partition.nDeterminants = CI::NumDeterminants((uint32_t) no, (uint32_t) partition.nAlphaActive,
                                                      (uint32_t) partition.nBetaActive);
        if (partition.nDeterminants > MAX_DETERMINANTS)
            throw std::invalid_argument("The active space has " + std::to_string((long long) partition.nDeterminants) +
                                        " determinants, more than the limit of " +
                                        std::to_string((long long) MAX_DETERMINANTS));
        if (options.root < 0 || options.root >= partition.nDeterminants)
            throw std::invalid_argument("Root " + std::to_string(options.root) + " does not exist in an active space "
                                        "of " + std::to_string((long long) partition.nDeterminants) + " determinants");
        if (!options.stateWeights.empty()) {
            if ((double) options.stateWeights.size() > partition.nDeterminants)
                throw std::invalid_argument("More states are averaged than the active space has determinants");
            if (std::accumulate(options.stateWeights.begin(), options.stateWeights.end(), 0.0) <= 0.0 ||
                std::ranges::any_of(options.stateWeights, [](double w) { return w < 0.0; }))
                throw std::invalid_argument("The state weights must be non-negative with a positive sum");
        }
        return partition;
    }
    //
    namespace {
        std::vector<std::string> SplitList(std::string text) {
            for (char &c: text)
                if (c == '(' || c == ')' || c == '[' || c == ']' || c == ',' || c == ';')
                    c = ' ';
            std::stringstream stream(text);
            std::vector<std::string> items;
            std::string item;
            while (stream >> item)
                items.push_back(item);
            return items;
        }

        int ParseInteger(const std::string &text) {
            size_t used = 0;
            int value = 0;
            try {
                value = std::stoi(text, &used);
            } catch (const std::exception &) {
                used = 0;
            }
            if (used != text.size() || text.empty())
                throw std::invalid_argument("'" + text + "' is not an integer");
            return value;
        }
    }
    //
    std::pair<int, int> ParseActiveSpace(const std::string &text) {
        const std::vector<std::string> items = SplitList(text);
        if (items.size() != 2)
            throw std::invalid_argument("The active space '" + text + "' must be electrons,orbitals (e.g. 6,6)");
        const int ne = ParseInteger(items[0]), no = ParseInteger(items[1]);
        if (ne < 0 || no < 0)
            throw std::invalid_argument("The active space '" + text + "' must not be negative");
        return {ne, no};
    }
    //
    std::vector<int> ParseOrbitalList(const std::string &text) {
        std::vector<int> orbitals;
        for (const std::string &item: SplitList(text)) {
            const int orbital = ParseInteger(item);
            if (orbital < 1)
                throw std::invalid_argument("Orbital numbers start at 1 ('" + item + "')");
            orbitals.push_back(orbital - 1);
        }
        return orbitals;
    }
    //
    std::string MethodName(bool scf, int nActiveElectrons, int nActiveOrbitals) {
        return std::string(scf ? "CASSCF(" : "CASCI(") + std::to_string(nActiveElectrons) + "," +
               std::to_string(nActiveOrbitals) + ")";
    }
    //
    //
    bool UsesNaturalOrbitals(const Molecule &molecule, const CASOptions &options) {
        switch (options.guess) {
            case Guess::RHF:
                return false;
            case Guess::UNO:
                return true;
            default:
                return molecule.GetNoAlphaElectrons() != molecule.GetNoBetaElectrons();
        }
    }
    //
    StartingOrbitals StartingOrbitalsFromRHF(const HF::HF_Wfn &rhf) {
        return StartingOrbitals{rhf.C_Alpha, rhf.Ep_Alpha, false, rhf.E_HF, "RHF"};
    }
    //
    StartingOrbitals MakeStartingOrbitals(const Integrals::MolInts &mints, const Molecule &molecule,
                                          const CASOptions &options, const DH::Thread *thread,
                                          std::stringstream *console) {
        molecule.ValidateSpin();
        const size_t N = molecule.GetNoElectrons();
        const size_t nAlpha = molecule.GetNoAlphaElectrons(), nBeta = molecule.GetNoBetaElectrons();
        const double Vnn = molecule.CalculateVnn();

        if (!UsesNaturalOrbitals(molecule, options)) {
            if (N % 2 != 0)
                throw std::invalid_argument("RHF starting orbitals need an even number of electrons");
            if (console)
                *console << "Starting orbitals: canonical RHF orbitals\n";
            const HF::HF_Wfn rhf = HF::RHF(mints, (uint32_t) (N / 2), Vnn, options.scfConvergence,
                                           options.scfMaxIterations, thread, console);
            return StartingOrbitalsFromRHF(rhf);
        }

        if (console)
            *console << "Starting orbitals: natural orbitals of UHF (" << nAlpha << " alpha, " << nBeta <<
                    " beta electrons)\n";
        const HF::HF_Wfn uhf = HF::UHF(mints, (uint32_t) nAlpha, (uint32_t) nBeta, Vnn, options.scfConvergence,
                                       options.scfMaxIterations, thread, console);
        StartingOrbitals start;
        start.E_reference = uhf.E_HF;
        start.referenceName = "UHF";
        start.natural = true;
        if (uhf.C_Alpha.size() == 0)
            return start;

        //D = D_alpha + D_beta; S D S c = n S c gives the natural orbitals c (S-orthonormal) and occupations n
        const MatrixXd D = uhf.C_Alpha.leftCols((Index) nAlpha) * uhf.C_Alpha.leftCols((Index) nAlpha).transpose() +
                           uhf.C_Beta.leftCols((Index) nBeta) * uhf.C_Beta.leftCols((Index) nBeta).transpose();
        const MatrixXd &S = mints.S;
        const GeneralizedSelfAdjointEigenSolver<MatrixXd> solver(S * D * S, S);
        const Index n = S.rows();
        MatrixXd natural(n, n);
        VectorXd occupations(n);
        for (Index k = 0; k < n; k++) {
            natural.col(k) = solver.eigenvectors().col(n - 1 - k);
            occupations(k) = solver.eigenvalues()(n - 1 - k);
        }
        if (console) {
            *console << "UHF natural occupations (fractional):";
            for (Index k = 0; k < n; k++)
                if (occupations(k) > 0.002 && occupations(k) < 1.998)
                    *console << " " << k + 1 << ":" << std::fixed << std::setprecision(4) << occupations(k);
            *console << std::defaultfloat << std::setprecision(6) << "\n";
        }

        //Quasi-canonical orbitals of the spin-averaged Fock matrix within the (nearly) doubly occupied, singly
        //occupied and empty natural orbitals, so that the orbitals are in energy order within each block as from
        //ROHF (an occupation order splits degenerate pairs among the weakly occupied orbitals)
        const MatrixXd F = 0.5 * (uhf.F_Alpha + uhf.F_Beta);
        start.C.resize(n, n);
        start.values.resize(n);
        const Index blocks[][2] = {{0, (Index) nBeta}, {(Index) nBeta, (Index) (nAlpha - nBeta)},
                                   {(Index) nAlpha, n - (Index) nAlpha}};
        for (const auto &[first, size]: blocks) {
            if (size == 0)
                continue;
            const MatrixXd block = natural.middleCols(first, size);
            const SelfAdjointEigenSolver<MatrixXd> fock(block.transpose() * F * block);
            start.C.middleCols(first, size) = block * fock.eigenvectors();
            start.values.segment(first, size) = fock.eigenvalues();
        }
        return start;
    }
    //
    MatrixXd OrderColumns(const StartingOrbitals &start, const OrbitalPartition &partition,
                          const CASOptions &options, std::stringstream *console) {
        const MatrixXd &C = start.C;
        const Index nI = partition.nInactive, nA = partition.nActive, nMO = C.cols();
        if (options.activeOrbitals.empty()) {
            //Degenerate orbitals on either side of the boundary of the active space (e.g. half of a pi pair)
            auto Warn = [&](Index below) {
                if (below < 0 || below + 1 >= nMO || !console)
                    return;
                if (std::abs(start.values(below) - start.values(below + 1)) < 1e-5)
                    *console << "!!! Orbitals " << below + 1 << " and " << below + 2 << " are degenerate but the "
                            "active space separates them; choose the active orbitals with --active !!!\n";
            };
            if (nA > 0) {
                Warn(nI - 1);
                Warn(nI + nA - 1);
            }
            return C;
        }

        std::vector<int> active = options.activeOrbitals;
        std::ranges::sort(active);
        std::vector<Index> order;
        std::vector<Index> others;
        for (Index k = 0; k < nMO; k++)
            if (!std::ranges::binary_search(active, (int) k))
                others.push_back(k);
        order.insert(order.end(), others.begin(), others.begin() + nI);
        for (const int a: active)
            order.push_back(a);
        order.insert(order.end(), others.begin() + nI, others.end());

        MatrixXd ordered(C.rows(), nMO);
        for (Index k = 0; k < nMO; k++)
            ordered.col(k) = C.col(order[k]);
        return ordered;
    }
    //
    //
    ActiveHamiltonian BuildActiveHamiltonian(const Integrals::MolInts &mints, const MatrixXd &C,
                                             const OrbitalPartition &partition, double Vnn, bool withPaaa) {
        using namespace Integrals::Transforms;
        const Index nI = partition.nInactive, nA = partition.nActive, nMO = C.cols();
        const MatrixXd h = mints.T + mints.V;

        ActiveHamiltonian ham;
        ham.FI_AO = h;
        double coreEnergy = 0.0;
        if (nI > 0) {
            const MatrixXd Dc = 2.0 * C.leftCols(nI) * C.leftCols(nI).transpose();
            ham.FI_AO += CoulombMatrix(mints.eri, Dc) - 0.5 * ExchangeMatrix(mints.eri, Dc);
            coreEnergy = 0.5 * Dc.cwiseProduct(h + ham.FI_AO).sum();
        }
        ham.E_core = Vnn + coreEnergy;

        const MatrixXd Ca = C.middleCols(nI, nA);
        ham.h = Ca.transpose() * ham.FI_AO * Ca;
        if (nA == 0) {
            ham.aaaa.resize(0, 0, 0, 0);
            ham.paaa.resize(nMO, 0, 0, 0);
            return ham;
        }
        if (withPaaa) {
            ham.paaa = TransformTEI(mints.eri, C, Ca, Ca, Ca);
            enum { p, u, v, w };
            const TensorSliceIndices active{{p, {nI, nA}}, {u, {0, nA}}, {v, {0, nA}}, {w, {0, nA}}};
            ham.aaaa = Slice<Indices<p, u, v, w> >(active, ham.paaa);
        } else
            ham.aaaa = TransformTEI(mints.eri, Ca, Ca, Ca, Ca);
        return ham;
    }
    //
    //
    std::vector<std::pair<Index, Index> > RotationPairs(const OrbitalPartition &partition) {
        const Index nI = partition.nInactive, nA = partition.nActive, nV = partition.nVirtual;
        std::vector<std::pair<Index, Index> > pairs;
        pairs.reserve(nA * nI + nV * nI + nV * nA);
        for (Index t = nI; t < nI + nA; t++)
            for (Index i = 0; i < nI; i++)
                pairs.emplace_back(t, i);
        for (Index a = nI + nA; a < nI + nA + nV; a++)
            for (Index i = 0; i < nI; i++)
                pairs.emplace_back(a, i);
        for (Index a = nI + nA; a < nI + nA + nV; a++)
            for (Index t = nI; t < nI + nA; t++)
                pairs.emplace_back(a, t);
        return pairs;
    }
    //
    MatrixXd RotateOrbitals(const MatrixXd &C, const MatrixXd &S, const OrbitalPartition &partition,
                            const VectorXd &kappa) {
        const Index nMO = C.cols();
        const auto pairs = RotationPairs(partition);
        MatrixXd K = MatrixXd::Zero(nMO, nMO);
        for (size_t k = 0; k < pairs.size(); k++) {
            K(pairs[k].first, pairs[k].second) = kappa((Index) k);
            K(pairs[k].second, pairs[k].first) = -kappa((Index) k);
        }
        const MatrixXd U = K.exp();
        MatrixXd rotated = C * U;
        //Lowdin re-orthonormalisation against the rounding of the exponential
        const SelfAdjointEigenSolver<MatrixXd> overlap(rotated.transpose() * S * rotated);
        rotated = rotated * (overlap.eigenvectors() * overlap.eigenvalues().cwiseInverse().cwiseSqrt().asDiagonal() *
                             overlap.eigenvectors().transpose());
        return rotated;
    }
    //
    //
}
