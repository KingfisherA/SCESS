#include <Quantum/Q_PCH.h>
//
#include <bit>
#include <fmt/format.h>
//
#include <boost/math/special_functions/sign.hpp>
//
#include "F12_QMC.h"
#include "Quantum/F12/F12.h"
#include "Quantum/QMC/QMC.h"
#include "Quantum/CI/CI.h"
#include "Quantum/Integrals/IntegralsF12.h"
#include "Quantum/Integrals/IntegralTransforms.h"
//
#include "Tensor/TensorOperations.h"
#include "Tensor/TensorSlice.h"
//
#include <fmt/color.h>

#include "Dahlia/Tools/Threading.h"
#include "Tensor/TensorParallel.h"
#include "Utilities/Profiler.h"
#include "Utilities/Progress.h"
//


//
//
namespace SCESS::F12_QMC {
    //
    //
    using namespace Eigen;
    //
    //
#pragma region CCSD_QMC_MP2_F12 Utilities
    //
    //
    double EvaluateGeminalElement(SlaterDet Dj,
                                  ElectronPair gemPair,
                                  const Tensor4 &V_pqxy,
                                  const Tensor4 &h_pqxy,
                                  uint32_t nAlphaElectrons,
                                  uint32_t nBetaElectrons,
                                  uint32_t numOfAlphaOrbitals,
                                  uint32_t numOfBetaOrbitals) {
        const SlaterDet D0 = SlaterDet::MakeReference(nAlphaElectrons, nBetaElectrons);

        //Geminal electron 1 (alpha) and 2 (beta)
        auto [g1, g2] = gemPair;

        const OrbBitStr alphaRemoved = D0.GetAlphaOrbitals() & ~Dj.GetAlphaOrbitals();
        const OrbBitStr alphaAdded = Dj.GetAlphaOrbitals() & ~D0.GetAlphaOrbitals();
        const OrbBitStr betaRemoved = D0.GetBetaOrbitals() & ~Dj.GetBetaOrbitals();
        const OrbBitStr betaAdded = Dj.GetBetaOrbitals() & ~D0.GetBetaOrbitals();

        //Dj = Phi_{g1 g2}^{pq}; it may only differ from the reference by replacing the alpha orbital g1 and/or the
        //beta orbital g2
        if (std::popcount(alphaRemoved) > 1 || std::popcount(betaRemoved) > 1)
            return 0.0;
        if ((alphaRemoved != 0 && alphaRemoved != (1ULL << g1)) ||
            (betaRemoved != 0 && betaRemoved != (1ULL << g2)))
            return 0.0;

        const int p = alphaRemoved != 0 ? std::countr_zero(alphaAdded) : g1;
        const int q = betaRemoved != 0 ? std::countr_zero(betaAdded) : g2;

        //Phase of Dj relative to the excitor a+_p a+_q a_g2 a_g1 acting on the reference
        const int8_t sign = SlaterDet::CalculateSign(D0, Dj, numOfAlphaOrbitals, numOfBetaOrbitals);

        //<pq| H Q12 S f12 |g1 g2> with the fixed amplitude (SP) geminal S f12|g1 g2> = 3/8 f12|g1 g2> + 1/8 f12|g2 g1>
        return sign * ((3.0 / 8.0) * (V_pqxy(p, q, g1, g2) + h_pqxy(p, q, g1, g2))
                       + (1.0 / 8.0) * (V_pqxy(p, q, g2, g1) + h_pqxy(p, q, g2, g1)));
    }
    //
    ElectronPair GetGeminalElectronPair(Excitor gemExcitor,
                                        uint32_t nAlphaOrbitals,
                                        uint32_t nBetaOrbitals) {
        ElectronPair gemPair = {-1, -1};

        for (int i = 0; i < nAlphaOrbitals; i++)
            if ((1ULL << i) & gemExcitor.GetAlphaOrbitals()) {
                if (gemPair.first == -1)
                    gemPair.first = i;
                else {
                    gemPair.second = i;
                    return gemPair;
                }
            }

        for (int i = 0; i < nBetaOrbitals; i++)
            if ((1ULL << i) & gemExcitor.GetBetaOrbitals()) {
                if (gemPair.first == -1)
                    gemPair.first = i;
                else {
                    gemPair.second = i;
                    return gemPair;
                }
            }

        return gemPair;
    }
    //
    //
#pragma endregion
    //
    //
#pragma region CCSD_QMC_MP2_F12 Implementation
    //
    //
    double CCSD_QMC_MP2_F12(const HF::HF_Wfn &refWfn,
                            const F12::F12MOIntegrals &ints,
                            F12::F12Idxs f12Idxs,
                            std::optional<uint64_t> seed,
                            const DH::Thread *thread,
                            std::stringstream *console) {
        using namespace QMC::CC;
        using QMC::ATTEMPTS_PER_CHUNK;
        using QMC::RNG;

        //Progress goes to the console if there is one, otherwise to stdout (in colour where given)
        auto Out = [console](std::string_view text, std::optional<fmt::text_style> style = std::nullopt) {
            if (console)
                *console << text;
            else if (style)
                fmt::print(*style, "{}", text);
            else
                fmt::print("{}", text);
        };
        auto ShouldStop = [thread]() { return thread && thread->ShouldStop(); };
        constexpr double CANCELLED = std::numeric_limits<double>::quiet_NaN();

        Out("\n\n--- CCSD Quantum Monte Carlo MP2 F12; CCSD[MP2-F12] ---\n\n");


        // -- Parameters for the CCSD_QMC_MP2_F12 procedure --
        //Number of cycles
        constexpr size_t NUM_CYCLES = 100;
        //Number of report cycles
        constexpr size_t NUM_REPORT_CYCLES = 400;
        //Report cycle to start averaging the projected energy (once the shift is varying)
        constexpr size_t START_AVERAGE = 200;
        //Target excip population at which the shift starts to vary
        constexpr int64_t TARGET_POPULATION = 5000;
        //Damping of the shift update
        constexpr double SHIFT_DAMPING = 0.1;
        constexpr int64_t INITIAL_REFERENCE_POPULATION = 100;
        //CCSD truncation level of the excitors
        constexpr uint32_t TRUNCATION_LEVEL = 2;


        //Spatial OBS integrals (the F12 integrals are in physicists' notation); the spin-orbital elements are formed
        //on demand
        const CI::SpinOrbitalIntegrals soInts{
            ints.h.topLeftCorner(f12Idxs.nOBS, f12Idxs.nOBS),
            Integrals::Transforms::ConvertPhysicistsToChemists(ints.eriOBS)
        };
        auto Element = [&soInts, &refWfn](SlaterDet I, SlaterDet J) {
            const auto n = (size_t) refWfn.Occ_Alpha.size();
            return CI::CalculateHamiltonianElement(I, J, n, n, soInts);
        };

        Out("Evaluating F12 T2'(1) Intermediates...\n");
        Tensor2 F_pq;
        TEITensor V_ijxy, C_xyab, X_xywz, B_xywz;
        F12::MP2_F12_Fixed(refWfn, ints, f12Idxs, &F_pq, &V_ijxy, &C_xyab, &X_xywz, &B_xywz);
        TEITensor V_pqxy, h_pqxy;
        F12::EvaluateAdditionalMP2Intermediates(ints, f12Idxs,
                                                &V_pqxy, &h_pqxy);
        Out("Done!\n", fg(fmt::color::green));
        if (ShouldStop())
            return CANCELLED;

        //The number of doubly occupied orbitals
        //Given we are starting with a RHF determinant, the number of alpha=beta which will equal this
        //quantity.
        uint32_t nOccupied = std::distance(refWfn.Occ_Alpha.begin(),
                                           std::ranges::find(refWfn.Occ_Alpha, 0));
        uint32_t nAlphaElectrons = nOccupied;
        uint32_t nBetaElectrons = nOccupied;
        uint32_t nElectrons = nAlphaElectrons + nBetaElectrons;
        uint32_t nSpatialOrbitals = refWfn.Occ_Alpha.size();
        uint32_t nSpinOrbs = nSpatialOrbitals * 2;

        const uint64_t baseSeed = seed ? *seed : QMC::RandomSeed();

        //The reference determinant
        const SlaterDet D0 = SlaterDet::MakeReference(nOccupied, nOccupied);
        //Generate all single and double excitors for CCSD. The first excitor is the reference (the identity).
        std::vector<Excitor> excitors = EnumerateExcitors(D0, nSpinOrbs, nOccupied, nOccupied, TRUNCATION_LEVEL);
        //Number of conventional excitors including the reference
        const uint32_t nConventional = excitors.size();

        //Index of the conventional excitors, and the elements <Di|H|Di> and <D0|H|Di> which are needed for every
        //excitor; the other elements are evaluated as they are needed
        const CI::DeterminantIndex excitorIndex(excitors);
        VectorXd H_Diagonal, H_ReferenceRow;
        EvaluateExcitorElements(excitors, D0, soInts, nSpatialOrbitals, H_Diagonal, H_ReferenceRow);
        //Electronic energy of the reference; the shift is a correlation energy relative to it
        const double H00 = H_Diagonal(0);

        //Add the geminal (MEG) excitors, one for each pair of an alpha and a beta occupied orbital
        uint32_t nGeminalExcitors = 0;
        for (uint32_t i = 0; i < nAlphaElectrons; i++)
            for (uint32_t j = 0; j < nBetaElectrons; j++) {
                Excitor gemExcitor = MakeGeminalExcitor();
                gemExcitor.GetAlphaOrbitals() |= 1ULL << i;
                gemExcitor.GetBetaOrbitals() |= 1ULL << j;

                excitors.push_back(gemExcitor);
                nGeminalExcitors++;
            }

        //The populations of walkers on each of the excitors generated above. The MEG amplitudes are fixed so
        //their populations are never used.
        std::vector<int64_t> excitorWalkers(excitors.size(), 0);
        excitorWalkers[0] = INITIAL_REFERENCE_POPULATION;

        //The cumulative 1/2^(s+1) probability distribution. Clusters larger than the truncation level + 2 cannot
        //couple to the excitor space through the Hamiltonian
        std::vector<double> cumulativeClusterProb =
                GenerateCumulativeClusterProb(std::min(nElectrons, TRUNCATION_LEVEL + 2));

        //Energy shift
        double shift = 0.0;
        double tau = 0.01;
        bool varyShift = false;

        double EProjCycle = 0.0;
        double EProjAverage = 0.0;
        double EProjCycle_F12 = 0.0;
        double EProjAverage_F12 = 0.0;
        size_t nAveraged = 0;
        //Current total population of excips in the system
        int64_t nExcips = CountExcips(excitorWalkers);
        int64_t nExcipsLast = nExcips;

        Out("\n\n| Cycle No.      | E(Proj_CCSD)/Eh| E(Proj_F12)/Eh | E(Proj Tot)/Eh "
            "| E(S)/Eh        | n(Excips)      | n(Excips D0)   |\n");

        //The attempts of a cycle are made in chunks of ATTEMPTS_PER_CHUNK on every hardware thread, each chunk with
        //its own random number stream, list of spawned excips and projected energy sums. These are combined in chunk
        //order once every attempt has been made, so for a given seed the result does not depend on the number of
        //threads.
        using ExcitorSpawn = QMC::Spawn<uint32_t>;
        struct ChunkResult {
            std::vector<ExcitorSpawn> spawns;
            double EProj = 0.0, EProj_F12 = 0.0;
        };
        std::vector<ChunkResult> chunkResults;
        uint64_t cycleIndex = 0;
        SpinningTeam team;

        Profile::Sections sections;
        for (size_t reportCycle = 0; reportCycle < NUM_REPORT_CYCLES; reportCycle++) {
            sections.Next("CCSD-QMC[MP2-F12]/Cycles");
            for (size_t cycle = 0; cycle < NUM_CYCLES; cycle++, cycleIndex++) {
                if (ShouldStop())
                    return CANCELLED;
                const double N0 = (double) excitorWalkers[0];

                //Number of cluster selection attempts this cycle
                int64_t Na = std::max<int64_t>(nExcips, 1);
                if (Na > 100000)
                    Na = 5000;

                //One cluster selection with its spawning and death, appending the changes to the populations and
                //adding to the projected energies
                auto Attempt = [&](RNG &rng, std::vector<uint32_t> &selectedExcitorIndices, ChunkResult &result) {
                    std::vector<ExcitorSpawn> &spawns = result.spawns;
                    double &EProjCluster = result.EProj;
                    double &EProjCluster_F12 = result.EProj_F12;
                    // -- Cluster selection --
                    // A cluster of size s is chosen with probability pSize. A MEG excitor may only be selected in a
                    // cluster of size one; larger clusters are formed from distinct conventional excitors.
                    double pSize = 1.0;
                    const uint32_t s = SampleClusterSize(rng.Uniform(), cumulativeClusterProb, pSize);

                    //Probability of selecting given excitors
                    double pClust = 1.0;
                    selectedExcitorIndices.clear();
                    if (s == 0) {
                        selectedExcitorIndices.push_back(0);
                    } else if (s == 1) {
                        selectedExcitorIndices.push_back(1 + rng.UniformInt((uint32_t) excitors.size() - 1));
                        pClust = 1.0 / (double) (excitors.size() - 1);
                    } else {
                        if (s > nConventional - 1)
                            return;

                        bool repeated = false;
                        for (uint32_t k = 0; k < s && !repeated; k++) {
                            const uint32_t newIdx = 1 + rng.UniformInt(nConventional - 1);
                            //Selecting the same excitor twice ends this attempt (rather than redrawing) so the
                            //probability of every valid cluster remains s! / n^s
                            repeated = std::ranges::find(selectedExcitorIndices, newIdx) !=
                                       selectedExcitorIndices.end();
                            selectedExcitorIndices.push_back(newIdx);
                        }
                        if (repeated)
                            return;

                        pClust = Integrals::Utils::Factorial(s) *
                                 pow(1.0 / (double) (nConventional - 1), s);
                    }

                    const double pSelect = pSize * pClust;

                    if (IsGeminalExcitor(excitors[selectedExcitorIndices[0]])) {
                        // -- MEG cluster --
                        // The MEG amplitude is fixed at one so the cluster carries N_0 excips
                        const ElectronPair gemPair = GetGeminalElectronPair(
                            excitors[selectedExcitorIndices[0]], nAlphaElectrons, nBetaElectrons);
                        const double clusterWeight = N0;

                        //Energy contribution of the MEG from the fixed amplitude MP2-F12 pair energy
                        EProjCluster_F12 += F12::CalculateMP2_F12_FixedEnergyElectronPair(
                            gemPair.first, gemPair.second,
                            F_pq, V_ijxy, X_xywz, B_xywz) / pSelect;

                        //Spawn onto a uniformly chosen conventional (non-reference) excitor
                        const double pExcit = 1.0 / double(nConventional - 1);
                        const uint32_t DjIdx = 1 + rng.UniformInt(nConventional - 1);

                        const double Hj_MEG = EvaluateGeminalElement(excitors[DjIdx] ^ D0,
                                                                     gemPair,
                                                                     V_pqxy,
                                                                     h_pqxy,
                                                                     nAlphaElectrons,
                                                                     nBetaElectrons,
                                                                     nSpatialOrbitals,
                                                                     nSpatialOrbitals);

                        double pSpawn = tau * abs(clusterWeight * Hj_MEG) / (Na * pSelect * pExcit);
                        int64_t nSpawn = static_cast<int64_t>(pSpawn);
                        pSpawn = pSpawn - (double) nSpawn;
                        if (pSpawn > rng.Uniform())
                            nSpawn++;

                        const int spawnSign = -boost::math::sign(Hj_MEG) * boost::math::sign(clusterWeight) *
                                              excitors[DjIdx].GetSign();
                        if (nSpawn != 0)
                            spawns.push_back({DjIdx, spawnSign * nSpawn});

                        //Death/cloning is skipped for a MEG as its amplitude is fixed
                        return;
                    }

                    //Collapse the excitors onto the reference, accounting for the fermionic sign. The cluster
                    //amplitude is t_e = prod_i N_i / N_0.
                    SlaterDet Di = D0;
                    int clusterSign = 1;
                    double clusterAmplitude = 1.0;
                    bool isValidCluster = true;
                    for (uint32_t idx: selectedExcitorIndices) {
                        if (idx != 0)
                            isValidCluster &= ApplyExcitor(excitors[idx], D0, Di, clusterSign, nSpatialOrbitals);
                        clusterAmplitude *= (double) excitorWalkers[idx] / N0;
                    }

                    if (!isValidCluster || clusterAmplitude == 0.0)
                        return;

                    //Clusters beyond the truncation level have no excitor but may still spawn into the excitor space
                    const uint32_t DiIdx = excitorIndex.Find(Di ^ D0);
                    const bool isInExcitorSpace = DiIdx < nConventional;

                    //Signed contribution of this cluster to the coefficient of |Di>, in excips
                    const double clusterWeight = clusterSign * N0 * clusterAmplitude;

                    //Update the projected energy
                    if (isInExcitorSpace && DiIdx != 0)
                        EProjCluster += clusterSign * clusterAmplitude * H_ReferenceRow(DiIdx) / pSelect;

                    // -- Spawning --
                    // A random single or double excitation of |Di> is performed to generate |Dj>. The excitor
                    // of |Dj> changes by dN_j = -tau sign_j H_ji weight, where sign_j is the sign of the excitor
                    // acting on the reference
                    double pExcit = 0.5;
                    SlaterDet Dj = rng.Uniform() < 0.5
                                       ? RandomSingleExcite(Di, rng, nSpatialOrbitals, pExcit)
                                       : RandomDoubleExcite(Di, rng, nSpatialOrbitals, pExcit);
                    const uint32_t DjIdx = excitorIndex.Find(Dj ^ D0);

                    //Cannot spawn onto itself and check J is valid
                    if (!(Dj == Di) && DjIdx < nConventional) {
                        const double Hji = Element(Dj, Di);

                        double pSpawn = tau * abs(clusterWeight * Hji) / (Na * pSelect * pExcit);
                        int64_t nSpawn = static_cast<int64_t>(pSpawn);
                        pSpawn = pSpawn - (double) nSpawn;
                        if (pSpawn > rng.Uniform())
                            nSpawn++;

                        const int spawnSign = -boost::math::sign(Hji) * boost::math::sign(clusterWeight) *
                                              excitors[DjIdx].GetSign();
                        if (nSpawn != 0)
                            spawns.push_back({DjIdx, spawnSign * nSpawn});
                    }

                    if (!isInExcitorSpace)
                        return;

                    // -- Death --
                    // dN_i = -tau sign_i (H_ii - H_00 - S) weight
                    const double Hii = H_Diagonal(DiIdx) - H00;

                    double pCloneDeath = tau * abs(clusterWeight) * (Hii - shift) / (Na * pSelect);
                    int64_t nKill = static_cast<int64_t>(pCloneDeath);
                    pCloneDeath = pCloneDeath - static_cast<double>(nKill);
                    if (abs(pCloneDeath) > rng.Uniform()) {
                        if (pCloneDeath > 0.0)
                            nKill++;
                        else
                            nKill--;
                    }

                    if (nKill != 0)
                        spawns.push_back({DiIdx, -nKill * boost::math::sign(clusterWeight) * excitors[DiIdx].GetSign()});
                };

                const size_t nChunks = (size_t) ((Na + ATTEMPTS_PER_CHUNK - 1) / ATTEMPTS_PER_CHUNK);
                if (chunkResults.size() < nChunks)
                    chunkResults.resize(nChunks);
                team.ParallelFor(nChunks, [&](size_t chunk, int) {
                    RNG rng(baseSeed, cycleIndex, chunk);
                    //Filled locally and swapped in once, as neighbouring chunks' results share cache lines
                    ChunkResult result;
                    result.spawns.swap(chunkResults[chunk].spawns);
                    result.spawns.clear();
                    std::vector<uint32_t> selection;
                    const int64_t first = (int64_t) chunk * ATTEMPTS_PER_CHUNK;
                    const int64_t last = std::min(Na, first + ATTEMPTS_PER_CHUNK);
                    for (int64_t attempt = first; attempt < last; attempt++)
                        Attempt(rng, selection, result);
                    std::swap(chunkResults[chunk], result);
                });

                // -- Annihilation --
                // Pairs of particles with opposite signs on the same excitor are removed. Spawns onto the MEG excitors
                // are never made, so only the conventional excitors change.
                double EProjCluster = 0.0;
                double EProjCluster_F12 = 0.0;
                for (size_t chunk = 0; chunk < nChunks; chunk++) {
                    for (const auto &[I, n]: chunkResults[chunk].spawns) {
                        nExcips -= std::abs(excitorWalkers[I]);
                        excitorWalkers[I] += n;
                        nExcips += std::abs(excitorWalkers[I]);
                    }
                    EProjCluster += chunkResults[chunk].EProj;
                    EProjCluster_F12 += chunkResults[chunk].EProj_F12;
                }

                if (excitorWalkers[0] == 0) {
                    excitorWalkers[0] = INITIAL_REFERENCE_POPULATION;
                    nExcips += INITIAL_REFERENCE_POPULATION;
                }

                //Update the cycle averages for the projected energy
                EProjCycle += EProjCluster / static_cast<double>(Na);
                EProjCycle_F12 += EProjCluster_F12 / static_cast<double>(Na);
            }

            sections.Next("CCSD-QMC[MP2-F12]/Report");
            double EProj = (EProjCycle / NUM_CYCLES) + refWfn.E_HF;
            double EProj_F12 = EProjCycle_F12 / NUM_CYCLES;

            EProjCycle = 0.0;
            EProjCycle_F12 = 0.0;

            if (!varyShift && nExcips >= TARGET_POPULATION)
                varyShift = true;
            else if (varyShift && nExcipsLast != 0 && nExcips != 0)
                shift -= SHIFT_DAMPING / (tau * NUM_CYCLES) * log((double) nExcips / (double) nExcipsLast);

            if (varyShift && reportCycle >= START_AVERAGE) {
                EProjAverage += EProj;
                EProjAverage_F12 += EProj_F12;
                nAveraged++;
            }

            Out(fmt::format(" {:<16} {:<16.8} {:<16.8} {:<16.8} {:<16.8} {:<16} {:<16} \n",
                            reportCycle,
                            EProj,
                            EProj_F12,
                            EProj + EProj_F12,
                            shift,
                            nExcips,
                            excitorWalkers[0]));
            Progress::Report(Progress::QMC_PLOT, "E(Proj CCSD)", (double) reportCycle, EProj);
            Progress::Report(Progress::QMC_PLOT, "E(Proj total)", (double) reportCycle, EProj + EProj_F12);
            Progress::Report(Progress::QMC_PLOT, "Shift", (double) reportCycle, refWfn.E_HF + shift);
            Progress::Report(Progress::F12_PLOT, "E(Proj F12)", (double) reportCycle, EProj_F12);
            Progress::Report(Progress::POPULATION_PLOT, "Excips", (double) reportCycle, (double) nExcips);
            Progress::Report(Progress::POPULATION_PLOT, "Reference excips", (double) reportCycle,
                             (double) excitorWalkers[0]);
            if (nAveraged != 0)
                Progress::Report(Progress::QMC_PLOT, "E(Proj total) average", (double) reportCycle,
                                 (EProjAverage + EProjAverage_F12) / double(nAveraged));

            nExcipsLast = nExcips;
        }

        Out("\n\n");
        if (!console)
            PrintCCQMCWavefunction(std::vector<int64_t>(excitorWalkers.begin(),
                                                    excitorWalkers.begin() + nConventional));

        if (nAveraged == 0) {
            Out("!!! No projected energies were averaged (population never reached the target) !!!\n",
                fg(fmt::color::crimson));
            return std::numeric_limits<double>::quiet_NaN();
        }

        return (EProjAverage + EProjAverage_F12) / double(nAveraged);
    }
    //
    //
#pragma endregion
    //
    //
}
