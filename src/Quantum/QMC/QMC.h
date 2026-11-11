#pragma once
#include <cstdint>
#include <functional>
#include <optional>
#include <random>
//
#include "Quantum/CI/CI.h"
//


namespace DH {
    class Thread;
}

namespace SCESS::HF {
    struct HF_Wfn;
}

namespace SCESS::CI {
    class SlaterDet;
}

namespace SCESS::Integrals {
    struct MolInts;
}

//
//
namespace SCESS::QMC {
    using SlaterDet = CI::SlaterDet;
    using Excitor = CI::SlaterDet;
    using OrbBitStr = CI::OrbBitStr;
    using HF_Wfn = HF::HF_Wfn;
    using TEITensor = Eigen::Tensor<double, 4>;
    //Called after every report cycle with the cycle number and the projected energy. It is called from the thread
    //running the calculation.
    using ProjEnergyCallback = std::function<void(size_t reportCycle, double projectedEnergy)>;
    //
    //xoshiro256++ (Blackman & Vigna), a small and fast generator with a period of 2^256 - 1. The QMC methods split
    //each cycle into chunks of work with one generator each, seeded by hashing (seed, stream, substream), so that the
    //random numbers of a chunk do not depend on which thread runs it or when.
    class RNG {
    public:
        using result_type = uint64_t;

        explicit RNG(uint64_t seed, uint64_t stream = 0, uint64_t substream = 0) {
            uint64_t key = Mix(seed);
            key = Mix(key ^ Mix(stream + 0x6A09E667F3BCC909ULL));
            key = Mix(key ^ Mix(substream + 0xBB67AE8584CAA73BULL));
            for (uint64_t &s: mState)
                s = SplitMix64(key);
        }

        static constexpr result_type min() { return 0; }
        static constexpr result_type max() { return ~result_type(0); }

        result_type operator()() {
            const uint64_t result = Rotl(mState[0] + mState[3], 23) + mState[0];
            const uint64_t t = mState[1] << 17;
            mState[2] ^= mState[0];
            mState[3] ^= mState[1];
            mState[1] ^= mState[2];
            mState[0] ^= mState[3];
            mState[2] ^= t;
            mState[3] = Rotl(mState[3], 45);
            return result;
        }

        //Uniform in [0, 1) with 53 random bits
        double Uniform() { return (double) ((*this)() >> 11) * 0x1.0p-53; }

        //Uniform integer in [0, n) for n > 0, without bias (Lemire's multiply-shift with rejection)
        uint32_t UniformInt(uint32_t n) {
            uint64_t m = ((*this)() >> 32) * n;
            if ((uint32_t) m < n) {
                const uint32_t threshold = (0u - n) % n;
                while ((uint32_t) m < threshold)
                    m = ((*this)() >> 32) * n;
            }
            return (uint32_t) (m >> 32);
        }

    private:
        static uint64_t Rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }

        //The SplitMix64 finaliser, a bijective mixing of 64 bits
        static uint64_t Mix(uint64_t z) {
            z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
            z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
            return z ^ (z >> 31);
        }

        static uint64_t SplitMix64(uint64_t &x) { return Mix(x += 0x9E3779B97F4A7C15ULL); }

        uint64_t mState[4];
    };
    //
    //A seed from the operating system's entropy source, for runs without a fixed seed
    inline uint64_t RandomSeed() {
        std::random_device device;
        return (uint64_t(device()) << 32) ^ uint64_t(device());
    }
    //
    //A change to the population of one excitor or determinant, made in a cycle's spawning and death steps and added
    //to the populations in the annihilation step
    template<class Key>
    struct Spawn {
        Key target;
        int64_t excips;
    };
    //
    //Number of spawning attempts (or, for FCIQMC, of walkers) handled by each random number stream of a cycle
    constexpr int64_t ATTEMPTS_PER_CHUNK = 256;
    //
    //
    namespace FCI {
        //Full CI quantum monte carlo. Every walker attempts one spawn per step onto a random single or double
        //excitation; only the occupied determinants are stored and the Hamiltonian elements are evaluated from the
        //spatial integrals as needed. seed defaults to one from RandomSeed().
        double FCIQMC(const HF_Wfn &rhfWfn,
                      const Integrals::MolInts &mints,
                      double Vnn,
                      const DH::Thread *thread = nullptr,
                      std::stringstream *console = nullptr,
                      const ProjEnergyCallback &onReportCycle = {},
                      std::optional<uint64_t> seed = std::nullopt);
    }

    //
    //
    namespace CC {
        // Unlinked coupled-cluster quantum monte carlo. The similarity transformed Hamiltonian is not
        // applied here.
        // The Hamiltonian elements are evaluated from the spatial integrals as needed. seed defaults to one from RandomSeed().
        double CCQMC(const HF_Wfn &rhfWfn,
                     const Integrals::MolInts &mints,
                     const DH::Thread *thread = nullptr,
                     const ProjEnergyCallback &onReportCycle = {},
                     std::optional<uint64_t> seed = std::nullopt);
        //
        //
        uint32_t CountNumElecs(OrbBitStr bitStr, const uint32_t nSpatialOrbitals);
        //
        // Randomly excite one electron of I into an unoccupied orbital of the same spin. pExcit is multiplied by
        // the probability of generating the returned determinant. I is returned unchanged if no excitation exists.
        SlaterDet RandomSingleExcite(SlaterDet I,
                                     RNG &rng,
                                     uint32_t nSpatialOrbitals,
                                     double &pExcit);
        // Randomly excite a pair of electrons of I into unoccupied orbitals of the same spins. pExcit is
        // multiplied by the probability of generating the returned determinant. I is returned unchanged if no
        // excitation exists.
        SlaterDet RandomDoubleExcite(SlaterDet I,
                                     RNG &rng,
                                     uint32_t nSpatialOrbitals,
                                     double &pExcit);
        //
        // Apply an excitor (stored as its difference to the reference determinant) to det. The excitor is the
        // operator a+_p1 a+_p2 ... a_m2 a_m1 with spin orbitals ordered with every alpha before every beta orbital,
        // the convention of the Slater-Condon phases in CI. sign is multiplied by the resulting fermionic phase.
        // Returns false if the result vanishes as the excitor overlaps with excitations already in det.
        bool ApplyExcitor(Excitor excitor,
                          SlaterDet reference,
                          SlaterDet &det,
                          int &sign,
                          uint32_t nSpatialOrbitals);
        //
        uint32_t FindExcitorIdx(Excitor ex, const std::vector<Excitor> &excitors);
        //
        // <Di|H|Di> and <D0|H|Di> for every excitor i (D_i = excitor ^ reference), evaluated on every hardware thread
        void EvaluateExcitorElements(const std::vector<Excitor> &excitors,
                                     SlaterDet reference,
                                     const CI::SpinOrbitalIntegrals &ints,
                                     uint32_t nSpatialOrbitals,
                                     Eigen::VectorXd &diagonal,
                                     Eigen::VectorXd &referenceRow);
        //
        std::vector<Excitor> EnumerateExcitors(SlaterDet reference,
                                               uint32_t nSpinOrbs,
                                               uint32_t nAlphaElectrons,
                                               uint32_t nBetaElectrons,
                                               uint32_t excitationLevel);
        std::vector<Excitor> EnumerateAllExcitors(SlaterDet reference,
                                                  uint32_t nSpinOrbs,
                                                  uint32_t nAlphaElectrons,
                                                  uint32_t nBetaElectrons);
        //
        // Total number of excips, sum_i |N_i|
        int64_t CountExcips(const std::vector<int64_t> &excitorWalkers);
        //
        // Cumulative distribution of the cluster size s = 0 ... maxClusterSize with p(s) = 1/2^(s+1); the
        // remaining probability of the infinite tail is given to the largest cluster size.
        std::vector<double> GenerateCumulativeClusterProb(uint32_t maxClusterSize);
        // Sample a cluster size from the cumulative distribution with a uniform random number in [0, 1)
        uint32_t SampleClusterSize(double randomNumber,
                                   const std::vector<double> &cumulativeClusterProb,
                                   double &pSize);
        //
        // Projected correlation energy sum_j <D0|H|Dj> c_j / N_0 where c_j collects the excitor amplitude and the
        // disconnected product of two singles amplitudes on every single and double excitation Dj
        // referenceRow(j) = <D0|H|Dj> over the excitors, index from excitorIndex
        double CalculateProjectedEnergy(const std::vector<Excitor> &excitors,
                                        const std::vector<int64_t> &excitorWalkers,
                                        const Eigen::VectorXd &referenceRow,
                                        const CI::DeterminantIndex &excitorIndex,
                                        SlaterDet reference,
                                        uint32_t nSpatialOrbitals);
        //
        void PrintCCQMCWavefunction(const std::vector<int64_t> &excitorWalkers);
        //
        //
    }

    //
} // SCESS
