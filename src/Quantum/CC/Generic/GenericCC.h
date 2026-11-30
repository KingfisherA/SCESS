#pragma once
#include <sstream>
#include <vector>
//
#include <Eigen/Core>
#include <unsupported/Eigen/CXX11/Tensor>
//
#include "Quantum/CC/Generic/DynamicTensor.h"

namespace DH {
    class Thread;
}

namespace SCESS::HF {
    struct HF_Wfn;
}

namespace SCESS::Integrals {
    struct MolInts;
}

//Coupled cluster to any excitation level n, CC(n), in spin orbitals on a closed-shell RHF reference, with an optional
//perturbative CC(n)(n+1) correction.
//
//The equations are generated when the calculation runs (Diagrams.h) and evaluated as tensor contractions: each term
//is contracted left to right from the Hamiltonian in the order of its cluster operators with the fewest floating
//point operations, every contraction a BLAS matrix product. T1 is absorbed into the Hamiltonian,
//H~ = e^(-T1) H e^(T1), so the cluster operators of the equations are T2 ... Tn.
//
//The CC(n)(n+1) correction uses the bare Hamiltonian and the converged amplitudes. The leading T(n+1) is
//    D t(n+1) = <Phi(n+1)| (V prod_i T(k_i))_C |0>
//over the products of T(k), k >= 2, with sum_i (k_i - 1) = n - 1 (T(k) first appears at order k - 1): V T2 for n = 2,
//V T3 + 1/2 V T2^2 for n = 3. The energy is
//    dE = sum_{j = n-1, n} <0| T(j)^+ (V T(n+1))_C |0>,
//E[4]_T + E[5]_ST of CCSD(T) for n = 2 and [Q] plus the T3^+ term, (Q) of CCSDT(Q), for n = 3.
//
//Limits: the amplitudes are stored dense, (2o)^k (2v)^k elements for T(k), including the elements related by the
//antisymmetry and the spin-forbidden blocks, so high levels are only possible for small systems. SolveCC refuses a
//calculation whose estimated memory exceeds memoryLimitGiB.
namespace SCESS::CC::Generic {
    //
    //
    //The spin-orbital Hamiltonian of a closed-shell RHF reference: spin orbitals p = 2 i + sigma of the spatial
    //orbitals i (occupied first, alpha even and beta odd)
    struct SpinOrbitalSystem {
        //Numbers of occupied and virtual spin orbitals
        Index nOcc = 0, nVirt = 0;
        //The Fock matrix and <pq||rs>
        Eigen::MatrixXd fock;
        Eigen::Tensor<double, 4> g;
        //Spin-orbital (canonical) energies
        Eigen::VectorXd energies;
    };
    //
    SpinOrbitalSystem MakeSpinOrbitalSystem(const HF::HF_Wfn &rhfWfn, const Integrals::MolInts &mints);
    //
    //Building blocks of the generated equations, for methods built on them (EOM-CC, the Lambda equations)
    namespace Detail {
        //The blocks of the normal-ordered Hamiltonian indexed by HamiltonianBlock::Id(), in its slot layout
        using Blocks = std::vector<DynamicTensor>;
        Blocks MakeBlocks(const Eigen::MatrixXd &f, const Eigen::Tensor<double, 4> &g, Index nOcc, Index nVirt);
        //An amplitude or residual tensor of rank k: (o^k, v^k)
        DynamicTensor AmplitudeTensor(Index o, Index v, int k);
    }
    //
    struct GenericCC_Wfn {
        //The excitation level solved for (the requested one capped at the numbers of occupied and virtual spin
        //orbitals, beyond which CC(n) is full CI)
        int level = 0;
        double E_CC = 0.0;
        //The CC(n)(n+1) correction
        double E_PT = 0.0;
        bool converged = false;
        //t(k) at index k - 1, indexed (i_1 ... i_k, a_1 ... a_k) over the occupied and virtual spin orbitals
        std::vector<DynamicTensor> amplitudes;
    };
    //
    //The estimated memory (GiB) of CC(level) and the (n+1) correction
    double EstimateMemoryGiB(Index nOcc, Index nVirt, int level, bool perturbative);
    //
    /**
     * Solves the CC(level) equations with DIIS, then (if perturbative) evaluates the CC(n)(n+1) correction
     */
    GenericCC_Wfn SolveCC(const SpinOrbitalSystem &system, int level, bool perturbative,
                          const DH::Thread *thread = nullptr, std::stringstream *console = nullptr,
                          double memoryLimitGiB = 16.0);
    //
    //CC(level) from a RHF determinant
    GenericCC_Wfn CC(const HF::HF_Wfn &rhfWfn, const Integrals::MolInts &mints, int level, bool perturbative,
                     const DH::Thread *thread = nullptr, std::stringstream *console = nullptr);
    //
    //The name of CC(level), e.g. "CCSDT", "CC(5)" or "CCSDT(Q)" with the perturbative correction
    std::string MethodName(int level, bool perturbative);
    //
    //
}
