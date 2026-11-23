#pragma once
#include <complex>
#include <limits>
#include <sstream>
#include <Eigen/Core>
#include <unsupported/Eigen/CXX11/Tensor>
//
#include "Quantum/HF/DHF.h"

namespace DH {
    class Thread;
}

//
//
//Correlated methods on a Dirac-Hartree-Fock reference with the Dirac-Coulomb Hamiltonian: DC-MP2, DC-CCSD and
//DC-CCSD(T). They work in the no-pair approximation, correlating the positive energy spinors only, so they are the
//general (spin-orbital) methods with complex integrals and amplitudes. The equations are those of PySCF's gccsd
//and gccsd_t (Stanton-Gauss CCSD, J. Chem. Phys. 94, 4334 (1991)).
namespace SCESS::DC {
    //
    //
    using Complex = std::complex<double>;
    using CTensor2 = Eigen::Tensor<Complex, 2>;
    using CTensor4 = Eigen::Tensor<Complex, 4>;
    //
    //The spinors that are correlated
    struct ActiveSpace {
        //Lowest occupied (core) spinors left uncorrelated, i.e. the number of frozen core electrons
        size_t frozenCore = 0;
        //Virtual spinors above this energy (hartrees) are left out
        double virtualCutoff = std::numeric_limits<double>::infinity();
    };
    //
    //The antisymmetrised integrals <pq||rs> = <pq|rs> - <pq|sr> (physicists' notation) of the active spinors,
    //occupied (o) then virtual (v), in the blocks PySCF's GCCSD uses, e.g. ooov(i, j, k, a) = <ij||ka>
    struct SpinorIntegrals {
        Eigen::Index nOcc = 0, nVirt = 0;
        //Spinors left out: frozen occupied and cut virtual
        Eigen::Index nFrozen = 0, nDeleted = 0;
        //DHF energies of the active spinors and their Fock matrix
        Eigen::VectorXd energies;
        CTensor2 fock;
        CTensor4 oooo, ooov, oovv, ovov, ovvo, ovvv, vvvv;
    };
    //
    //Transforms the four component integrals of DHF (with the same two electron blocks as the DHF calculation) to
    //the active positive energy spinors
    SpinorIntegrals MakeSpinorIntegrals(const HF::DiracInts &ints, const HF::DHF_Wfn &dhf,
                                        const ActiveSpace &active = {}, const DH::Thread *thread = nullptr,
                                        std::stringstream *console = nullptr);
    //
    //Second-order Moller-Plesset correlation energy
    double MP2(const SpinorIntegrals &ints);
    //
    struct CCSDResult {
        double E_CCSD = 0.0;
        //Imaginary part of the CCSD energy: zero up to the convergence for a Hermitian Hamiltonian
        double E_CCSD_Imag = 0.0;
        //Perturbative triples (CCSD(T) only)
        double E_T = 0.0;
        bool converged = false;
        CTensor2 t1;
        CTensor4 t2;
    };
    //
    //Solves the CCSD equations with DIIS. Converged when the energy change is below convergeLimit and the norm of
    //the amplitude change below sqrt(convergeLimit) / 10.
    CCSDResult CCSD(const SpinorIntegrals &ints, double convergeLimit = 1e-10, size_t maxIterations = 100,
                    const DH::Thread *thread = nullptr, std::stringstream *console = nullptr);
    //
    //The (T) correction from converged CCSD amplitudes, over the unique virtual triples a > b > c
    double TriplesCorrection(const SpinorIntegrals &ints, const CTensor2 &t1, const CTensor4 &t2,
                             const DH::Thread *thread = nullptr);
    //
    //
}
