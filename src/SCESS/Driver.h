#pragma once
#include <cstdint>
#include <optional>
//
#include "Quantum/CC/DiracCC.h"
#include "Quantum/HF/DHF.h"
#include "Quantum/MCSCF/MCSCF.h"
#include "Quantum/Optimise/GDIIS.h"

namespace SCESS {
    class Molecule;
}

namespace SCESS::Driver {

    //The theory methods of the command line driver
    enum class Method : int {
        RHF,
        UHF,
        DHF,
        DFT,
        MP2,
        CCSD,
        CCSD_T,
        FCI,
        FCIQMC,
        CCQMC,
        MP2_F12_Fixed,
        MP2_F12_Opt,
        CCSD_F12b,
        CCSD_QMC_MP2_F12,
        //Dirac-Coulomb correlated methods on a DHF reference
        DC_MP2,
        DC_CCSD,
        DC_CCSD_T,
        //Closed-shell CCSDT, CCSDT(Q) and CCSDTQ, and coupled cluster to any excitation level (GenericCCOptions)
        CCSDT,
        CCSDT_Q,
        CCSDTQ,
        CC_N,
        //Multireference: CI in an active space, and with the orbitals optimised (MCSCF::CASOptions)
        CASCI,
        CASSCF
    };
    //
    //The generic coupled cluster method CC(n) (Method::CC_N)
    struct GenericCCOptions {
        //The excitation level n
        int level = 4;
        //Add the perturbative CC(n)(n+1) correction
        bool perturbative = false;
    };
    //
    bool IsDiracCoulomb(Method method);
    //CASCI or CASSCF
    bool IsMCSCF(Method method);
    //Whether the method takes a multiplicity other than the lowest (open shells beyond a doublet)
    bool SupportsMultiplicity(Method method);
    //
    //Whether the method's energy is stochastic (QMC), and so cannot be differentiated to optimise a geometry
    bool IsStochastic(Method method);
    //Whether the method has analytic gradients; the others use central finite differences of the energy
    bool HasAnalyticGradient(Method method);

    // -- Geometry optimisation --

    //GDIIS geometry optimisation of the molecule with any deterministic method. RHF and UHF use analytic gradients,
    //the other methods finite differences (6 energies per atom per geometry). Prints the optimised geometry.
    //Returns false if the optimisation failed or did not converge. dhfOptions only applies to DHF.
    bool OptimiseGeometry(Method method,
                          const char *basisSetName,
                          const char *cabsName,
                          const Molecule &mol,
                          const char *moleculeName = nullptr,
                          Optimise::Convergence convergence = Optimise::Convergence::Normal,
                          const HF::DHFOptions &dhfOptions = {},
                          const DC::ActiveSpace &active = {},
                          const GenericCCOptions &cc = {},
                          const MCSCF::CASOptions &cas = {});

    // -- Self-consistent field theories --

    //Kohn-Sham Density Functional Theory driver
    void DFT(const char *basisSetName, const Molecule& mol, const char *moleculeName = nullptr);
    //Restricted Hartree-Fock driver
    void RHF(const char *basisSetName, const Molecule& mol, const char *moleculeName = nullptr);
    //Unrestricted Hartree-Fock driver
    void UHF(const char *basisSetName, const Molecule& mol, const char *moleculeName = nullptr);
    //Four component Dirac-Hartree-Fock (Dirac-Coulomb) driver
    void DHF(const char *basisSetName, const Molecule& mol, const char *moleculeName = nullptr,
             const HF::DHFOptions &options = {});
    //DC-MP2, DC-CCSD and DC-CCSD(T) driver (method is one of these)
    void DiracCoulombCorrelated(Method method, const char *basisSetName, const Molecule &mol,
                                const char *moleculeName = nullptr, const HF::DHFOptions &options = {},
                                const DC::ActiveSpace &active = {});


    // -- Moller-Plesset perturbation theory --

    //Closed-Shell Moller-Plesset second order driver
    void MP2(const char *basisSetName, const Molecule& mol, const char *moleculeName = nullptr);


    //-- Configuration interaction theories --

    //Full Configuration Interaction Driver
    void FCI(const char *basisSetName, const Molecule& mol, const char *moleculeName = nullptr);
    //CASCI and CASSCF driver (method is one of these), for the charge and multiplicity of mol
    void CAS(Method method, const char *basisSetName, const Molecule &mol, const char *moleculeName,
             const MCSCF::CASOptions &options);
    //Full Configuration Interaction Quantum Monte Carlo driver
    void FCIQMC(const char *basisSetName, const Molecule& mol, const char *moleculeName = nullptr,
                std::optional<uint64_t> seed = std::nullopt);


    // -- Coupled Cluster Theories --

    //Coupled-cluster singles and doubles driver
    void CCSD(const char *basisSetName, const Molecule& mol, const char *moleculeName = nullptr);
    //Coupled cluster singles and doubles with perturbative triples driver
    void CCSD_T(const char *basisSetName, const Molecule& mol, const char *moleculeName = nullptr);
    //Closed-shell coupled cluster singles, doubles and triples driver, with the [Q] and (Q) corrections if
    //quadruples
    void CCSDT(const char *basisSetName, const Molecule& mol, const char *moleculeName = nullptr,
               bool quadruples = false);
    //Closed-shell coupled cluster singles, doubles, triples and quadruples driver
    void CCSDTQ(const char *basisSetName, const Molecule& mol, const char *moleculeName = nullptr);
    //Coupled cluster to any excitation level driver (spin orbitals, generated equations)
    void GenericCC(const char *basisSetName, const Molecule& mol, const char *moleculeName,
                   const GenericCCOptions &options);
    //Coupled cluster quantum monte carlo driver
    void CCQMC(const char *basisSetName, const Molecule& mol, const char *moleculeName = nullptr,
               std::optional<uint64_t> seed = std::nullopt);

    // -- F12 theories --

    //Moller-plesset second order F12 fixed amplitudes driver
    void MP2_F12_Fixed(const char *obsName,
                       const char *cabsName,
                       const Molecule &mol,
                       const char *moleculeName = nullptr);
    //Moller-plesset second order F12 optimise amplitudes driver
    void MP2_F12_Optimise(const char *obsName,
                          const char *cabsName,
                          const Molecule &mol,
                          const char *moleculeName = nullptr);
    //CCSD-F12b (3C(FIX) ansatz, CABS approximation) driver
    void CCSD_F12b(const char *obsName,
                   const char *cabsName,
                   const Molecule &mol,
                   const char *moleculeName = nullptr);


    // -- F12 QMC theories --

    //CCSD-QMC[MP2-F12] driver
    void CCSD_QMC_MP2_F12(const char *obsName,
                       const char *cabsName,
                       const Molecule &mol,
                       const char *moleculeName = nullptr,
                       std::optional<uint64_t> seed = std::nullopt);


}
