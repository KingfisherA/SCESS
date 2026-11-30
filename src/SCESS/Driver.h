#pragma once
#include <cstdint>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <vector>
//
#include "Quantum/CC/DiracCC.h"
#include "Quantum/Excited/ExcitedStates.h"
#include "Quantum/Properties/Density.h"
#include "Quantum/HF/DHF.h"
#include "Quantum/MCSCF/MCSCF.h"
#include "Quantum/Optimise/GDIIS.h"

namespace SCESS {
    class BasisSet;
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
        CASSCF,
        //Excited states: configuration interaction singles (spin adapted, on RHF)
        CIS,
        //Configuration interaction singles and doubles (ground and excited states)
        CISD,
        //Equation-of-motion CCSD excited states (spin orbitals)
        EOM_CCSD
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
    //Cube files of a density or its orbitals (--plot)
    struct PlotOptions {
        //Any of "density" (total), "diff" (minus the ground state density), "spin" (alpha - beta), "natorbs"
        //(natural orbitals) and "orbitals" (canonical reference orbitals)
        std::vector<std::string> kinds;
        //The state: S0 (the ground state), S1, T1, ...
        std::string state = "S0";
        //Grid spacing and padding around the nuclei (bohr)
        double spacing = 0.2, padding = 4.0;
        //Where the cube files go
        std::string directory = ".";
        //1-based orbitals to plot ("orbitals": canonical MOs, default HOMO-2 to LUMO+2; "natorbs": natural
        //orbitals, default those with occupations between noWindow and 2 - noWindow, at most 16)
        std::vector<int> orbitals;
        double noWindow = 0.02;
        //
        [[nodiscard]] bool Any() const { return !kinds.empty(); }
        [[nodiscard]] bool Wants(std::string_view kind) const;
    };
    //
    //One-particle properties and excited states of the methods that support them
    struct PropertyOptions {
        Excited::ExcitedStateOptions excited;
        PlotOptions plot;
        //Compute the one-particle densities (natural orbitals, dipole moments); implied by plot
        bool densities = false;
        //
        [[nodiscard]] bool WantsDensities() const { return densities || plot.Any() || excited.densities; }
    };
    //
    //What a driver computed, for the properties and plots
    struct Outcome {
        std::shared_ptr<const BasisSet> basis;
        //AO overlap
        Eigen::MatrixXd S;
        //The reference's canonical orbitals (AO x MO), their energies and occupations (spin-summed)
        Eigen::MatrixXd C;
        Eigen::VectorXd orbitalEnergies, occupations;
        //One-particle densities by state label in upper case: "S0" is the ground state, then "S1", "T1", ...
        std::map<std::string, Properties::OneParticleDensity> densities;
        std::optional<Excited::ExcitedStateSet> states;
    };
    //
    //Whether the method can compute one-particle densities (and so natural orbitals and plots)
    bool SupportsDensity(Method method);
    //Whether the method computes excited states (--nroots, --emax, --spin)
    bool IsExcitedStateMethod(Method method);
    //
    //Prints the dipole moments and natural occupations of the densities (when asked for) and writes the cube files
    //of plot, named stem_<state>_<kind>.cube. Returns false (after printing why) if a plot could not be made.
    bool ReportProperties(const Outcome &outcome, const Molecule &mol, const PropertyOptions &options,
                          std::string_view stem);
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
    Outcome DFT(const char *basisSetName, const Molecule& mol, const char *moleculeName = nullptr,
                const PropertyOptions &properties = {});
    //Restricted Hartree-Fock driver
    Outcome RHF(const char *basisSetName, const Molecule& mol, const char *moleculeName = nullptr,
                const PropertyOptions &properties = {});
    //Unrestricted Hartree-Fock driver
    Outcome UHF(const char *basisSetName, const Molecule& mol, const char *moleculeName = nullptr,
                const PropertyOptions &properties = {});
    //Four component Dirac-Hartree-Fock (Dirac-Coulomb) driver
    void DHF(const char *basisSetName, const Molecule& mol, const char *moleculeName = nullptr,
             const HF::DHFOptions &options = {});
    //DC-MP2, DC-CCSD and DC-CCSD(T) driver (method is one of these)
    void DiracCoulombCorrelated(Method method, const char *basisSetName, const Molecule &mol,
                                const char *moleculeName = nullptr, const HF::DHFOptions &options = {},
                                const DC::ActiveSpace &active = {});


    // -- Moller-Plesset perturbation theory --

    //Closed-Shell Moller-Plesset second order driver
    Outcome MP2(const char *basisSetName, const Molecule& mol, const char *moleculeName = nullptr,
                const PropertyOptions &properties = {});


    //-- Configuration interaction theories --

    //Configuration interaction singles driver: singlet and/or triplet excited states of RHF
    Outcome CIS(const char *basisSetName, const Molecule &mol, const char *moleculeName,
                const PropertyOptions &properties);
    //Configuration interaction singles and doubles driver: the ground state, and excited states when properties
    //asks for some
    Outcome CISD(const char *basisSetName, const Molecule &mol, const char *moleculeName,
                 const PropertyOptions &properties = {});

    //Full Configuration Interaction Driver (with excited states when properties asks for some)
    Outcome FCI(const char *basisSetName, const Molecule& mol, const char *moleculeName = nullptr,
                const PropertyOptions &properties = {});
    //CASCI and CASSCF driver (method is one of these), for the charge and multiplicity of mol
    //With excited states (properties.excited), the CASCI roots of the multiplicity on the final orbitals
    Outcome CAS(Method method, const char *basisSetName, const Molecule &mol, const char *moleculeName,
                const MCSCF::CASOptions &options, const PropertyOptions &properties = {});
    //Full Configuration Interaction Quantum Monte Carlo driver
    void FCIQMC(const char *basisSetName, const Molecule& mol, const char *moleculeName = nullptr,
                std::optional<uint64_t> seed = std::nullopt);


    // -- Coupled Cluster Theories --

    //Coupled-cluster singles and doubles driver (with the Lambda equations for its unrelaxed density when properties
    //asks for densities)
    Outcome CCSD(const char *basisSetName, const Molecule& mol, const char *moleculeName = nullptr,
                 const PropertyOptions &properties = {});
    //EOM-EE-CCSD driver: CCSD and its singlet and/or triplet excited states
    Outcome EOM_CCSD(const char *basisSetName, const Molecule &mol, const char *moleculeName,
                     const PropertyOptions &properties);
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
