#pragma once
//
#include <span>
#include <string>
//
#include "Quantum/Integrals/Grid/MolGrid.h"

//The theory methods offered by the viewer, described once so that the setup panel, the results and the status bar
//agree on their names and requirements
namespace SCESS::Viewer {
    //
    //
    //The self-consistent field reference
    enum class Reference : int {
        RHF = 0,
        UHF,
        KS_DFT,
        DHF
    };
    //
    //The electron correlation method applied to the reference (None for an SCF calculation)
    enum class Method : int {
        None = 0,
        MP2,
        CCSD,
        CCSD_T,
        CCSDT,
        CCSDT_Q,
        CCSDTQ,
        //Coupled cluster to any excitation level (CalculationSettings::ccLevel)
        CC_N,
        FCI,
        //Complete active space methods (CalculationSettings::cas*); METHODS in Methods.cpp follows this order
        CASCI,
        CASSCF,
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
        //Excited state methods on RHF (CalculationSettings::excited*)
        CIS,
        CISD,
        EOM_CCSD
    };
    //
    struct ReferenceInfo {
        Reference id;
        const char *name;
        const char *shortName;
        const char *description;
    };
    //
    struct MethodInfo {
        Method id;
        //Shown in the method list, e.g. "CCSD(T)"
        const char *name;
        //Group heading in the method list
        const char *family;
        const char *description;
        //Builds its own OBS + CABS integrals and closed-shell reference; produces no orbitals for the viewer
        bool isF12 = false;
        //Stochastic, so a seed makes it reproducible
        bool isStochastic = false;
    };
    //
    std::span<const ReferenceInfo> References();
    std::span<const MethodInfo> Methods();
    const ReferenceInfo &GetInfo(Reference reference);
    const MethodInfo &GetInfo(Method method);
    //
    //Display name of a calculation, e.g. "RHF", "CCSD(T)" or "CCSD-F12b". ccLevel and ccPerturbative name CC_N,
    //e.g. "CCSDTQP" or "CC(7)(8)", and the active space and root the CAS methods, e.g. "CASSCF(6,6) root 1".
    std::string CalculationName(Reference reference, Method method, int ccLevel = 4, bool ccPerturbative = false,
                                int casElectrons = 0, int casOrbitals = 0, int casRoot = 0);
    //CASCI or CASSCF
    bool IsMCSCF(Method method);
    //Whether the method finds excited states (CalculationSettings::excitedRoots and excitedEmax)
    bool IsExcitedStateMethod(Method method);
    //Whether the method can compute one-particle densities (natural orbitals, density isosurfaces)
    bool SupportsDensity(Reference reference, Method method);
    //
    //The reference a correlated method is built on: DHF for the Dirac-Coulomb methods, RHF for the others
    Reference RequiredReference(Method method);
    //The reference that is run: the chosen one for an SCF calculation, otherwise the method's
    Reference EffectiveReference(Reference chosen, Method method);
    //Whether the method is one of the Dirac-Coulomb correlated methods
    bool IsDiracCoulomb(Method method);
    //
    //Whether the method can be run on the reference; if not, why not
    bool IsCompatible(Reference reference, Method method, std::string *reason = nullptr);
    //
    //Whether the calculation has analytic nuclear gradients (RHF and UHF). The others are differentiated by central
    //finite differences when the geometry is optimised, except the stochastic methods which cannot be.
    bool HasAnalyticGradient(Reference reference, Method method);
    //
    //
    enum class DFTGridRes : int {
        Low = 0,
        Medium,
        High,
        Ultrafine
    };
    //
    const char *DFTGridResName(DFTGridRes res);
    Quadrature::MolGrid::Resolution DFTGridResToRes(DFTGridRes res);
    //
    //
}
