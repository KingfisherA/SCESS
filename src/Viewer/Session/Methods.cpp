#include "Methods.h"
//
#include <array>
//
#include "Quantum/CC/Generic/GenericCC.h"
#include "Quantum/MCSCF/MCSCF.h"

namespace SCESS::Viewer {
    namespace {
        constexpr std::array REFERENCES = {
            ReferenceInfo{
                Reference::RHF, "Restricted Hartree-Fock", "RHF",
                "Closed-shell Hartree-Fock with DIIS. Required by every correlated method."
            },
            ReferenceInfo{
                Reference::UHF, "Unrestricted Hartree-Fock", "UHF",
                "Open-shell Hartree-Fock with separate alpha and beta orbitals."
            },
            ReferenceInfo{
                Reference::KS_DFT, "Kohn-Sham DFT (Slater-X + VWN)", "KS-DFT",
                "Kohn-Sham density functional theory with the LDA Slater exchange and VWN correlation functionals."
            },
            ReferenceInfo{
                Reference::DHF, "Dirac-Hartree-Fock (Kramers-unrestricted)", "DHF",
                "Four-component relativistic Hartree-Fock with the Dirac-Coulomb Hamiltonian and a kinetically "
                "balanced small component. Kramers-unrestricted, the relativistic analogue of UHF: every spinor is "
                "occupied separately, so open shells (odd electron counts) are allowed. Uses libcint spinor "
                "integrals."
            },
        };

        constexpr std::array METHODS = {
            MethodInfo{Method::None, "None (SCF only)", "", "Run the reference SCF calculation only."},
            MethodInfo{
                Method::MP2, "MP2", "Perturbation theory",
                "Second-order Møller-Plesset perturbation theory on the RHF reference."
            },
            MethodInfo{
                Method::CCSD, "CCSD", "Coupled cluster",
                "Closed-shell coupled cluster singles and doubles with DIIS."
            },
            MethodInfo{
                Method::CCSD_T, "CCSD(T)", "Coupled cluster",
                "CCSD with the perturbative triples correction."
            },
            MethodInfo{
                Method::CCSDT, "CCSDT", "Coupled cluster",
                "Closed-shell coupled cluster singles, doubles and triples (the full o^3 v^3 T3) with DIIS."
            },
            MethodInfo{
                Method::CCSDT_Q, "CCSDT(Q)", "Coupled cluster",
                "CCSDT with the perturbative quadruples correction; the [Q] part is shown as well."
            },
            MethodInfo{
                Method::CCSDTQ, "CCSDTQ", "Coupled cluster",
                "Closed-shell coupled cluster singles, doubles, triples and quadruples. T4 has o^4 v^4 elements, "
                "so only small molecules are possible."
            },
            MethodInfo{
                Method::CC_N, "CC(n), any excitation level", "Coupled cluster",
                "Coupled cluster to any excitation level n from equations generated at run time, in spin orbitals, "
                "with an optional perturbative (n+1) correction. The amplitudes are stored dense, so high levels "
                "are only possible for small molecules."
            },
            MethodInfo{
                Method::FCI, "Full CI", "Configuration interaction",
                "Full configuration interaction (Davidson diagonalisation). The cost grows factorially with the "
                "number of orbitals."
            },
            MethodInfo{
                Method::CASCI, "CASCI", "Multireference (CAS)",
                "Full CI in an active space of the RHF orbitals (UHF natural orbitals for open shells), with the "
                "other orbitals doubly occupied or empty. Any charge and multiplicity."
            },
            MethodInfo{
                Method::CASSCF, "CASSCF", "Multireference (CAS)",
                "CASCI with the orbitals optimised as well (state-specific; the CI solved for every orbital step, "
                "L-BFGS on the exact orbital gradient). Saddle points are followed down to a minimum. Any charge "
                "and multiplicity."
            },
            MethodInfo{
                Method::FCIQMC, "FCIQMC", "Quantum Monte Carlo",
                "Full configuration interaction quantum Monte Carlo.", false, true
            },
            MethodInfo{
                Method::CCQMC, "CCQMC", "Quantum Monte Carlo",
                "Coupled cluster (singles and doubles) quantum Monte Carlo.", false, true
            },
            MethodInfo{
                Method::MP2_F12_Fixed, "MP2-F12 (fixed amplitudes)", "Explicitly correlated (F12)",
                "MP2-F12/3C with the fixed amplitude (SP) geminals and the CABS singles correction.", true
            },
            MethodInfo{
                Method::MP2_F12_Opt, "MP2-F12 (optimised amplitudes)", "Explicitly correlated (F12)",
                "MP2-F12/3C with optimised geminal amplitudes and the CABS singles correction.", true
            },
            MethodInfo{
                Method::CCSD_F12b, "CCSD-F12b", "Explicitly correlated (F12)",
                "Closed-shell CCSD-F12b with the 3C(FIX) ansatz and the CABS approximation.", true
            },
            MethodInfo{
                Method::CCSD_QMC_MP2_F12, "CCSD-QMC[MP2-F12]", "Explicitly correlated (F12)",
                "CCSD quantum Monte Carlo with the first-order T2' geminal operator (fixed amplitudes).", true, true
            },
            MethodInfo{
                Method::DC_MP2, "DC-MP2", "Relativistic (Dirac-Coulomb)",
                "Second-order Møller-Plesset perturbation theory over the positive energy spinors of a "
                "Dirac-Hartree-Fock reference (no-pair approximation)."
            },
            MethodInfo{
                Method::DC_CCSD, "DC-CCSD", "Relativistic (Dirac-Coulomb)",
                "Coupled cluster singles and doubles over the positive energy spinors of a Dirac-Hartree-Fock "
                "reference, with complex amplitudes and DIIS."
            },
            MethodInfo{
                Method::DC_CCSD_T, "DC-CCSD(T)", "Relativistic (Dirac-Coulomb)",
                "DC-CCSD with the perturbative triples correction."
            },
            MethodInfo{
                Method::CIS, "CIS", "Excited states",
                "Configuration interaction singles (spin adapted): singlet and/or triplet excited states of RHF."
            },
            MethodInfo{
                Method::CISD, "CISD", "Excited states",
                "Configuration interaction singles and doubles: the ground state and singlet and/or triplet "
                "excited states."
            },
            MethodInfo{
                Method::EOM_CCSD, "EOM-CCSD", "Excited states",
                "Equation-of-motion CCSD excited states (spin orbitals), with the Lambda equations for the "
                "densities and oscillator strengths. Memory grows as (2n)^4, so small molecules only."
            },
        };

        //GetInfo indexes METHODS by the enum value
        constexpr bool MethodsInEnumOrder() {
            for (size_t i = 0; i < METHODS.size(); i++)
                if ((size_t) METHODS[i].id != i)
                    return false;
            return true;
        }
        static_assert(MethodsInEnumOrder(), "METHODS must list the methods in the order of the Method enum");
    }

    std::span<const ReferenceInfo> References() {
        return REFERENCES;
    }

    std::span<const MethodInfo> Methods() {
        return METHODS;
    }

    const ReferenceInfo &GetInfo(Reference reference) {
        return REFERENCES[(size_t) reference];
    }

    const MethodInfo &GetInfo(Method method) {
        return METHODS[(size_t) method];
    }

    std::string CalculationName(Reference reference, Method method, int ccLevel, bool ccPerturbative,
                                int casElectrons, int casOrbitals, int casRoot) {
        if (IsMCSCF(method))
            return MCSCF::MethodName(method == Method::CASSCF, casElectrons, casOrbitals) +
                   (casRoot > 0 ? " root " + std::to_string(casRoot) : "");
        if (method == Method::CC_N)
            return CC::Generic::MethodName(ccLevel, ccPerturbative);
        if (method == Method::None)
            return GetInfo(reference).shortName;
        if (method == Method::MP2_F12_Fixed)
            return "MP2-F12 (fixed)";
        if (method == Method::MP2_F12_Opt)
            return "MP2-F12 (opt.)";
        return GetInfo(method).name;
    }

    bool IsExcitedStateMethod(Method method) {
        return method == Method::CIS || method == Method::CISD || method == Method::EOM_CCSD ||
               method == Method::FCI || IsMCSCF(method);
    }

    bool SupportsDensity(Reference reference, Method method) {
        if (method == Method::None)
            return reference != Reference::DHF;
        return method == Method::MP2 || method == Method::CCSD || method == Method::FCI ||
               IsExcitedStateMethod(method);
    }

    bool IsMCSCF(Method method) {
        return method == Method::CASCI || method == Method::CASSCF;
    }

    bool IsDiracCoulomb(Method method) {
        return method == Method::DC_MP2 || method == Method::DC_CCSD || method == Method::DC_CCSD_T;
    }

    Reference RequiredReference(Method method) {
        return IsDiracCoulomb(method) ? Reference::DHF : Reference::RHF;
    }

    Reference EffectiveReference(Reference chosen, Method method) {
        return method == Method::None ? chosen : RequiredReference(method);
    }

    bool IsCompatible(Reference reference, Method method, std::string *reason) {
        if (method == Method::None || reference == RequiredReference(method))
            return true;
        if (reason)
            *reason = std::string(GetInfo(method).name) + " is built on a " +
                      GetInfo(RequiredReference(method)).name + " reference";
        return false;
    }

    bool HasAnalyticGradient(Reference reference, Method method) {
        return method == Method::None && (reference == Reference::RHF || reference == Reference::UHF);
    }

    const char *DFTGridResName(DFTGridRes res) {
        switch (res) {
            case DFTGridRes::Low: return "Low";
            default:
            case DFTGridRes::Medium: return "Medium";
            case DFTGridRes::High: return "High";
            case DFTGridRes::Ultrafine: return "Ultrafine";
        }
    }

    Quadrature::MolGrid::Resolution DFTGridResToRes(DFTGridRes res) {
        switch (res) {
            case DFTGridRes::Low:
                return Quadrature::MolGrid::LOW_RES;
            default:
            case DFTGridRes::Medium:
                return Quadrature::MolGrid::MEDIUM_RES;
            case DFTGridRes::High:
                return Quadrature::MolGrid::HIGH_RES;
            case DFTGridRes::Ultrafine:
                return Quadrature::MolGrid::ULTRAFINE_RES;
        }
    }
}
