#include "Methods.h"
//
#include <array>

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
                Method::FCI, "Full CI", "Configuration interaction",
                "Full configuration interaction (Davidson diagonalisation). The cost grows factorially with the "
                "number of orbitals."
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
        };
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

    std::string CalculationName(Reference reference, Method method) {
        if (method == Method::None)
            return GetInfo(reference).shortName;
        if (method == Method::MP2_F12_Fixed)
            return "MP2-F12 (fixed)";
        if (method == Method::MP2_F12_Opt)
            return "MP2-F12 (opt.)";
        return GetInfo(method).name;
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
