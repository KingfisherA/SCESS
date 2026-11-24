#include "Driver.h"
//
#include <fmt/format.h>
#include <fmt/color.h>
//
#include "Quantum/Integrals/IntegralTransforms.h"
#include "Quantum/Integrals/Integrals.h"
#include "Quantum/Integrals/IntegralsF12.h"
//
#include "Quantum/Molecule.h"
#include "Quantum/Basis/BasisSet.h"
#include "Quantum/DFT/DFT.h"
#include "Quantum/HF/HF.h"
#include "Quantum/CC/CC.h"
#include "Quantum/CC/Generic/GenericCC.h"
#include "Quantum/F12/F12.h"
#include "Quantum/F12_QMC/F12_QMC.h"
//
#include "Quantum/Optimise/Gradients.h"
#include "Quantum/QMC/QMC.h"
#include "Tensor/TensorOperations.h"
//
#include <iostream>
//


//
//
namespace SCESS::Driver {
    //
#pragma region Self-Consistent field theories
    //
    //
    void DFT(const char *basisSetName, const Molecule &mol, const char *moleculeName) {
        fmt::print(fmt::emphasis::bold, "--- Performing Kohn-Sham DFT calculation on {} ---\n",
                   moleculeName ? moleculeName : "unknown");

        BasisSet basisSet(basisSetName, mol);

        std::stringstream console;
        DFT::KS_Wfn ksWfn = DFT::KS_DFT(mol,
                                        basisSet,
                                        Quadrature::MolGrid::MEDIUM_RES,
                                        nullptr,
                                        &console);
        fmt::print("{}\n", console.str());

        fmt::print("\n\n--- Kohn-Sham DFT Single Point Energy ---\n");
        fmt::print("    Correlation Functional = VMW\n");
        fmt::print("    Exchange Functional = Slater-X\n");
        fmt::print("  Molecule = {}\n", moleculeName ? moleculeName : "unknown");
        fmt::print("  E(DFT) = {} hartrees\n", ksWfn.E_KS);
    }
    //
    void RHF(const char *basisSetName, const Molecule &mol, const char *moleculeName) {
        fmt::print(fmt::emphasis::bold, "--- Performing RHF calculation on {} ---\n",
                   moleculeName ? moleculeName : "unknown");

        BasisSet basisSet(basisSetName, mol);

        std::stringstream console;
        HF::HF_Wfn rhfWfn = HF::RHF(mol, basisSet, 1E-8, 100,
                                    nullptr, nullptr, &console);
        fmt::print("{}\n", console.str());

        fmt::print("\n\n--- Restricted Hartree-Fock Single Point Energy ---\n");
        fmt::print("  Molecule = {}\n", moleculeName ? moleculeName : "unknown");
        fmt::print("  E(RHF) = {} hartrees\n", rhfWfn.E_HF);
    }
    //
    void UHF(const char *basisSetName, const Molecule &mol, const char *moleculeName) {
        fmt::print(fmt::emphasis::bold, "--- Performing UHF calculation on {} ---\n",
                   moleculeName ? moleculeName : "unknown");

        BasisSet basisSet(basisSetName, mol);

        std::stringstream console;
        HF::HF_Wfn uhfWfn = HF::UHF(mol, basisSet, 1E-8, 100,
                                    nullptr, nullptr, &console);
        fmt::print("{}\n", console.str());

        fmt::print("\n\n--- Unrestricted Hartree-Fock Single Point Energy ---\n");
        fmt::print("  Molecule = {}\n", moleculeName ? moleculeName : "unknown");
        fmt::print("  E(UHF) = {} hartrees\n", uhfWfn.E_HF);
    }
    //
    namespace {
        //The Hamiltonian line of the DHF and DC summaries, and the QED breakdown of the reference energy
        void PrintHamiltonian(const HF::DHFOptions &options) {
            fmt::print("  Hamiltonian = Dirac-Coulomb{}, {} nucleus\n", options.includeSSSS ? "" : " without (SS|SS)",
                       options.nuclearModel == Integrals::LibCint::NuclearModel::Gaussian ? "Gaussian" : "point");
            if (options.qed.Any())
                fmt::print("  QED = vacuum polarisation: {}, self-energy: {} ({})\n",
                           HF::QEDName(options.qed.vacuumPolarisation), HF::QEDName(options.qed.selfEnergy),
                           options.qed.relax ? "relaxed spinors" : "first order");
        }

        void PrintQED(const HF::DHF_QED &qed) {
            if (!qed.included)
                return;
            fmt::print("  E(DHF without QED) = {:.12f} hartrees\n", qed.E_NoQED);
            fmt::print("  E1(QED VP) = {:.12f} hartrees\n", qed.E1_VP);
            if (qed.options.vacuumPolarisation == HF::QEDVacuumPolarisation::UehlingWichmannKroll)
                fmt::print("    of which Wichmann-Kroll = {:.12f} hartrees\n", qed.E1_WK);
            fmt::print("  E1(QED SE) = {:.12f} hartrees\n", qed.E1_SE);
            if (qed.relaxed)
                fmt::print("  E(QED relaxation) = {:.12f} hartrees\n", qed.E_relaxation);
        }
    }
    //
    void DHF(const char *basisSetName, const Molecule &mol, const char *moleculeName,
             const HF::DHFOptions &options) {
        fmt::print(fmt::emphasis::bold, "--- Performing Dirac-Hartree-Fock calculation on {} ---\n",
                   moleculeName ? moleculeName : "unknown");

        BasisSet basisSet(basisSetName, mol);

        std::stringstream console;
        const HF::DHF_Wfn dhfWfn = HF::DHF(mol, basisSet, options, nullptr, &console);
        fmt::print("{}\n", console.str());

        fmt::print("\n\n--- Dirac-Hartree-Fock Single Point Energy ---\n");
        fmt::print("  Molecule = {}\n", moleculeName ? moleculeName : "unknown");
        PrintHamiltonian(options);
        PrintQED(dhfWfn.qed);
        fmt::print("  E(DHF{}) = {} hartrees\n", options.qed.Any() ? "+QED" : "", dhfWfn.E_DHF);
        if (!dhfWfn.converged)
            fmt::print(fg(fmt::color::crimson), "  The DHF calculation did not converge\n");
    }
    //
    bool IsDiracCoulomb(Method method) {
        return method == Method::DC_MP2 || method == Method::DC_CCSD || method == Method::DC_CCSD_T;
    }
    //
    namespace {
        //The DC correlated energy components: E(DHF), then the correlation energies. Nothing if an iterative step
        //did not converge.
        struct DCEnergies {
            double dhf = 0.0, mp2 = 0.0, ccsd = 0.0, triples = 0.0;
            bool converged = true;
            //The QED corrections included in dhf (without the operator matrix)
            HF::DHF_QED qed;
        };

        DCEnergies RunDiracCoulomb(Method method, const BasisSet &basisSet, const Molecule &mol,
                                   const HF::DHFOptions &options, const DC::ActiveSpace &active,
                                   double ccConvergence, std::stringstream &console) {
            HF::DiracInts ints;
            const HF::DHF_Wfn dhf = HF::DHF(mol, basisSet, options, nullptr, &console, &ints);
            DCEnergies e;
            e.dhf = dhf.E_DHF;
            e.converged = dhf.converged;
            e.qed = dhf.qed;
            e.qed.H.resize(0, 0);
            const DC::SpinorIntegrals spinorInts = DC::MakeSpinorIntegrals(ints, dhf, active, nullptr, &console);
            //The four component AO integrals are no longer needed
            ints = {};
            e.mp2 = DC::MP2(spinorInts);
            console << fmt::format("E(DC-MP2 correlation) = {:.12f}\n", e.mp2);
            if (method == Method::DC_MP2)
                return e;
            const DC::CCSDResult cc = DC::CCSD(spinorInts, ccConvergence, 100, nullptr, &console);
            e.ccsd = cc.E_CCSD;
            e.converged &= cc.converged;
            if (method == Method::DC_CCSD_T) {
                e.triples = DC::TriplesCorrection(spinorInts, cc.t1, cc.t2);
                console << fmt::format("E(DC-(T)) = {:.12f}\n", e.triples);
            }
            return e;
        }
    }
    //
    void DiracCoulombCorrelated(Method method, const char *basisSetName, const Molecule &mol,
                                const char *moleculeName, const HF::DHFOptions &options,
                                const DC::ActiveSpace &active) {
        const char *name = method == Method::DC_MP2 ? "DC-MP2" : method == Method::DC_CCSD ? "DC-CCSD" : "DC-CCSD(T)";
        fmt::print(fmt::emphasis::bold, "--- Performing {} calculation on {} ---\n", name,
                   moleculeName ? moleculeName : "unknown");

        BasisSet basisSet(basisSetName, mol);
        std::stringstream console;
        const DCEnergies e = RunDiracCoulomb(method, basisSet, mol, options, active, 1e-10, console);
        fmt::print("{}\n", console.str());

        fmt::print("\n\n--- {} Single Point Energy ---\n", name);
        fmt::print("  Molecule = {}\n", moleculeName ? moleculeName : "unknown");
        PrintHamiltonian(options);
        if (active.frozenCore > 0)
            fmt::print("  Frozen core = {} spinors\n", active.frozenCore);
        if (std::isfinite(active.virtualCutoff))
            fmt::print("  Virtual cutoff = {} hartrees\n", active.virtualCutoff);
        PrintQED(e.qed);
        fmt::print("  E(DHF{}) = {:.12f} hartrees\n", options.qed.Any() ? "+QED" : "", e.dhf);
        fmt::print("  E(DC-MP2 correlation) = {:.12f} hartrees\n", e.mp2);
        double total = e.dhf + e.mp2;
        if (method != Method::DC_MP2) {
            fmt::print("  E(DC-CCSD correlation) = {:.12f} hartrees\n", e.ccsd);
            total = e.dhf + e.ccsd;
        }
        if (method == Method::DC_CCSD_T) {
            fmt::print("  E(DC-(T)) = {:.12f} hartrees\n", e.triples);
            total += e.triples;
        }
        fmt::print("  E({}) = {:.12f} hartrees\n", name, total);
        if (!e.converged)
            fmt::print(fg(fmt::color::crimson), "  The calculation did not converge\n");
    }
    //
    //
#pragma endregion
    //
    //
#pragma region Moller Plesset Perturbation Theory
    //
    //
    void MP2(const char *basisSetName, const Molecule &mol, const char *moleculeName) {
        fmt::print(fmt::emphasis::bold, "--- Performing MP2 calculation on {} ---\n",
                   moleculeName ? moleculeName : "unknown");

        BasisSet basisSet(basisSetName, mol);

        std::stringstream console;
        Integrals::MolInts mints;
        HF::HF_Wfn rhfWfn = HF::RHF(mol, basisSet, 1E-8, 100,
                                    &mints, nullptr, &console);
        fmt::print("{}\n", console.str());
        console.str("");

        double E_MP2 = HF::MP2_RHF_ClosedShellAO(rhfWfn, mints.eri, nullptr, &console);
        fmt::print("{}\n", console.str());

        fmt::print("\n\n--- Moller-Plesset Second Order Single Point Energy ---\n");
        fmt::print("  Molecule = {}\n", moleculeName ? moleculeName : "unknown");
        fmt::print("  E(RHF) = {} hartrees\n", rhfWfn.E_HF);
        fmt::print("  E(MP2) = {} hartrees\n", E_MP2);
        fmt::print("  E(Total) = {} hartrees\n", rhfWfn.E_HF + E_MP2);
    }
    //
    //
#pragma endregion
    //
    //
#pragma region Configuration Interaction
    //
    //
    void FCI(const char *basisSetName, const Molecule &mol, const char *moleculeName) {
        fmt::print(fmt::emphasis::bold, "--- Performing FCI calculation on {} ---\n",
                   moleculeName ? moleculeName : "unknown");

        BasisSet basisSet(basisSetName, mol);

        std::stringstream console;
        Integrals::MolInts mints;
        HF::HF_Wfn rhfWfn = HF::RHF(mol, basisSet, 1E-8, 100,
                                    &mints, nullptr, &console);
        fmt::print("{}\n", console.str());
        console.str("");

        CI::CI_Wfn ciWfn = CI::CI(rhfWfn, mints, mol.CalculateVnn(), -1, nullptr, &console);
        fmt::print("{}\n", console.str());

        fmt::print("\n\n--- Full Configuration Interaction Single Point Energy ---\n");
        fmt::print("  Molecule = {}\n", moleculeName ? moleculeName : "unknown");
        fmt::print("  E(RHF) = {} hartrees\n", rhfWfn.E_HF);
        fmt::print("  E(FCI correlation) = {} hartrees\n", ciWfn.E_CI(0) - rhfWfn.E_HF);
        fmt::print("  E(Total) = {} hartrees\n", ciWfn.E_CI(0));
    }
    //
    bool IsMCSCF(Method method) {
        return method == Method::CASCI || method == Method::CASSCF;
    }
    //
    bool SupportsMultiplicity(Method method) {
        return method == Method::UHF || IsMCSCF(method);
    }
    //
    void CAS(Method method, const char *basisSetName, const Molecule &mol, const char *moleculeName,
             const MCSCF::CASOptions &options) {
        const bool scf = method == Method::CASSCF;
        const std::string name = MCSCF::MethodName(scf, options.nActiveElectrons, options.nActiveOrbitals);
        fmt::print(fmt::emphasis::bold, "--- Performing {} calculation on {} ---\n", name,
                   moleculeName ? moleculeName : "unknown");
        const BasisSet basisSet(basisSetName, mol);
        //Check the active space before the integrals and SCF
        try {
            MCSCF::SelectActiveSpace(mol.GetNoAlphaElectrons(), mol.GetNoBetaElectrons(),
                                     (Eigen::Index) basisSet.GetNoFunctions(), options);
        } catch (const std::invalid_argument &e) {
            fmt::print(fg(fmt::color::crimson), "{}\n", e.what());
            return;
        }

        std::stringstream console;
        const Integrals::MolInts mints = Integrals::EvaluateMolecularIntegrals(basisSet, mol.GetAtoms());
        const MCSCF::StartingOrbitals start = MCSCF::MakeStartingOrbitals(mints, mol, options, nullptr, &console);
        const MCSCF::CAS_Wfn wfn = MCSCF::RunCAS(scf, mints, mol, start, options, nullptr, &console);
        fmt::print("{}\n", console.str());
        if (!wfn.converged)
            fmt::print(fg(fmt::color::crimson), "{} failed to converge; the energy below is of the last "
                       "iteration\n", name);

        const MCSCF::OrbitalPartition &p = wfn.partition;
        fmt::print("\n\n--- {} Single Point Energy ---\n", name);
        fmt::print("  Molecule = {}\n", moleculeName ? moleculeName : "unknown");
        fmt::print("  Charge = {}, multiplicity = {}, root = {}\n", mol.GetNetCharge(), mol.GetMultiplicity(),
                   wfn.targetRoot);
        fmt::print("  Orbitals: {} inactive, {} active, {} virtual ({} determinants)\n", p.nInactive, p.nActive,
                   p.nVirtual, (long long) p.nDeterminants);
        fmt::print("  E({}) = {:.10f} hartrees\n", start.referenceName, start.E_reference);
        if (scf)
            fmt::print("  E(CASCI, starting orbitals) = {:.10f} hartrees\n", wfn.E_startCASCI);
        fmt::print("  E({} correlation) = {:.10f} hartrees\n", name, wfn.energy - start.E_reference);
        fmt::print("  <S^2> = {:.6f}\n", wfn.spinSquared);
        fmt::print("  E(Total) = {:.10f} hartrees\n", wfn.energy);
    }
    //
    void FCIQMC(const char *basisSetName, const Molecule &mol, const char *moleculeName,
                std::optional<uint64_t> seed) {
        fmt::print(fmt::emphasis::bold, "--- Performing FCIQMC calculation on {} ---\n",
                   moleculeName ? moleculeName : "unknown");

        BasisSet basisSet(basisSetName, mol);

        std::stringstream console;
        Integrals::MolInts mints;
        HF::HF_Wfn rhfWfn = HF::RHF(mol, basisSet, 1E-8, 100,
                                    &mints, nullptr, &console);
        fmt::print("{}\n", console.str());
        console.str("");

        double E_FCI = QMC::FCI::FCIQMC(rhfWfn, mints, mol.CalculateVnn(), nullptr, &console, {}, seed);
        fmt::print("{}\n", console.str());

        fmt::print("\n\n--- Full Configuration Interaction Quantum Monte Carlo Single Point Energy ---\n");
        fmt::print("  Molecule = {}\n", moleculeName ? moleculeName : "unknown");
        fmt::print("  E(RHF) = {} hartrees\n", rhfWfn.E_HF);
        fmt::print("  E(FCIQMC correlation) = {} hartrees\n", E_FCI - rhfWfn.E_HF);
        fmt::print("  E(Total) = {} hartrees\n", E_FCI);
    }
    //
    //
#pragma endregion
    //
    //
#pragma region Coupled-Cluster
    //
    //
    void CCSD(const char *basisSetName, const Molecule &mol, const char *moleculeName) {
        fmt::print(fmt::emphasis::bold, "--- Performing CCSD calculation on {} ---\n",
                   moleculeName ? moleculeName : "unknown");

        BasisSet basisSet(basisSetName, mol);

        Integrals::MolInts mints;
        std::stringstream console;
        HF::HF_Wfn rhfWfn = HF::RHF(mol,
                                    basisSet,
                                    1e-08,
                                    100,
                                    &mints,
                                    nullptr,
                                    &console);
        fmt::print("{}\n", console.str());
        console.str("");

        CC::RCCSD_Wfn ccsdWfn = CC::RCCSD_DIIS(rhfWfn, mints, nullptr, &console);

        fmt::print("{}\n", console.str());
        console.str("");

        fmt::print("\n\n--- Coupled-Cluster Singles & Doubles Single Point Energy ---\n");
        fmt::print("  Molecule = {}\n", moleculeName ? moleculeName : "unknown");
        fmt::print("  E(RHF) = {} hartrees\n", rhfWfn.E_HF);
        fmt::print("  E(CCSD correlation) = {} hartrees\n", ccsdWfn.E_CCSD);
        fmt::print("  E(Total) = {} hartrees\n", ccsdWfn.E_CCSD + rhfWfn.E_HF);
    }
    //
    void CCSD_T(const char *basisSetName, const Molecule &mol, const char *moleculeName) {
        fmt::print(fmt::emphasis::bold, "--- Performing CCSD(T) calculation on {} ---\n",
                   moleculeName ? moleculeName : "unknown");

        BasisSet basisSet(basisSetName, mol);

        Integrals::MolInts mints;
        std::stringstream console;
        HF::HF_Wfn rhfWfn = HF::RHF(mol,
                                    basisSet,
                                    1e-08,
                                    100,
                                    &mints,
                                    nullptr,
                                    &console);
        fmt::print("{}\n", console.str());
        console.str("");

        CC::RCCSD_Wfn ccsdWfn = CC::RCCSD_T(rhfWfn, mints, nullptr, &console);

        fmt::print("{}\n", console.str());
        console.str("");

        fmt::print("\n\n--- CCSD(T) Single Point Energy ---\n");
        fmt::print("  Molecule = {}\n", moleculeName ? moleculeName : "unknown");
        fmt::print("  E(RHF) = {} hartrees\n", rhfWfn.E_HF);
        fmt::print("  E(CCSD(T) correlation) = {} hartrees\n", ccsdWfn.E_CCSD + ccsdWfn.E_T);
        fmt::print("  E(Total) = {} hartrees\n", ccsdWfn.E_CCSD + rhfWfn.E_HF + ccsdWfn.E_T);
    }
    //
    namespace {
        //The RHF reference of a coupled cluster driver, printing its output
        HF::HF_Wfn ReferenceRHF(const char *basisSetName, const Molecule &mol, Integrals::MolInts &mints) {
            const BasisSet basisSet(basisSetName, mol);
            std::stringstream console;
            HF::HF_Wfn rhfWfn = HF::RHF(mol, basisSet, 1e-08, 100, &mints, nullptr, &console);
            fmt::print("{}\n", console.str());
            return rhfWfn;
        }
    }
    //
    void CCSDT(const char *basisSetName, const Molecule &mol, const char *moleculeName, bool quadruples) {
        const char *name = quadruples ? "CCSDT(Q)" : "CCSDT";
        fmt::print(fmt::emphasis::bold, "--- Performing {} calculation on {} ---\n", name,
                   moleculeName ? moleculeName : "unknown");
        Integrals::MolInts mints;
        const HF::HF_Wfn rhfWfn = ReferenceRHF(basisSetName, mol, mints);
        std::stringstream console;
        const CC::RCCSDT_Wfn wfn = quadruples
                                       ? CC::RCCSDT_Q(rhfWfn, mints, nullptr, &console)
                                       : CC::RCCSDT(rhfWfn, mints, nullptr, &console);
        fmt::print("{}\n", console.str());
        if (!wfn.converged) {
            fmt::print(fg(fmt::color::crimson), "CCSDT failed to converge\n");
            return;
        }
        fmt::print("\n\n--- {} Single Point Energy ---\n", name);
        fmt::print("  Molecule = {}\n", moleculeName ? moleculeName : "unknown");
        fmt::print("  E(RHF) = {:.10f} hartrees\n", rhfWfn.E_HF);
        fmt::print("  E(CCSDT correlation) = {:.10f} hartrees\n", wfn.E_CC);
        if (quadruples) {
            fmt::print("  E[Q] = {:.10f} hartrees\n", wfn.E_Q_Bracket);
            fmt::print("  E(Q) = {:.10f} hartrees\n", wfn.E_Q);
        }
        fmt::print("  E(Total) = {:.10f} hartrees\n", rhfWfn.E_HF + wfn.E_CC + wfn.E_Q);
    }
    //
    void CCSDTQ(const char *basisSetName, const Molecule &mol, const char *moleculeName) {
        fmt::print(fmt::emphasis::bold, "--- Performing CCSDTQ calculation on {} ---\n",
                   moleculeName ? moleculeName : "unknown");
        Integrals::MolInts mints;
        const HF::HF_Wfn rhfWfn = ReferenceRHF(basisSetName, mol, mints);
        std::stringstream console;
        const CC::RCCSDT_Wfn wfn = CC::RCCSDTQ(rhfWfn, mints, nullptr, &console);
        fmt::print("{}\n", console.str());
        if (!wfn.converged) {
            fmt::print(fg(fmt::color::crimson), "CCSDTQ failed to converge\n");
            return;
        }
        fmt::print("\n\n--- CCSDTQ Single Point Energy ---\n");
        fmt::print("  Molecule = {}\n", moleculeName ? moleculeName : "unknown");
        fmt::print("  E(RHF) = {:.10f} hartrees\n", rhfWfn.E_HF);
        fmt::print("  E(CCSDTQ correlation) = {:.10f} hartrees\n", wfn.E_CC);
        fmt::print("  E(Total) = {:.10f} hartrees\n", rhfWfn.E_HF + wfn.E_CC);
    }
    //
    void GenericCC(const char *basisSetName, const Molecule &mol, const char *moleculeName,
                   const GenericCCOptions &options) {
        const std::string name = CC::Generic::MethodName(options.level, options.perturbative);
        fmt::print(fmt::emphasis::bold, "--- Performing {} calculation on {} ---\n", name,
                   moleculeName ? moleculeName : "unknown");
        Integrals::MolInts mints;
        const HF::HF_Wfn rhfWfn = ReferenceRHF(basisSetName, mol, mints);
        std::stringstream console;
        const CC::Generic::GenericCC_Wfn wfn = CC::Generic::CC(rhfWfn, mints, options.level, options.perturbative,
                                                               nullptr, &console);
        fmt::print("{}\n", console.str());
        if (!wfn.converged) {
            fmt::print(fg(fmt::color::crimson), "{} did not run or failed to converge\n", name);
            return;
        }
        const std::string solved = CC::Generic::MethodName(wfn.level, false);
        fmt::print("\n\n--- {} Single Point Energy ---\n", CC::Generic::MethodName(wfn.level, options.perturbative));
        fmt::print("  Molecule = {}\n", moleculeName ? moleculeName : "unknown");
        fmt::print("  E(RHF) = {:.10f} hartrees\n", rhfWfn.E_HF);
        fmt::print("  E({} correlation) = {:.10f} hartrees\n", solved, wfn.E_CC);
        if (options.perturbative)
            fmt::print("  E({} correction) = {:.10f} hartrees\n", CC::Generic::MethodName(wfn.level, true),
                       wfn.E_PT);
        fmt::print("  E(Total) = {:.10f} hartrees\n", rhfWfn.E_HF + wfn.E_CC + wfn.E_PT);
    }
    //
    void CCQMC(const char *basisSetName, const Molecule &mol, const char *moleculeName,
               std::optional<uint64_t> seed) {
        fmt::print(fmt::emphasis::bold, "--- Performing CCQMC calculation on {} ---\n",
                   moleculeName ? moleculeName : "unknown");

        BasisSet basisSet(basisSetName, mol);

        std::stringstream console;
        Integrals::MolInts mints;
        HF::HF_Wfn rhfWfn = HF::RHF(mol, basisSet, 1E-8, 100,
                                    &mints, nullptr, &console);
        fmt::print("{}\n", console.str());
        console.str("");

        double E_CC = QMC::CC::CCQMC(rhfWfn, mints, nullptr, {}, seed);

        fmt::print("\n\n--- Coupled-Cluster Quantum Monte Carlo Single Point Energy ---\n");
        fmt::print("  Molecule = {}\n", moleculeName ? moleculeName : "unknown");
        fmt::print("  E(RHF) = {} hartrees\n", rhfWfn.E_HF);
        fmt::print("  E(CCQMC correlation) = {} hartrees\n", E_CC - rhfWfn.E_HF);
        fmt::print("  E(Total) = {} hartrees\n", E_CC);
    }
    //
    //
#pragma endregion
    //
    //
#pragma region F12 theories
    //
    //
    namespace {
        //Prepares a F12 calculation, printing its progress
        F12::F12Calculation PrepareF12(const char *obsName, const char *cabsName, const Molecule &mol,
                                       bool buildQMCIntegrals = false) {
            std::stringstream console;
            F12::F12Calculation calc = F12::PrepareF12Calculation(obsName, cabsName, mol, nullptr, &console,
                                                                  buildQMCIntegrals);
            fmt::print("{}", console.str());
            return calc;
        }
    }
    //
    void MP2_F12_Fixed(const char *obsName, const char *cabsName, const Molecule &mol,
                       const char *moleculeName) {
        const F12::F12Calculation calc = PrepareF12(obsName, cabsName, mol);

        auto f12Result = F12::MP2_F12_Fixed(calc.hfWfn, calc.ints, calc.idxs);

        fmt::print("\n\n--- MP2 F12 Single Point Energy ---\n");
        fmt::print(" --- Fixed amplitude approximation used --- \n");
        fmt::print("  Molecule = {}\n", moleculeName ? moleculeName : "unknown");
        fmt::print("  OBS = {}, CABS = {}\n", obsName, cabsName);
        fmt::print("  E(HF) = {} hartrees\n", calc.hfWfn.E_HF);
        fmt::print("  E(CABS singles correction) = {} hartrees\n", calc.E_CABSSingles);
        fmt::print("  E(MP2) = {} hartrees\n", f12Result.E_MP2);
        fmt::print("  E(F12 MP2) = {} hartrees\n", f12Result.E_F12_MP2);
        fmt::print("  E(Total) = {} hartrees\n\n", calc.hfWfn.E_HF + calc.E_CABSSingles + f12Result.E_MP2 +
                                                   f12Result.E_F12_MP2);
    }
    //
    void MP2_F12_Optimise(const char *obsName, const char *cabsName, const Molecule &mol,
                          const char *moleculeName) {
        const F12::F12Calculation calc = PrepareF12(obsName, cabsName, mol);

        auto f12Result = F12::MP2_F12_Optimise(calc.hfWfn, calc.ints, calc.idxs);

        fmt::print("\n\n--- MP2 F12 Single Point Energy ---\n");
        fmt::print(" --- Optimised amplitudes used --- \n");
        fmt::print("  Molecule = {}\n", moleculeName ? moleculeName : "unknown");
        fmt::print("  OBS = {}, CABS = {}\n", obsName, cabsName);
        fmt::print("  E(HF) = {} hartrees\n", calc.hfWfn.E_HF);
        fmt::print("  E(CABS singles correction) = {} hartrees\n", calc.E_CABSSingles);
        fmt::print("  E(MP2) = {} hartrees\n", f12Result.E_MP2);
        fmt::print("  E(F12 MP2) = {} hartrees\n", f12Result.E_F12_MP2);
        fmt::print("  E(Total) = {} hartrees\n\n", calc.hfWfn.E_HF + calc.E_CABSSingles + f12Result.E_MP2 +
                                                   f12Result.E_F12_MP2);
    }
    //
    void CCSD_F12b(const char *obsName, const char *cabsName, const Molecule &mol,
                   const char *moleculeName) {
        fmt::print(fmt::emphasis::bold, "--- Performing CCSD-F12b calculation on {} ---\n",
                   moleculeName ? moleculeName : "unknown");

        const F12::F12Calculation calc = PrepareF12(obsName, cabsName, mol);

        std::stringstream console;
        const F12::CCSD_F12bResult result = F12::CCSD_F12b(calc, nullptr, &console);
        fmt::print("{}\n", console.str());

        if (!result.converged) {
            fmt::print(fg(fmt::color::crimson), "CCSD-F12b failed to converge\n");
            return;
        }

        fmt::print("\n\n--- CCSD-F12b Single Point Energy ---\n");
        fmt::print(" --- 3C(FIX) ansatz with the CABS approximation --- \n");
        fmt::print("  Molecule = {}\n", moleculeName ? moleculeName : "unknown");
        fmt::print("  OBS = {}, CABS = {}\n", obsName, cabsName);
        fmt::print("  E(HF) = {:.10f} hartrees\n", calc.hfWfn.E_HF);
        fmt::print("  E(CABS singles correction) = {:.10f} hartrees\n", calc.E_CABSSingles);
        fmt::print("  E(MP2) = {:.10f} hartrees\n", result.E_MP2);
        fmt::print("  E(CCSD, with geminal coupling) = {:.10f} hartrees\n", result.E_CCSD);
        fmt::print("      of which E(coupling) = {:.10f} hartrees\n", result.E_Coupling);
        fmt::print("  E(F12 geminals) = {:.10f} hartrees\n", result.E_F12);
        fmt::print("  E(CCSD-F12b correlation) = {:.10f} hartrees\n", result.CorrelationEnergy());
        fmt::print(fg(fmt::color::green), "  E(Total) = {:.10f} hartrees\n\n",
                   calc.hfWfn.E_HF + calc.E_CABSSingles + result.CorrelationEnergy());
    }
    //
    //
#pragma endregion
    //
    //
#pragma region F12-QMC theories
    //
    //
    void CCSD_QMC_MP2_F12(const char *obsName, const char *cabsName,
                          const Molecule &mol, const char *moleculeName, std::optional<uint64_t> seed) {
        const F12::F12Calculation calc = PrepareF12(obsName, cabsName, mol, true);

        double ECCQMC_F12 = F12_QMC::CCSD_QMC_MP2_F12(calc.hfWfn, calc.ints, calc.idxs, seed);
        double ECorrelation = ECCQMC_F12 - calc.hfWfn.E_HF;

        fmt::print(fg(fmt::color::white), "\n\n--- CCSD QMC F12 Single Point Energy ---\n");
        fmt::print(fg(fmt::color::white), " --- Fixed amplitude approximation used --- \n");
        fmt::print(fg(fmt::color::white), "  Molecule = {}\n", moleculeName ? moleculeName : "unknown");
        fmt::print(fg(fmt::color::white), "  E(HF) = {:.8} hartrees\n",
                   calc.hfWfn.E_HF);
        fmt::print(fg(fmt::color::white), "  E(CABS singles correction) = {:.8} hartrees\n",
                   calc.E_CABSSingles);
        fmt::print(fg(fmt::color::white), "  E(CCQMC_F12) = {:.8} hartrees\n",
                   ECorrelation);
        fmt::print(fg(fmt::color::green), "  E(Total) = {:.8} hartrees\n\n",
                   calc.hfWfn.E_HF +
                   calc.E_CABSSingles +
                   ECorrelation);
    }
    //
    //
#pragma endregion
    //
    //
#pragma region Geometry optimisation
    //
    //
    bool IsStochastic(Method method) {
        return method == Method::FCIQMC || method == Method::CCQMC || method == Method::CCSD_QMC_MP2_F12;
    }
    //
    bool HasAnalyticGradient(Method method) {
        return method == Method::RHF || method == Method::UHF;
    }
    //
    namespace {
        //SCF convergence of the optimisation's energies: finite differences divide their errors by the step
        constexpr double OPT_SCF_CONVERGENCE = 1e-10;
        constexpr size_t OPT_SCF_MAX_ITERATIONS = 200;
        //
        //The total energy of a geometry with any deterministic method, or nothing if it did not converge. The
        //method's output goes to console.
        std::optional<double> Energy(Method method, const char *basisSetName, const char *cabsName,
                                     const Molecule &mol, std::stringstream &console,
                                     const HF::DHFOptions &dhfOptions, const DC::ActiveSpace &active,
                                     const GenericCCOptions &cc, const MCSCF::CASOptions &cas) {
            if (IsStochastic(method))
                throw std::invalid_argument("A stochastic method has no well-defined geometry gradient");

            switch (method) {
                case Method::MP2_F12_Fixed:
                case Method::MP2_F12_Opt:
                case Method::CCSD_F12b: {
                    const F12::F12Calculation calc = F12::PrepareF12Calculation(basisSetName, cabsName, mol, nullptr,
                                                                                &console);
                    const double reference = calc.hfWfn.E_HF + calc.E_CABSSingles;
                    if (method == Method::CCSD_F12b) {
                        const F12::CCSD_F12bResult result = F12::CCSD_F12b(calc, nullptr, &console);
                        if (!result.converged)
                            return std::nullopt;
                        return reference + result.CorrelationEnergy();
                    }
                    const F12::MP2F12Result result = method == Method::MP2_F12_Fixed
                                                         ? F12::MP2_F12_Fixed(calc.hfWfn, calc.ints, calc.idxs)
                                                         : F12::MP2_F12_Optimise(calc.hfWfn, calc.ints, calc.idxs);
                    return reference + result.E_MP2 + result.E_F12_MP2;
                }
                default:
                    break;
            }

            const BasisSet basisSet(basisSetName, mol);
            if (IsDiracCoulomb(method)) {
                HF::DHFOptions options = dhfOptions;
                options.convergeLimit = OPT_SCF_CONVERGENCE;
                options.maxIterations = OPT_SCF_MAX_ITERATIONS;
                const DCEnergies e = RunDiracCoulomb(method, basisSet, mol, options, active, 1e-10, console);
                if (!e.converged)
                    return std::nullopt;
                return e.dhf + (method == Method::DC_MP2 ? e.mp2 : e.ccsd + e.triples);
            }
            if (method == Method::DHF) {
                HF::DHFOptions options = dhfOptions;
                options.convergeLimit = OPT_SCF_CONVERGENCE;
                options.maxIterations = OPT_SCF_MAX_ITERATIONS;
                const HF::DHF_Wfn dhf = HF::DHF(mol, basisSet, options, nullptr, &console);
                if (!dhf.converged)
                    return std::nullopt;
                return dhf.E_DHF;
            }
            if (method == Method::DFT)
                return DFT::KS_DFT(mol, basisSet, Quadrature::MolGrid::MEDIUM_RES, nullptr, &console).E_KS;
            if (IsMCSCF(method)) {
                //Converged well beyond the finite-difference step
                MCSCF::CASOptions options = cas;
                options.energyTolerance = std::min(options.energyTolerance, 1e-10);
                options.gradientTolerance = std::min(options.gradientTolerance, 1e-6);
                options.ciResidualTolerance = std::min(options.ciResidualTolerance, 1e-9);
                const Integrals::MolInts mints = Integrals::EvaluateMolecularIntegrals(basisSet, mol.GetAtoms());
                const MCSCF::StartingOrbitals start = MCSCF::MakeStartingOrbitals(mints, mol, options, nullptr,
                                                                                  &console);
                const MCSCF::CAS_Wfn wfn = MCSCF::RunCAS(method == Method::CASSCF, mints, mol, start, options,
                                                         nullptr, &console);
                if (!wfn.converged)
                    return std::nullopt;
                return wfn.energy;
            }
            if (method == Method::UHF)
                return HF::UHF(mol, basisSet, OPT_SCF_CONVERGENCE, OPT_SCF_MAX_ITERATIONS, nullptr, nullptr,
                               &console).E_HF;

            Integrals::MolInts mints;
            const HF::HF_Wfn rhf = HF::RHF(mol, basisSet, OPT_SCF_CONVERGENCE, OPT_SCF_MAX_ITERATIONS, &mints,
                                           nullptr, &console);
            switch (method) {
                case Method::RHF:
                    return rhf.E_HF;
                case Method::MP2:
                    return rhf.E_HF + HF::MP2_RHF_ClosedShellAO(rhf, mints.eri, nullptr, &console);
                case Method::CCSD:
                case Method::CCSD_T: {
                    const CC::RCCSD_Wfn ccsd = method == Method::CCSD
                                                   ? CC::RCCSD_DIIS(rhf, mints, nullptr, &console)
                                                   : CC::RCCSD_T(rhf, mints, nullptr, &console);
                    if (!ccsd.converged)
                        return std::nullopt;
                    return rhf.E_HF + ccsd.E_CCSD + (method == Method::CCSD_T ? ccsd.E_T : 0.0);
                }
                case Method::CCSDT:
                case Method::CCSDT_Q:
                case Method::CCSDTQ: {
                    const CC::RCCSDT_Wfn wfn = method == Method::CCSDT
                                                   ? CC::RCCSDT(rhf, mints, nullptr, &console)
                                                   : method == Method::CCSDT_Q
                                                         ? CC::RCCSDT_Q(rhf, mints, nullptr, &console)
                                                         : CC::RCCSDTQ(rhf, mints, nullptr, &console);
                    if (!wfn.converged)
                        return std::nullopt;
                    return rhf.E_HF + wfn.E_CC + wfn.E_Q;
                }
                case Method::CC_N: {
                    const CC::Generic::GenericCC_Wfn wfn = CC::Generic::CC(rhf, mints, cc.level, cc.perturbative,
                                                                           nullptr, &console);
                    if (!wfn.converged)
                        return std::nullopt;
                    return rhf.E_HF + wfn.E_CC + wfn.E_PT;
                }
                case Method::FCI: {
                    const CI::CI_Wfn ci = CI::CI(rhf, mints, mol.CalculateVnn(), -1, nullptr, &console);
                    if (ci.E_CI.size() == 0)
                        return std::nullopt;
                    return ci.E_CI(0);
                }
                default:
                    throw std::logic_error("Unhandled method");
            }
        }
    }
    //
    bool OptimiseGeometry(Method method, const char *basisSetName, const char *cabsName, const Molecule &mol,
                          const char *moleculeName, Optimise::Convergence convergence,
                          const HF::DHFOptions &dhfOptions, const DC::ActiveSpace &active,
                          const GenericCCOptions &cc, const MCSCF::CASOptions &cas) {
        fmt::print(fmt::emphasis::bold, "--- Optimising the geometry of {} ---\n",
                   moleculeName ? moleculeName : "unknown");
        if (IsStochastic(method)) {
            fmt::print(fg(fmt::color::crimson), "Geometry optimisation needs a deterministic method; the QMC "
                       "energies are stochastic\n");
            return false;
        }
        const bool analytic = HasAnalyticGradient(method);
        fmt::print("  Gradients: {}\n  Convergence: {}\n\n",
                   analytic
                       ? std::string("analytic")
                       : fmt::format("central finite differences ({} energies per geometry)",
                                     6 * mol.GetNoAtoms() + 1),
                   Optimise::ConvergenceName(convergence));

        //The output of the individual calculations is not shown, only that of the optimiser
        auto Evaluate = [&](const Molecule &m) -> std::optional<Optimise::Point> {
            std::stringstream console;
            if (analytic) {
                const BasisSet basisSet(basisSetName, m);
                const HF::HF_Wfn wfn = method == Method::UHF
                                           ? HF::UHF(m, basisSet, OPT_SCF_CONVERGENCE, OPT_SCF_MAX_ITERATIONS,
                                                     nullptr, nullptr, &console)
                                           : HF::RHF(m, basisSet, OPT_SCF_CONVERGENCE, OPT_SCF_MAX_ITERATIONS,
                                                     nullptr, nullptr, &console);
                const std::optional<Gradients::Gradient> gradient = Gradients::SCF(m, basisSet, wfn);
                if (!gradient)
                    return std::nullopt;
                return Optimise::Point{wfn.E_HF, *gradient};
            }

            auto E = [&](const Molecule &g) {
                console.str("");
                return Energy(method, basisSetName, cabsName, g, console, dhfOptions, active, cc, cas);
            };
            const std::optional<double> energy = E(m);
            if (!energy)
                return std::nullopt;
            const std::optional<Gradients::Gradient> gradient = Gradients::FiniteDifference(m, E);
            if (!gradient)
                return std::nullopt;
            return Optimise::Point{*energy, *gradient};
        };

        Optimise::Settings settings;
        settings.criteria = Optimise::GetCriteria(convergence);
        const Optimise::Result result = Optimise::GDIIS(mol, Evaluate, settings, nullptr, &std::cout);
        std::cout << std::flush;

        if (result.status == Optimise::Status::Failed) {
            fmt::print(fg(fmt::color::crimson), "Geometry optimisation failed: an energy or gradient could not be "
                       "evaluated (e.g. a calculation did not converge)\n");
            return false;
        }

        fmt::print("\n--- Geometry Optimisation Summary ---\n");
        fmt::print("  Molecule = {}\n", moleculeName ? moleculeName : "unknown");
        fmt::print("  {:>4}  {:>18}  {:>11}  {:>10}  {:>10}  {}\n", "Geom", "E / Eh", "dE / Eh", "max force",
                   "max step", "step");
        for (size_t i = 0; i < result.history.size(); i++) {
            const Optimise::Step &step = result.history[i];
            const double dE = i ? step.energy - result.history[i - 1].energy : 0.0;
            fmt::print("  {:>4}  {:>18.10f}  {:>11.3e}  {:>10.3e}  {:>10.3e}  {}\n", step.iteration, step.energy,
                       dE, step.maxForce, step.maxStep, step.stepType);
        }
        if (!result.Converged()) {
            fmt::print(fg(fmt::color::crimson), "  The optimisation did not converge; the last geometry is:\n");
            Optimise::WriteXYZ(std::cout, result.geometry, "Last geometry (angstrom)");
            return false;
        }
        fmt::print(fg(fmt::color::green), "  E(Total, optimised) = {:.10f} hartrees after {} geometries\n",
                   result.energy, result.history.size());
        fmt::print("  E(optimised) - E(initial) = {:.10f} hartrees\n\n",
                   result.energy - result.history.front().energy);
        return true;
    }
    //
    //
#pragma endregion
    //
    //
}
