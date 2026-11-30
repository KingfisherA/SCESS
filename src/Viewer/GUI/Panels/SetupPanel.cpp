#include "Panels.h"
//
#include <algorithm>
#include <cctype>
#include <cstdio>
#include <ImGui/imgui.h>
//
#include "Quantum/Basis/BasisSet.h"
#include "Quantum/MCSCF/MCSCF.h"
#include "Viewer/GUI/ImSpinner.h"
#include "Viewer/GUI/Theme.h"
#include "Viewer/GUI/Widgets.h"

namespace SCESS::Viewer {
    namespace {
        bool ContainsIgnoreCase(const std::string &text, const char *filter) {
            if (!filter || !*filter)
                return true;
            const std::string f = filter;
            const auto it = std::search(text.begin(), text.end(), f.begin(), f.end(), [](char a, char b) {
                return std::tolower((unsigned char) a) == std::tolower((unsigned char) b);
            });
            return it != text.end();
        }
    }

    void SetupPanel::DrawBasisCombo(ViewerContext &ctx, const char *id, std::string &selected, bool cabs) {
        CalculationSession &session = ctx.session;
        const std::string preview = selected.empty() ? "Choose..." : selected;
        if (!ImGui::BeginCombo(id, preview.c_str(), ImGuiComboFlags_HeightLargest))
            return;

        if (ImGui::IsWindowAppearing()) {
            ImGui::SetKeyboardFocusHere();
            mBasisFilter[0] = '\0';
        }
        ImGui::SetNextItemWidth(-FLT_MIN);
        ImGui::InputTextWithHint("##filter", "Search basis sets", mBasisFilter, sizeof(mBasisFilter));

        //Orbital basis sets exclude the CABS family; any basis set may be used as a CABS, CABS family first
        std::vector<std::string> families = BasisLibrary::ListFamilies();
        if (cabs) {
            std::erase(families, std::string(BasisLibrary::CABS_FAMILY));
            families.insert(families.begin(), BasisLibrary::CABS_FAMILY);
        }

        for (const std::string &family: families) {
            if (!cabs && family == BasisLibrary::CABS_FAMILY)
                continue;
            bool headerShown = false;
            for (const BasisSetInfo &info: BasisLibrary::List()) {
                if (info.family != family || !ContainsIgnoreCase(info.name, mBasisFilter))
                    continue;
                if (!headerShown) {
                    ImGui::SeparatorText(family == BasisLibrary::CABS_FAMILY ? "CABS (OptRI)" : family.c_str());
                    headerShown = true;
                }
                const bool isSelected = info.name == selected;
                if (ImGui::Selectable(info.name.c_str(), isSelected)) {
                    selected = info.name;
                    if (cabs)
                        session.Settings().cabsFollowsBasis = false;
                    else
                        session.UpdateDefaultCABS();
                }
                if (isSelected && ImGui::IsWindowAppearing())
                    ImGui::SetScrollHereY();
                if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayNormal) && session.GetMolecule()) {
                    const CalculationSession::BasisSize &size = session.GetBasisSize(info.name);
                    if (size.error.empty())
                        ImGui::SetTooltip("%zu basis functions for %s", size.functions,
                                          session.GetMoleculeName().c_str());
                    else
                        ImGui::SetTooltip("%s", size.error.c_str());
                }
            }
        }
        ImGui::EndCombo();
    }

    void SetupPanel::Draw(ViewerContext &ctx) {
        if (!ctx.showSetup)
            return;
        SetNextPanelClass();
        if (!ImGui::Begin(PanelName::SETUP, &ctx.showSetup)) {
            ImGui::End();
            return;
        }

        CalculationSession &session = ctx.session;
        CalculationSettings &settings = session.Settings();
        const bool running = session.IsRunning();
        const MethodInfo &method = GetInfo(settings.method);

        ImGui::BeginDisabled(running);
        if (Widgets::BeginProperties("##setup")) {
            // -- Task --
            Widgets::PropertyRow("Task", "Calculate the energy of the current geometry, or move the atoms to the "
                                 "nearest minimum of the energy (GDIIS)");
            constexpr const char *TASKS[] = {"Single-point energy", "Geometry optimisation"};
            if (ImGui::BeginCombo("##task", TASKS[settings.optimiseGeometry ? 1 : 0])) {
                for (int t = 0; t < 2; t++)
                    if (ImGui::Selectable(TASKS[t], settings.optimiseGeometry == (t == 1)))
                        settings.optimiseGeometry = t == 1;
                ImGui::EndCombo();
            }
            if (settings.optimiseGeometry) {
                Widgets::PropertyRow("UFF first", "Relax the geometry with the UFF force field (in milliseconds) "
                                     "before the quantum optimisation, so it starts near a minimum and needs fewer "
                                     "geometries. Best for drawn or rough geometries; a good experimental geometry "
                                     "is better left as it is.");
                ImGui::Checkbox("##preOptimise", &settings.preOptimiseUFF);
            }

            // -- Correlation method --
            Widgets::PropertyRow("Method", "The electron correlation method, or None for the SCF reference only");
            if (ImGui::BeginCombo("##method", method.name, ImGuiComboFlags_HeightLargest)) {
                const char *lastFamily = nullptr;
                for (const MethodInfo &m: Methods()) {
                    if (m.family[0] && (!lastFamily || std::string(lastFamily) != m.family)) {
                        ImGui::SeparatorText(m.family);
                        lastFamily = m.family;
                    }
                    if (ImGui::Selectable(m.name, m.id == settings.method)) {
                        settings.method = m.id;
                        mNote.clear();
                        if (!IsCompatible(settings.reference, m.id)) {
                            const Reference required = RequiredReference(m.id);
                            mNote = std::string(m.name) + " is built on a " + GetInfo(required).shortName +
                                    " reference, so the reference was set to " + GetInfo(required).shortName + ".";
                            settings.reference = required;
                        }
                    }
                    Widgets::ItemTooltip(m.description);
                    if (m.id == settings.method && ImGui::IsWindowAppearing())
                        ImGui::SetItemDefaultFocus();
                }
                ImGui::EndCombo();
            }
            if (settings.method == Method::CC_N) {
                Widgets::PropertyRow("Excitation level", "The highest excitation n of the cluster operator: 2 is "
                                     "CCSD, 3 CCSDT, 4 CCSDTQ, 5 CCSDTQP...");
                ImGui::InputInt("##ccLevel", &settings.ccLevel, 1, 1);
                settings.ccLevel = std::clamp(settings.ccLevel, 1, 16);
                Widgets::PropertyRow("(n+1) correction", "Add the perturbative CC(n)(n+1) correction: (T) for n = 2, "
                                     "(Q) for n = 3");
                ImGui::Checkbox("##ccPT", &settings.ccPerturbative);
            }
            if (IsMCSCF(settings.method)) {
                Widgets::PropertyRow("Active electrons", "Electrons in the active space; the others doubly occupy "
                                     "the inactive orbitals");
                ImGui::InputInt("##casElectrons", &settings.casElectrons, 1, 2);
                settings.casElectrons = std::clamp(settings.casElectrons, 0, 128);
                Widgets::PropertyRow("Active orbitals", "Orbitals in the active space (at most 64)");
                ImGui::InputInt("##casOrbitals", &settings.casOrbitals, 1, 2);
                settings.casOrbitals = std::clamp(settings.casOrbitals, 0, MCSCF::MAX_ACTIVE_ORBITALS);
                Widgets::PropertyRow("Root", "The state of the multiplicity to calculate: 0 is the lowest, 1 the "
                                     "next...");
                ImGui::InputInt("##casRoot", &settings.casRoot, 1, 1);
                settings.casRoot = std::clamp(settings.casRoot, 0, 100);
                Widgets::PropertyRow("Choose orbitals", "Empty for the orbitals after the inactive ones, or the "
                                     "1-based numbers of the active orbitals among the starting orbitals (RHF "
                                     "orbitals in energy order; for open shells UHF natural orbitals, the doubly, "
                                     "singly and empty ones each in energy order), e.g. 5,6,7,8");
                char active[256];
                std::snprintf(active, sizeof(active), "%s", settings.casActiveOrbitals.c_str());
                ImGui::SetNextItemWidth(-FLT_MIN);
                if (ImGui::InputTextWithHint("##casActive", "automatic", active, sizeof(active)))
                    settings.casActiveOrbitals = active;
            }

            // -- Excited states and densities --
            if (IsExcitedStateMethod(settings.method)) {
                Widgets::PropertyRow("Excited states", "The number of excited states of each spin (0: none for "
                                     "FCI, CISD and the CAS methods, 5 for CIS and EOM-CCSD)");
                ImGui::InputInt("##excitedRoots", &settings.excitedRoots, 1, 1);
                settings.excitedRoots = std::clamp(settings.excitedRoots, 0, 100);
                Widgets::PropertyRow("Up to (eV)", "Every state up to this excitation energy (0 for no limit); "
                                     "with a number of states, those of them below it");
                ImGui::InputDouble("##excitedEmax", &settings.excitedEmax, 0.5, 1.0, "%.2f");
                settings.excitedEmax = std::clamp(settings.excitedEmax, 0.0, 1000.0);
                if (!IsMCSCF(settings.method)) {
                    Widgets::PropertyRow("Spin", "The excited states found: singlets, triplets or both (the CAS "
                                         "methods find states of the multiplicity)");
                    static const char *SPINS[] = {"Singlets", "Triplets", "Both"};
                    settings.excitedSpin = std::clamp(settings.excitedSpin, 0, 2);
                    ImGui::Combo("##excitedSpin", &settings.excitedSpin, SPINS, 3);
                }
            }
            if (SupportsDensity(settings.reference, settings.method)) {
                Widgets::PropertyRow("Densities", "One-particle densities: natural orbitals and density "
                                     "isosurfaces (Orbitals panel) of the ground and excited states. CCSD and "
                                     "EOM-CCSD solve the Lambda equations for them (unrelaxed densities).");
                ImGui::Checkbox("##densities", &settings.densities);
            }

            // -- Reference --
            Widgets::PropertyRow("Reference", "The self-consistent field reference");
            if (ImGui::BeginCombo("##reference", GetInfo(settings.reference).shortName)) {
                for (const ReferenceInfo &r: References()) {
                    std::string reason;
                    const bool compatible = IsCompatible(r.id, settings.method, &reason);
                    ImGui::BeginDisabled(!compatible);
                    if (ImGui::Selectable(r.name, r.id == settings.reference)) {
                        settings.reference = r.id;
                        mNote.clear();
                    }
                    ImGui::EndDisabled();
                    Widgets::ItemTooltip(compatible ? r.description : reason.c_str());
                }
                ImGui::EndCombo();
            }

            // -- Charge and multiplicity --
            Widgets::PropertyRow("Charge", "Net charge of the molecule (positive for a cation)");
            ImGui::InputInt("##charge", &settings.charge, 1, 1);
            if (const Molecule *molecule = ctx.session.GetMolecule()) {
                const int nuclear = (int) molecule->GetNoElectrons() + molecule->GetNetCharge();
                settings.charge = std::clamp(settings.charge, -20, nuclear);
            }
            Widgets::PropertyRow("Multiplicity", "Spin multiplicity 2S + 1 (UHF and the CAS methods); 0 for the "
                                 "lowest, 1 for an even number of electrons and 2 for an odd number");
            ImGui::InputInt("##multiplicity", &settings.multiplicity, 1, 1);
            settings.multiplicity = std::clamp(settings.multiplicity, 0, 21);
            if (settings.multiplicity == 0) {
                ImGui::SameLine();
                ImGui::TextDisabled("(%d)", ctx.session.Multiplicity());
            }

            // -- Basis sets --
            Widgets::PropertyRow("Basis set", "The orbital basis set (OBS)");
            DrawBasisCombo(ctx, "##basis", settings.basis, false);

            if (method.isF12) {
                Widgets::PropertyRow("CABS", "The complementary auxiliary basis set of the F12 methods. The OBS is "
                                     "projected out of OBS + CABS.");
                const float checkWidth = ImGui::GetFrameHeight() + ImGui::CalcTextSize("Auto").x +
                                         ImGui::GetStyle().ItemInnerSpacing.x;
                ImGui::SetNextItemWidth(-(checkWidth + ImGui::GetStyle().ItemSpacing.x));
                DrawBasisCombo(ctx, "##cabs", settings.cabs, true);
                ImGui::SameLine();
                if (ImGui::Checkbox("Auto", &settings.cabsFollowsBasis))
                    session.UpdateDefaultCABS();
                Widgets::ItemTooltip("Use the OptRI set recommended for the orbital basis set, e.g.\n"
                    "cc-pVDZ-F12 -> cc-pVDZ-F12-OptRI, cc-pVDZ and aug-cc-pVDZ -> aug-cc-pVDZ-OptRI");
            }

            if (settings.method == Method::None && settings.reference == Reference::KS_DFT) {
                Widgets::PropertyRow("DFT grid", "Resolution of the molecular integration grid");
                if (ImGui::BeginCombo("##grid", DFTGridResName(settings.dftGrid))) {
                    for (int g = 0; g <= (int) DFTGridRes::Ultrafine; g++)
                        if (ImGui::Selectable(DFTGridResName((DFTGridRes) g), (int) settings.dftGrid == g))
                            settings.dftGrid = (DFTGridRes) g;
                    ImGui::EndCombo();
                }
            }

            if (EffectiveReference(settings.reference, settings.method) == Reference::DHF) {
                Widgets::PropertyRow("(SS|SS)", "Include the small component two electron integrals. Leaving "
                                     "them out saves a third of the memory and changes heavy atom energies by a "
                                     "small fraction of a hartree.");
                ImGui::Checkbox("##ssss", &settings.dhfIncludeSSSS);

                Widgets::PropertyRow("Nucleus", "A point charge, or the Gaussian charge distribution of Visscher "
                                     "and Dyall (finite nucleus)");
                constexpr const char *NUCLEI[] = {"Point charge", "Gaussian (finite)"};
                if (ImGui::BeginCombo("##nucleus", NUCLEI[settings.dhfGaussianNucleus ? 1 : 0])) {
                    for (int m = 0; m < 2; m++)
                        if (ImGui::Selectable(NUCLEI[m], settings.dhfGaussianNucleus == (m == 1)))
                            settings.dhfGaussianNucleus = m == 1;
                    ImGui::EndCombo();
                }

                Widgets::PropertyRow("QED: VP", "Vacuum polarisation potential added to the core Hamiltonian: "
                                     "the Uehling potential of each nucleus, optionally with the simple "
                                     "Wichmann-Kroll potential of Flambaum and Ginges");
                constexpr HF::QEDVacuumPolarisation VPS[] = {
                    HF::QEDVacuumPolarisation::None, HF::QEDVacuumPolarisation::Uehling,
                    HF::QEDVacuumPolarisation::UehlingWichmannKroll
                };
                if (ImGui::BeginCombo("##qedvp", HF::QEDName(settings.qedVacuumPolarisation))) {
                    for (const HF::QEDVacuumPolarisation vp: VPS)
                        if (ImGui::Selectable(HF::QEDName(vp), settings.qedVacuumPolarisation == vp))
                            settings.qedVacuumPolarisation = vp;
                    ImGui::EndCombo();
                }

                Widgets::PropertyRow("QED: SE", "Electron self-energy: the Flambaum-Ginges radiative potential, or "
                                     "the Shabaev-Tupitsyn-Yerokhin model QED operator (nuclei with Z >= 10)");
                constexpr HF::QEDSelfEnergy SES[] = {
                    HF::QEDSelfEnergy::None, HF::QEDSelfEnergy::FlambaumGinges, HF::QEDSelfEnergy::ModelOperator
                };
                if (ImGui::BeginCombo("##qedse", HF::QEDName(settings.qedSelfEnergy))) {
                    for (const HF::QEDSelfEnergy se: SES)
                        if (ImGui::Selectable(HF::QEDName(se), settings.qedSelfEnergy == se))
                            settings.qedSelfEnergy = se;
                    ImGui::EndCombo();
                }

                const bool anyQED = settings.qedVacuumPolarisation != HF::QEDVacuumPolarisation::None ||
                                    settings.qedSelfEnergy != HF::QEDSelfEnergy::None;
                Widgets::PropertyRow("QED: relax", "Converge DHF again with the QED potentials in the Fock matrix "
                                     "(relaxed spinors, used by the correlated methods). Otherwise only the first "
                                     "order QED energy of the DHF density is added.");
                ImGui::BeginDisabled(!anyQED);
                ImGui::Checkbox("##qedrelax", &settings.qedRelax);
                ImGui::EndDisabled();

                if (IsDiracCoulomb(settings.method)) {
                    Widgets::PropertyRow("Frozen core", "Core electrons (one per spinor) left uncorrelated, e.g. 10 "
                                         "for the 1s, 2s and 2p of argon");
                    ImGui::InputInt("##frozen", &settings.dcFrozenCore, 2, 10);
                    const Molecule *molecule = ctx.session.GetMolecule();
                    settings.dcFrozenCore = std::clamp(settings.dcFrozenCore, 0,
                                                       molecule ? std::max(0, (int) molecule->GetNoElectrons() - 1)
                                                                : 0);

                    Widgets::PropertyRow("Virtual cutoff", "Leave out the virtual spinors above this energy "
                                         "(hartrees)");
                    ImGui::Checkbox("##vcutOn", &settings.dcUseVirtualCutoff);
                    ImGui::SameLine();
                    ImGui::BeginDisabled(!settings.dcUseVirtualCutoff);
                    ImGui::SetNextItemWidth(-FLT_MIN);
                    ImGui::InputDouble("##vcut", &settings.dcVirtualCutoff, 1.0, 10.0, "%.2f Eh");
                    ImGui::EndDisabled();
                }
            }
            Widgets::EndProperties();
        }

        // -- Advanced options --
        if (ImGui::TreeNode("Advanced")) {
            if (Widgets::BeginProperties("##advanced")) {
                const bool hasSCFOptions = !method.isF12 && settings.reference != Reference::KS_DFT;
                if (hasSCFOptions) {
                    Widgets::PropertyRow("SCF convergence", "Energy change between SCF iterations at convergence, "
                                         "in hartrees");
                    ImGui::InputDouble("##scfConv", &settings.scfConvergence, 0.0, 0.0, "%.0e");
                    settings.scfConvergence = std::clamp(settings.scfConvergence, 1e-14, 1e-3);

                    Widgets::PropertyRow("SCF max. iterations");
                    ImGui::InputInt("##scfIter", &settings.scfMaxIterations, 10, 50);
                    settings.scfMaxIterations = std::clamp(settings.scfMaxIterations, 1, 10000);
                }

                if (settings.method != Method::None && !method.isF12 && !IsDiracCoulomb(settings.method)) {
                    Widgets::PropertyRow("Reuse SCF", "Skip the RHF calculation when the last one was for the same "
                                         "molecule, basis set and convergence");
                    ImGui::Checkbox("##reuse", &settings.reuseSCF);
                }

                if (settings.method == Method::CASSCF) {
                    Widgets::PropertyRow("MCSCF convergence", "Energy change between macro-iterations at "
                                         "convergence, in hartrees (the orbital gradient to 0.1 of its square "
                                         "root)");
                    ImGui::InputDouble("##mcscfConv", &settings.mcscfConvergence, 0.0, 0.0, "%.0e");
                    settings.mcscfConvergence = std::clamp(settings.mcscfConvergence, 1e-12, 1e-4);
                    Widgets::PropertyRow("MCSCF max. iterations");
                    ImGui::InputInt("##mcscfIter", &settings.mcscfMaxIterations, 10, 50);
                    settings.mcscfMaxIterations = std::clamp(settings.mcscfMaxIterations, 1, 10000);
                    Widgets::PropertyRow("Stability check", "At convergence, look for a negative curvature of the "
                                         "orbital Hessian and follow it down from a saddle point (e.g. one kept by "
                                         "the symmetry of the starting orbitals) to a minimum, which may break the "
                                         "symmetry");
                    ImGui::Checkbox("##mcscfStability", &settings.mcscfStabilityCheck);
                }

                if (method.isStochastic) {
                    Widgets::PropertyRow("Fixed seed", "Seed the random numbers so the result can be reproduced (on "
                                         "any number of threads)");
                    ImGui::Checkbox("##fixedSeed", &settings.fixedSeed);
                    if (settings.fixedSeed) {
                        ImGui::SameLine();
                        ImGui::SetNextItemWidth(-FLT_MIN);
                        ImGui::InputScalar("##seed", ImGuiDataType_U64, &settings.seed);
                    }
                }
                if (settings.optimiseGeometry) {
                    Widgets::PropertyRow("Opt. convergence", "Largest force and step (and their RMS) at which the "
                                         "geometry is converged");
                    if (ImGui::BeginCombo("##optConv", Optimise::ConvergenceName(settings.optConvergence))) {
                        for (int c = 0; c <= (int) Optimise::Convergence::VeryTight; c++) {
                            const auto convergence = (Optimise::Convergence) c;
                            if (ImGui::Selectable(Optimise::ConvergenceName(convergence),
                                                  settings.optConvergence == convergence))
                                settings.optConvergence = convergence;
                            const Optimise::Criteria criteria = Optimise::GetCriteria(convergence);
                            char tooltip[160];
                            std::snprintf(tooltip, sizeof(tooltip), "Max force %.1e, RMS force %.1e Eh/bohr\n"
                                          "Max step %.1e, RMS step %.1e bohr", criteria.maxForce, criteria.rmsForce,
                                          criteria.maxStep, criteria.rmsStep);
                            Widgets::ItemTooltip(tooltip);
                        }
                        ImGui::EndCombo();
                    }

                    Widgets::PropertyRow("Opt. max. geometries", "The optimisation stops (not converged) after "
                                         "this many geometries");
                    ImGui::InputInt("##optMax", &settings.optMaxGeometries, 10, 50);
                    settings.optMaxGeometries = std::clamp(settings.optMaxGeometries, 1, 1000);
                }
                if (!hasSCFOptions && settings.method == Method::None && !settings.optimiseGeometry)
                    ImGui::TextDisabled("No advanced options for this calculation");
                Widgets::EndProperties();
            }
            ImGui::TreePop();
        }
        ImGui::EndDisabled();

        // -- Summary --
        ImGui::Spacing();
        ImGui::SeparatorText("Summary");
        if (!mNote.empty())
            Widgets::ColouredWrappedText(Theme::Colour::Accent, mNote.c_str());

        const std::vector<std::string> problems = session.Problems();
        if (const Molecule *molecule = session.GetMolecule()) {
            const Reference reference = EffectiveReference(settings.reference, settings.method);
            const std::string name = CalculationName(reference, settings.method, settings.ccLevel,
                                                     settings.ccPerturbative, settings.casElectrons,
                                                     settings.casOrbitals, settings.casRoot);
            ImGui::Text("%s%s / %s on %s", settings.optimiseGeometry ? "Optimise " : "", name.c_str(),
                        settings.basis.c_str(), session.GetMoleculeName().c_str());
            if (settings.optimiseGeometry && !method.isStochastic)
                ImGui::TextDisabled("%sGDIIS with %s gradients", settings.preOptimiseUFF ? "UFF, then " : "",
                                    HasAnalyticGradient(reference, settings.method) ? "analytic" : "finite-difference");
            if (method.isF12)
                ImGui::TextDisabled("CABS: %s", settings.cabs.empty() ? "none" : settings.cabs.c_str());
            const CalculationSession::BasisSize &size = session.GetBasisSize(settings.basis);
            if (size.error.empty())
                ImGui::TextDisabled("%zu basis functions, %ld electrons, multiplicity %d", size.functions,
                                    session.Electrons(), session.Multiplicity());
            if (session.WillReuseSCF())
                ImGui::TextColored(Theme::Colour::Success, "Reusing the RHF solution of the last calculation");
        }
        for (const std::string &problem: problems)
            Widgets::ColouredWrappedText(Theme::Colour::Error, problem.c_str());
        for (const std::string &warning: session.Warnings())
            Widgets::ColouredWrappedText(Theme::Colour::Warning, warning.c_str());

        // -- Run / stop --
        ImGui::Spacing();
        const ImVec2 buttonSize{-FLT_MIN, ImGui::GetFrameHeight() * 1.5f};
        if (!running) {
            ImGui::BeginDisabled(!problems.empty());
            if (Widgets::ColouredButton(settings.optimiseGeometry ? "Optimise geometry" : "Run calculation",
                                        Theme::Colour::Run, buttonSize))
                session.Start();
            ImGui::EndDisabled();
            Widgets::ItemTooltip(problems.empty() ? "Ctrl/Cmd + R" : "Fix the problems above to run");
        } else {
            const bool stopping = session.IsStopping();
            ImGui::BeginDisabled(stopping);
            if (Widgets::ColouredButton(stopping ? "Stopping..." : "Stop calculation", Theme::Colour::Stop,
                                        buttonSize))
                session.RequestStop();
            ImGui::EndDisabled();
            Widgets::ItemTooltip("Esc");

            ImSpinner::SpinnerAtom("##atomSpinner", ImGui::GetFontSize() * 0.6f, 1.5f);
            ImGui::SameLine();
            ImGui::TextWrapped("%s %s (%s)", stopping ? "Stopping" : "Running",
                               session.RunningDescription().c_str(),
                               Widgets::FormatDuration(session.ElapsedSeconds()).c_str());
        }

        ImGui::End();
    }
}
