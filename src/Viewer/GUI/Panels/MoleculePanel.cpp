#include "Panels.h"
//
#include <boost/filesystem.hpp>
#include <ImGui/imgui.h>
//
#include "Viewer/GUI/Theme.h"
#include "Viewer/GUI/Widgets.h"
#include "Viewer/Scene/Elements.h"
#include "Viewer/Scene/SceneRenderer.h"
#include "Viewer/Session/ForceFieldTool.h"

namespace SCESS::Viewer {
    namespace {
        //kcal/mol/angstrom in one hartree/bohr
        constexpr double FORCE_UNIT = ForceField::KCAL_PER_MOL_PER_HARTREE * ANGSTROM_2_BOHR;

        struct ForceFieldConvergence {
            const char *name;
            //Largest force at convergence, kcal/mol/angstrom
            double maxForce;
        };
        constexpr ForceFieldConvergence FF_CONVERGENCE[] = {
            {"Loose", 0.1}, {"Normal", 0.01}, {"Tight", 0.001},
        };
    }

    void MoleculePanel::DrawForceField(ViewerContext &ctx) {
        CalculationSession &session = ctx.session;
        ForceFieldTool &ff = ctx.forceField;
        ForceFieldTool::Options &options = ff.GetOptions();
        const bool running = session.IsRunning();

        ImGui::BeginDisabled(running);
        const float width = (ImGui::GetContentRegionAvail().x - ImGui::GetStyle().ItemSpacing.x) * 0.5f;
        if (ff.IsRelaxing()) {
            if (ImGui::Button("Stop relaxing", {width, 0.0f}))
                ff.Stop();
        } else if (Widgets::ColouredButton("Relax geometry", Theme::Colour::Run, {width, 0.0f}))
            ff.Relax(session);
        Widgets::ItemTooltip(running
                                 ? "The geometry cannot be changed while a calculation is running"
                                 : "Move the atoms to the nearest minimum of the UFF force field energy, a good "
                                 "starting point for a quantum chemical geometry optimisation (Ctrl/Cmd + U). The "
                                 "bonds are found from the distances when the force field first takes the molecule "
                                 "and kept while it moves the atoms.");
        ImGui::SameLine();
        ImGui::BeginDisabled(!ff.OriginalGeometry());
        if (ImGui::Button("Revert", {-FLT_MIN, 0.0f}))
            ctx.RevertForceField();
        ImGui::EndDisabled();
        Widgets::ItemTooltip("Go back to the geometry before the force field moved the atoms");
        ImGui::EndDisabled();

        if (Widgets::BeginProperties("##forceField")) {
            Widgets::PropertyRow("Speed", "L-BFGS iterations shown each frame, or Instant to relax as fast as "
                                 "possible");
            ImGui::SliderInt("##ffSpeed", &options.iterationsPerFrame, 0, 20,
                             options.iterationsPerFrame == 0 ? "Instant" : "%d per frame",
                             ImGuiSliderFlags_AlwaysClamp);

            Widgets::PropertyRow("Convergence", "Largest force on any atom at convergence, in kcal/mol/angstrom");
            int level = 1;
            for (int i = 0; i < (int) std::size(FF_CONVERGENCE); i++)
                if (std::abs(options.minimiser.maxForce * FORCE_UNIT - FF_CONVERGENCE[i].maxForce) <
                    1e-3 * FF_CONVERGENCE[i].maxForce)
                    level = i;
            char preview[64];
            std::snprintf(preview, sizeof(preview), "%s (%g)", FF_CONVERGENCE[level].name,
                          FF_CONVERGENCE[level].maxForce);
            if (ImGui::BeginCombo("##ffConvergence", preview)) {
                for (int i = 0; i < (int) std::size(FF_CONVERGENCE); i++) {
                    std::snprintf(preview, sizeof(preview), "%s (%g kcal/mol/A)", FF_CONVERGENCE[i].name,
                                  FF_CONVERGENCE[i].maxForce);
                    if (ImGui::Selectable(preview, i == level))
                        options.minimiser.maxForce = FF_CONVERGENCE[i].maxForce / FORCE_UNIT;
                }
                ImGui::EndCombo();
            }

            Widgets::PropertyRow("Relax on drag", "Relax the other atoms while one is dragged in the viewport "
                                 "(Alt/Option + drag), and the whole molecule when it is let go");
            ImGui::Checkbox("##ffDrag", &options.relaxWhileDragging);

            if (const ForceField::Minimiser *minimiser = ff.GetMinimiser()) {
                Widgets::PropertyRow("E(UFF)", "The force field energy: only differences between geometries of "
                                     "the same molecule mean anything");
                ImGui::PushFont(Theme::MonoFont(), 0.0f);
                ImGui::Text("%.4f kcal/mol", minimiser->Energy() * ForceField::KCAL_PER_MOL_PER_HARTREE);
                ImGui::PopFont();
                Widgets::PropertyRow("Max force");
                ImGui::PushFont(Theme::MonoFont(), 0.0f);
                ImGui::Text("%.2e kcal/mol/A", minimiser->MaxForce() * FORCE_UNIT);
                ImGui::PopFont();
                Widgets::PropertyRow("Status");
                const ForceField::MinimiseStatus status = minimiser->GetStatus();
                const bool active = ff.IsRelaxing() || ff.DraggedAtom();
                const ImVec4 colour = status == ForceField::MinimiseStatus::Converged
                                          ? Theme::Colour::Success
                                          : active
                                                ? Theme::Colour::Accent
                                                : Theme::Colour::Warning;
                const char *text = status == ForceField::MinimiseStatus::Running && !active
                                       ? "Stopped"
                                       : ForceField::MinimiseStatusName(status);
                ImGui::TextColored(colour, "%s (%d iterations)", ff.DraggedAtom() ? "Dragging" : text,
                                   minimiser->Iterations());
            }
            Widgets::EndProperties();
        }

        if (const ForceField::UFF *uff = ff.GetUFF(); uff && ImGui::TreeNode("Energy terms")) {
            const ForceField::UFFEnergy e = ff.EnergyComponents();
            const ForceField::UFF::TermCounts counts = uff->GetTermCounts();
            if (ImGui::BeginTable("##ffTerms", 3, ImGuiTableFlags_RowBg | ImGuiTableFlags_BordersInnerH |
                                                  ImGuiTableFlags_SizingStretchProp)) {
                ImGui::TableSetupColumn("Term");
                ImGui::TableSetupColumn("Count");
                ImGui::TableSetupColumn("kcal/mol");
                ImGui::TableHeadersRow();
                const std::tuple<const char *, size_t, double> rows[] = {
                    {"Bond stretch", counts.bonds, e.bond}, {"Angle bend", counts.angles, e.angle},
                    {"Torsion", counts.torsions, e.torsion}, {"Inversion", counts.inversions, e.inversion},
                    {"van der Waals", counts.vdw, e.vdw},
                };
                ImGui::PushFont(Theme::MonoFont(), 0.0f);
                for (const auto &[name, count, energy]: rows) {
                    ImGui::TableNextRow();
                    ImGui::TableNextColumn();
                    ImGui::TextUnformatted(name);
                    ImGui::TableNextColumn();
                    ImGui::Text("%zu", count);
                    ImGui::TableNextColumn();
                    ImGui::Text("%10.4f", energy * ForceField::KCAL_PER_MOL_PER_HARTREE);
                }
                ImGui::PopFont();
                ImGui::EndTable();
            }
            ImGui::TreePop();
        }

        if (!ff.GetError().empty()) {
            Widgets::ColouredWrappedText(Theme::Colour::Error, ff.GetError().c_str());
            ImGui::SameLine();
            if (ImGui::SmallButton("Dismiss##ff"))
                ff.ClearError();
        }
        Widgets::ColouredWrappedText(Theme::Colour::Muted,
                                     "Alt/Option + drag an atom in the viewport to move it; with Relax on drag the "
                                     "other atoms follow it.");
    }

    void MoleculePanel::Draw(ViewerContext &ctx) {
        if (!ctx.showMolecule)
            return;
        SetNextPanelClass();
        if (!ImGui::Begin(PanelName::MOLECULE, &ctx.showMolecule)) {
            ImGui::End();
            return;
        }

        CalculationSession &session = ctx.session;
        const Molecule *molecule = session.GetMolecule();

        // -- Choosing a molecule --
        ImGui::BeginDisabled(session.IsRunning());
        const float openWidth = ImGui::CalcTextSize("Open...").x + ImGui::GetStyle().FramePadding.x * 2.0f;
        ImGui::SetNextItemWidth(-(openWidth + ImGui::GetStyle().ItemSpacing.x));
        const std::string preview = molecule ? session.GetMoleculeName() : "Choose a molecule";
        if (ImGui::BeginCombo("##molecule", preview.c_str(), ImGuiComboFlags_HeightLarge)) {
            ImGui::SeparatorText("Examples");
            for (const ExampleMolecule &example: ExampleMolecules())
                if (ImGui::Selectable(example.name, molecule && session.GetMoleculeName() == example.name))
                    ctx.SetMolecule(std::make_shared<const Molecule>(example.make()), example.name);

            const std::vector<std::string> assetFiles = AssetMoleculeFiles();
            if (!assetFiles.empty()) {
                ImGui::SeparatorText("Assets/Molecules");
                for (const std::string &file: assetFiles) {
                    const std::string name = boost::filesystem::path(file).stem().string();
                    if (ImGui::Selectable((name + "##asset" + file).c_str()))
                        ctx.LoadFile(file, mError);
                }
            }

            if (!ctx.recentFiles.empty()) {
                ImGui::SeparatorText("Recent files");
                const std::vector<std::string> recent = ctx.recentFiles;
                for (const std::string &file: recent) {
                    if (ImGui::Selectable((boost::filesystem::path(file).filename().string() + "##" + file).c_str()))
                        ctx.LoadFile(file, mError);
                    Widgets::ItemTooltip(file.c_str());
                }
            }
            ImGui::EndCombo();
        }
        ImGui::SameLine();
        if (ImGui::Button("Open..."))
            ctx.OpenFile(mError);
        Widgets::ItemTooltip("Open a molecule file: XYZ, MDL Molfile and SD, PDB, MOL2, CML, SMILES, Z-matrix, the "
                             "inputs of Gaussian, ORCA, Q-Chem and NWChem, Gaussian and ORCA outputs, or Turbomole "
                             "coord");
        //A file of several molecules (an SD file, an XYZ trajectory, PDB models)
        if (ctx.fileRecords.size() > 1) {
            const Chem::Structure &shown = ctx.fileRecords[std::min(ctx.fileRecord, ctx.fileRecords.size() - 1)];
            const std::string label = std::to_string(ctx.fileRecord + 1) + " of " +
                                      std::to_string(ctx.fileRecords.size()) + ": " + shown.Title();
            ImGui::SetNextItemWidth(-FLT_MIN);
            if (ImGui::BeginCombo("##record", label.c_str(), ImGuiComboFlags_HeightLarge)) {
                for (size_t i = 0; i < ctx.fileRecords.size(); i++) {
                    const Chem::Structure &r = ctx.fileRecords[i];
                    const std::string item = std::to_string(i + 1) + ": " + r.Title() + " (" + r.Formula() + ")##" +
                                             std::to_string(i);
                    if (ImGui::Selectable(item.c_str(), i == ctx.fileRecord))
                        ctx.ShowRecord(i);
                }
                ImGui::EndCombo();
            }
            Widgets::ItemTooltip("The molecules of the file opened");
        }
        ImGui::EndDisabled();
        if (session.IsRunning())
            Widgets::ItemTooltip("The molecule cannot be changed while a calculation is running");

        if (!mError.empty()) {
            Widgets::ColouredWrappedText(Theme::Colour::Error, mError.c_str());
            ImGui::SameLine();
            if (ImGui::SmallButton("Dismiss"))
                mError.clear();
        }

        molecule = session.GetMolecule();
        if (!molecule) {
            ImGui::Spacing();
            Widgets::ColouredWrappedText(Theme::Colour::Muted,
                                         "Choose an example molecule, open a molecule file or draw one in the "
                                         "Builder panel.");
            ImGui::End();
            return;
        }

        // -- Summary --
        ImGui::Spacing();
        if (Widgets::BeginProperties("##moleculeInfo")) {
            Widgets::PropertyRow("Formula");
            ImGui::TextUnformatted(Elements::Formula(*molecule).c_str());
            Widgets::PropertyRow("Atoms");
            ImGui::Text("%zu", molecule->GetNoAtoms());
            Widgets::PropertyRow("Electrons");
            ImGui::Text("%zu%s", molecule->GetNoElectrons(), molecule->GetNoElectrons() % 2 ? " (odd)" : "");
            Widgets::PropertyRow("Molar mass");
            ImGui::Text("%.3f g/mol", Elements::MolecularWeight(*molecule));
            Widgets::PropertyRow("Nuclear repulsion", "V_nn, the repulsion energy of the nuclei");
            Widgets::EnergyText("vnn", molecule->CalculateVnn(), "%.8f Eh");

            const std::string &basis = session.Settings().basis;
            const CalculationSession::BasisSize &size = session.GetBasisSize(basis);
            Widgets::PropertyRow("Basis functions", "In the orbital basis set chosen in the Calculation panel");
            if (size.error.empty())
                ImGui::Text("%zu (%s, %zu shells)", size.functions, basis.c_str(), size.shells);
            else
                ImGui::TextColored(Theme::Colour::Warning, "%s: not available", basis.c_str());
            Widgets::EndProperties();
        }

        // -- Geometry --
        if (ImGui::CollapsingHeader("Geometry")) {
            ImGui::TextUnformatted("Units");
            ImGui::SameLine();
            if (ImGui::RadioButton("Angstrom", mGeometryInAngstrom))
                mGeometryInAngstrom = true;
            ImGui::SameLine();
            if (ImGui::RadioButton("Bohr", !mGeometryInAngstrom))
                mGeometryInAngstrom = false;

            const double scale = mGeometryInAngstrom ? 1.0 / ANGSTROM_2_BOHR : 1.0;
            const float height = ImGui::GetTextLineHeightWithSpacing() *
                                 (float) std::min<size_t>(molecule->GetNoAtoms() + 1, 12) + 8.0f;
            const std::vector<std::string> *types = ctx.forceField.AtomTypes(session);
            if (ImGui::BeginTable("##geometry", types ? 6 : 5, ImGuiTableFlags_RowBg |
                                                              ImGuiTableFlags_BordersInnerH |
                                                              ImGuiTableFlags_ScrollY |
                                                              ImGuiTableFlags_SizingStretchProp, {0.0f, height})) {
                ImGui::TableSetupScrollFreeze(0, 1);
                ImGui::TableSetupColumn("#", ImGuiTableColumnFlags_WidthFixed);
                ImGui::TableSetupColumn("Atom", ImGuiTableColumnFlags_WidthFixed);
                ImGui::TableSetupColumn("x");
                ImGui::TableSetupColumn("y");
                ImGui::TableSetupColumn("z");
                if (types)
                    ImGui::TableSetupColumn("UFF", ImGuiTableColumnFlags_WidthFixed);
                ImGui::TableHeadersRow();
                ImGui::PushFont(Theme::MonoFont(), 0.0f);
                for (size_t i = 0; i < molecule->GetNoAtoms(); i++) {
                    const Atom &atom = molecule->GetAtom(i);
                    ImGui::TableNextRow();
                    ImGui::TableNextColumn();
                    ImGui::Text("%zu", i + 1);
                    ImGui::TableNextColumn();
                    ImGui::TextUnformatted(atom.GetAtomSymbol().c_str());
                    if (ImGui::IsItemHovered())
                        ImGui::SetTooltip("%s", Elements::Get(atom.GetAtomSymbol()).name.c_str());
                    for (int d = 0; d < 3; d++) {
                        ImGui::TableNextColumn();
                        ImGui::Text("%10.5f", atom.GetPos()[d] * scale);
                    }
                    if (types && i < types->size()) {
                        ImGui::TableNextColumn();
                        ImGui::TextUnformatted((*types)[i].c_str());
                        if (ImGui::IsItemHovered())
                            ImGui::SetTooltip("UFF atom type: element, then 1 linear, 2 trigonal, R resonant "
                                              "(aromatic or conjugated), 3 tetrahedral, 4 square planar or 6 "
                                              "octahedral, and the oxidation state");
                    }
                }
                ImGui::PopFont();
                ImGui::EndTable();
            }
        }

        // -- Force field --
        if (ImGui::CollapsingHeader("Force field (UFF)", ImGuiTreeNodeFlags_DefaultOpen))
            DrawForceField(ctx);

        // -- Display --
        if (ImGui::CollapsingHeader("Display", ImGuiTreeNodeFlags_DefaultOpen)) {
            SceneStyle &style = ctx.renderer.Style();
            if (Widgets::BeginProperties("##display")) {
                Widgets::PropertyRow("Show molecule");
                ImGui::Checkbox("##showMolecule", &style.showMolecule);

                Widgets::PropertyRow("Style");
                int moleculeStyle = (int) style.moleculeStyle;
                if (ImGui::Combo("##style", &moleculeStyle, "Space filling\0Ball and stick\0")) {
                    style.moleculeStyle = (MoleculeStyle) moleculeStyle;
                    ctx.renderer.OnMoleculeStyleChanged();
                }

                Widgets::PropertyRow("Opacity");
                ImGui::SliderFloat("##opacity", &style.moleculeOpacity, 0.0f, 1.0f, "%.2f");

                Widgets::PropertyRow("Atom labels");
                ImGui::Checkbox("##labels", &style.showAtomLabels);

                Widgets::PropertyRow("Background");
                ImGui::ColorEdit3("##background", &style.background.x, ImGuiColorEditFlags_NoInputs);
                Widgets::EndProperties();
            }
        }

        ImGui::End();
    }
}
