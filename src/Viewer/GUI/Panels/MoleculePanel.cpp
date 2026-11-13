#include "Panels.h"
//
#include <boost/filesystem.hpp>
#include <ImGui/imgui.h>
//
#include "Viewer/GUI/Theme.h"
#include "Viewer/GUI/Widgets.h"
#include "Viewer/Scene/Elements.h"
#include "Viewer/Scene/SceneRenderer.h"

namespace SCESS::Viewer {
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
        const float openWidth = ImGui::CalcTextSize("Open XYZ...").x + ImGui::GetStyle().FramePadding.x * 2.0f;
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
                    if (ImGui::Selectable((name + "##asset").c_str()))
                        ctx.LoadXYZ(file, mError);
                }
            }

            if (!ctx.recentFiles.empty()) {
                ImGui::SeparatorText("Recent files");
                const std::vector<std::string> recent = ctx.recentFiles;
                for (const std::string &file: recent) {
                    if (ImGui::Selectable((boost::filesystem::path(file).filename().string() + "##" + file).c_str()))
                        ctx.LoadXYZ(file, mError);
                    Widgets::ItemTooltip(file.c_str());
                }
            }
            ImGui::EndCombo();
        }
        ImGui::SameLine();
        if (ImGui::Button("Open XYZ..."))
            ctx.OpenXYZ(mError);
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
                                         "Choose an example molecule or open an XYZ file (coordinates in angstrom).");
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
            if (ImGui::BeginTable("##geometry", 5, ImGuiTableFlags_RowBg | ImGuiTableFlags_BordersInnerH |
                                                   ImGuiTableFlags_ScrollY | ImGuiTableFlags_SizingStretchProp,
                                  {0.0f, height})) {
                ImGui::TableSetupScrollFreeze(0, 1);
                ImGui::TableSetupColumn("#", ImGuiTableColumnFlags_WidthFixed);
                ImGui::TableSetupColumn("Atom", ImGuiTableColumnFlags_WidthFixed);
                ImGui::TableSetupColumn("x");
                ImGui::TableSetupColumn("y");
                ImGui::TableSetupColumn("z");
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
                }
                ImGui::PopFont();
                ImGui::EndTable();
            }
        }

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
