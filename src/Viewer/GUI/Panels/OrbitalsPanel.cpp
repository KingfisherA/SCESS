#include "Panels.h"
//
#include <algorithm>
#include <cmath>
#include <ImGui/imgui.h>
//
#include "Viewer/GUI/ImSpinner.h"
#include "Viewer/GUI/Theme.h"
#include "Viewer/GUI/Widgets.h"
#include "Viewer/Scene/OrbitalSurface.h"
#include "Viewer/Scene/SceneRenderer.h"

namespace SCESS::Viewer {
    void OrbitalsPanel::DrawSurfaceSettings(ViewerContext &ctx) {
        OrbitalSurface &surface = ctx.surface;
        IsosurfaceSettings &settings = surface.Settings();
        SceneStyle &style = ctx.renderer.Style();

        if (!Widgets::BeginProperties("##isosurface"))
            return;
        bool regenerate = false;

        //Dirac-Hartree-Fock spinors are complex four component functions: choose what is plotted
        const CalculationRecord *record = ctx.SelectedRecord();
        if (record && record->orbitals && record->orbitals->spinors) {
            Widgets::PropertyRow("Plot", "|psi| is the same for either spinor of a Kramers pair (and any mixture "
                                 "of them). The real and imaginary parts of a component depend on the arbitrary "
                                 "phase of the spinor.");
            ImGui::SetNextItemWidth(-FLT_MIN);
            if (ImGui::BeginCombo("##spinorComponent", HF::SpinorComponentName(settings.spinorComponent))) {
                for (int c = 0; c < HF::SPINOR_COMPONENT_COUNT; c++) {
                    const auto component = (HF::SpinorComponent) c;
                    if (ImGui::Selectable(HF::SpinorComponentName(component),
                                          component == settings.spinorComponent)) {
                        regenerate |= component != settings.spinorComponent;
                        settings.spinorComponent = component;
                    }
                }
                ImGui::EndCombo();
            }
        }

        Widgets::PropertyRow("Isovalue", "The surfaces are drawn where psi = +isovalue and -isovalue (for a "
                             "magnitude |psi|, where it equals the isovalue)");
        ImGui::SliderFloat("##isovalue", &settings.isovalue, 0.001f, 0.5f, "%.3f", ImGuiSliderFlags_Logarithmic);
        regenerate |= ImGui::IsItemDeactivatedAfterEdit();

        Widgets::PropertyRow("Resolution", "Grid points along each side of the sampling box; the time taken grows "
                             "with the cube of this");
        ImGui::SliderInt("##resolution", &settings.resolution, IsosurfaceSettings::MIN_RESOLUTION,
                         IsosurfaceSettings::MAX_RESOLUTION, "%d", ImGuiSliderFlags_AlwaysClamp);
        regenerate |= ImGui::IsItemDeactivatedAfterEdit();

        Widgets::PropertyRow("Box", "The region the orbital is sampled in, centred on the molecule");
        if (ImGui::Checkbox("Fit to molecule", &settings.autoBox))
            regenerate = true;
        if (!settings.autoBox) {
            ImGui::SameLine();
            ImGui::SetNextItemWidth(-FLT_MIN);
            ImGui::DragFloat("##box", &settings.boxHalfWidth, 0.1f, 1.0f, 60.0f, "+/- %.1f bohr",
                             ImGuiSliderFlags_AlwaysClamp);
            regenerate |= ImGui::IsItemDeactivatedAfterEdit();
        } else if (surface.GetState() != OrbitalSurface::State::Empty) {
            ImGui::SameLine();
            ImGui::TextDisabled("+/- %.1f bohr", surface.GetBoxHalfWidth());
        }

        Widgets::PropertyRow("Show surface");
        ImGui::Checkbox("##showSurface", &style.showIsosurface);
        ImGui::SameLine();
        ImGui::Checkbox("Wireframe", &style.wireframe);

        Widgets::PropertyRow("Opacity");
        ImGui::SliderFloat("##isoOpacity", &style.isosurfaceOpacity, 0.05f, 1.0f, "%.2f");

        Widgets::PropertyRow("Colours", "Of the positive and negative lobes");
        ImGui::ColorEdit3("+##positive", &style.positiveLobe.x, ImGuiColorEditFlags_NoInputs);
        ImGui::SameLine();
        ImGui::ColorEdit3("-##negative", &style.negativeLobe.x, ImGuiColorEditFlags_NoInputs);

        Widgets::EndProperties();

        if (regenerate)
            surface.Regenerate();
    }

    void OrbitalsPanel::Draw(ViewerContext &ctx) {
        if (!ctx.showOrbitals)
            return;
        SetNextPanelClass();
        if (!ImGui::Begin(PanelName::ORBITALS, &ctx.showOrbitals)) {
            ImGui::End();
            return;
        }

        const CalculationRecord *record = ctx.SelectedRecord();
        OrbitalSurface &surface = ctx.surface;

        if (!record || !record->orbitals) {
            Widgets::ColouredWrappedText(Theme::Colour::Muted,
                                         record
                                             ? "This calculation has no orbitals to show (the F12 methods build "
                                             "their own reference). Select an SCF, MP2, CC or CI result."
                                             : "Run a calculation, or select a result, to see its molecular "
                                             "orbitals.");
            if (surface.GetState() != OrbitalSurface::State::Empty) {
                ImGui::Spacing();
                if (ImGui::Button("Remove isosurface"))
                    surface.Clear(ctx.renderer);
            }
            ImGui::End();
            return;
        }

        ImGui::TextDisabled("#%u %s / %s on %s", record->id, record->Name().c_str(), record->basis.c_str(),
                            record->moleculeName.c_str());

        // -- Orbital set: the reference's, or the natural orbitals of a density --
        mOrbitalSet = std::clamp(mOrbitalSet, 0, (int) record->densities.size());
        if (!record->densities.empty()) {
            auto SetName = [&](int k) {
                return k == 0
                           ? std::string("Reference orbitals")
                           : "Natural orbitals: " + record->densities[k - 1].key + " (" +
                             record->densities[k - 1].label + ")";
            };
            ImGui::SetNextItemWidth(-1.0f);
            if (ImGui::BeginCombo("##orbitalSet", SetName(mOrbitalSet).c_str())) {
                for (int k = 0; k <= (int) record->densities.size(); k++)
                    if (ImGui::Selectable(SetName(k).c_str(), k == mOrbitalSet)) {
                        mOrbitalSet = k;
                        mSpinTab = 0;
                    }
                ImGui::EndCombo();
            }
        }
        const std::shared_ptr<const OrbitalSet> orbitalSet = mOrbitalSet == 0
                                                                 ? record->orbitals
                                                                 : record->densities[mOrbitalSet - 1].natural;
        const OrbitalSet &orbitals = *orbitalSet;

        const bool geometryShown = record->geometry == ctx.session.GetMoleculePtr();
        if (!geometryShown) {
            Widgets::ColouredWrappedText(Theme::Colour::Warning,
                                         "These orbitals belong to a different molecule from the one shown.");
            ImGui::BeginDisabled(ctx.session.IsRunning());
            if (ImGui::Button("Show their molecule"))
                ctx.SetMolecule(record->geometry, record->moleculeName);
            ImGui::EndDisabled();
            ImGui::End();
            return;
        }

        // -- Spin --
        mSpinTab = std::clamp(mSpinTab, 0, (int) orbitals.spins.size() - 1);
        if (orbitals.spins.size() > 1 && ImGui::BeginTabBar("##spins")) {
            for (int s = 0; s < (int) orbitals.spins.size(); s++) {
                const std::string label = orbitals.spins[s].label + (s == 0 ? " (spin up)" : " (spin down)");
                if (ImGui::BeginTabItem(label.c_str())) {
                    mSpinTab = s;
                    ImGui::EndTabItem();
                }
            }
            ImGui::EndTabBar();
        }
        const OrbitalSpin &spin = orbitals.spins[mSpinTab];
        //DHF lists the positive energy spinors
        const char *noun = orbitals.spinors ? "Spinor" : "MO";
        const int nOrbitals = (int) spin.energies.size();
        const int homo = (int) spin.Homo(), lumo = (int) spin.Lumo();

        const bool showingThis = !surface.IsDensity() && surface.GetOrbitals().get() == &orbitals &&
                                 surface.GetSpin() == mSpinTab;
        const int current = showingThis ? surface.GetOrbital() : -1;
        auto ShowOrbital = [&](int orbital) {
            if (orbital < 0 || orbital >= nOrbitals)
                return;
            surface.Show(orbitalSet, mSpinTab, orbital, ctx.renderer.MoleculeCentre(),
                         ctx.renderer.MoleculeRadius());
            ctx.renderer.Style().showIsosurface = true;
            mScrollToSelection = true;
        };

        // -- Navigation --
        ImGui::BeginDisabled(homo < 0);
        if (ImGui::Button("HOMO"))
            ShowOrbital(homo);
        ImGui::EndDisabled();
        ImGui::SameLine();
        ImGui::BeginDisabled(lumo < 0);
        if (ImGui::Button("LUMO"))
            ShowOrbital(lumo);
        ImGui::EndDisabled();
        ImGui::SameLine();
        ImGui::BeginDisabled(current <= 0);
        if (ImGui::ArrowButton("##previous", ImGuiDir_Up))
            ShowOrbital(current - 1);
        ImGui::EndDisabled();
        Widgets::ItemTooltip("Previous orbital (Up arrow)");
        ImGui::SameLine();
        ImGui::BeginDisabled(current < 0 || current + 1 >= nOrbitals);
        if (ImGui::ArrowButton("##next", ImGuiDir_Down))
            ShowOrbital(current + 1);
        ImGui::EndDisabled();
        Widgets::ItemTooltip("Next orbital (Down arrow)");
        ImGui::SameLine();
        ImGui::BeginDisabled(surface.GetState() == OrbitalSurface::State::Empty);
        if (ImGui::Button("Clear"))
            surface.Clear(ctx.renderer);
        ImGui::EndDisabled();

        if (current >= 0 && ImGui::IsWindowFocused(ImGuiFocusedFlags_RootAndChildWindows) &&
            !ImGui::GetIO().WantTextInput) {
            if (ImGui::IsKeyPressed(ImGuiKey_UpArrow))
                ShowOrbital(current - 1);
            if (ImGui::IsKeyPressed(ImGuiKey_DownArrow))
                ShowOrbital(current + 1);
        }

        // -- Densities: total, difference from the ground state, and spin --
        if (!record->densities.empty()) {
            mDensity = std::clamp(mDensity, 0, (int) record->densities.size() - 1);
            const DensityRecord &density = record->densities[mDensity];
            ImGui::SetNextItemWidth(ImGui::GetContentRegionAvail().x * 0.4f);
            if (ImGui::BeginCombo("##density", density.key.c_str())) {
                for (int k = 0; k < (int) record->densities.size(); k++)
                    if (ImGui::Selectable(record->densities[k].key.c_str(), k == mDensity))
                        mDensity = k;
                ImGui::EndCombo();
            }
            Widgets::ItemTooltip(density.label.c_str());
            auto ShowDensity = [&](Eigen::MatrixXd P, const std::string &label) {
                surface.ShowDensity(record->orbitals, std::make_shared<const Eigen::MatrixXd>(std::move(P)), label,
                                    ctx.renderer.MoleculeCentre(), ctx.renderer.MoleculeRadius());
                ctx.renderer.Style().showIsosurface = true;
            };
            ImGui::SameLine();
            if (ImGui::Button("Density"))
                ShowDensity(density.total, density.key + " density");
            const DensityRecord &ground = record->densities.front();
            const bool canDiffer = mDensity > 0 && ground.key == "S0" &&
                                   ground.total.rows() == density.total.rows();
            ImGui::SameLine();
            ImGui::BeginDisabled(!canDiffer);
            if (ImGui::Button("Difference"))
                ShowDensity(density.total - ground.total, density.key + " - S0 density");
            ImGui::EndDisabled();
            Widgets::ItemTooltip("This state's density minus the ground state's (blue: gained, red: lost)");
            ImGui::SameLine();
            ImGui::BeginDisabled(!density.spin);
            if (ImGui::Button("Spin"))
                ShowDensity(*density.spin, density.key + " spin density");
            ImGui::EndDisabled();
        }

        // -- Status --
        switch (surface.GetState()) {
            case OrbitalSurface::State::Generating:
                ImSpinner::SpinnerTwinBall("##spinner", ImGui::GetFontSize() * 0.4f, ImGui::GetFontSize() * 0.4f,
                                           2.0f, 4.0f, ImColor(Theme::Colour::Accent), ImSpinner::white, 3.0f, 1);
                ImGui::SameLine();
                ImGui::Text("Generating %s %d...", noun, surface.GetOrbital() + 1);
                ImGui::SameLine();
                if (ImGui::SmallButton("Cancel"))
                    surface.Cancel();
                break;
            case OrbitalSurface::State::NoSurface:
                ImGui::TextColored(Theme::Colour::Warning, "%s %d does not reach the isovalue inside the box",
                                   noun, surface.GetOrbital() + 1);
                break;
            case OrbitalSurface::State::Ready:
                if (surface.IsDensity())
                    ImGui::TextColored(Theme::Colour::Success, "Showing the %s (%zu triangles)",
                                       surface.DensityLabel().c_str(), surface.GetTriangleCount());
                else if (showingThis)
                    ImGui::TextColored(Theme::Colour::Success, "Showing %s %d (%zu triangles)", noun, current + 1,
                                       surface.GetTriangleCount());
                else
                    ImGui::TextDisabled("Showing an orbital of another result");
                break;
            default:
                ImGui::TextDisabled("Select an orbital to draw its isosurface");
                break;
        }

        // -- Orbital list --
        const float settingsHeight = ImGui::GetFrameHeightWithSpacing() * 8.5f;
        const float listHeight = std::max(ImGui::GetContentRegionAvail().y - settingsHeight,
                                          ImGui::GetFrameHeightWithSpacing() * 5.0f);
        if (ImGui::BeginTable("##orbitals", 4, ImGuiTableFlags_RowBg | ImGuiTableFlags_ScrollY |
                                               ImGuiTableFlags_BordersInnerV | ImGuiTableFlags_SizingStretchProp,
                              {0.0f, listHeight})) {
            ImGui::TableSetupScrollFreeze(0, 1);
            ImGui::TableSetupColumn(noun, ImGuiTableColumnFlags_WidthFixed);
            ImGui::TableSetupColumn(spin.natural ? "Natural orbital" : "Energy / Eh");
            ImGui::TableSetupColumn("Occ.", ImGuiTableColumnFlags_WidthFixed);
            ImGui::TableSetupColumn("", ImGuiTableColumnFlags_WidthFixed);
            ImGui::TableHeadersRow();

            ImGuiListClipper clipper;
            clipper.Begin(nOrbitals);
            if (mScrollToSelection && current >= 0)
                clipper.IncludeItemByIndex(current);
            while (clipper.Step())
                for (int i = clipper.DisplayStart; i < clipper.DisplayEnd; i++) {
                    ImGui::TableNextRow();
                    ImGui::TableNextColumn();
                    char label[16];
                    std::snprintf(label, sizeof(label), "%d", i + 1);
                    if (ImGui::Selectable(label, i == current, ImGuiSelectableFlags_SpanAllColumns))
                        ShowOrbital(i);
                    if (i == current && mScrollToSelection) {
                        ImGui::SetScrollHereY();
                        mScrollToSelection = false;
                    }
                    ImGui::TableNextColumn();
                    ImGui::PushFont(Theme::MonoFont(), 0.0f);
                    if (spin.natural)
                        ImGui::TextDisabled("%12s", "-");
                    else
                        ImGui::Text("%12.6f", spin.energies[i]);
                    ImGui::PopFont();
                    ImGui::TableNextColumn();
                    const double n = spin.occupation[i];
                    if (std::abs(n - std::round(n)) < 1e-6)
                        ImGui::Text("%d", (int) std::round(n));
                    else
                        ImGui::Text("%.4f", n);
                    ImGui::TableNextColumn();
                    if (i == homo)
                        ImGui::TextColored(Theme::Colour::Warning, "HOMO");
                    else if (i == lumo)
                        ImGui::TextColored(Theme::Colour::Accent, "LUMO");
                }
            ImGui::EndTable();
        }
        if (homo >= 0 && lumo >= 0 && !spin.natural) {
            const double gap = spin.energies[lumo] - spin.energies[homo];
            ImGui::TextDisabled("HOMO-LUMO gap: %.4f Eh (%.2f eV)", gap, gap * 27.211386246);
        }

        ImGui::SeparatorText("Isosurface");
        DrawSurfaceSettings(ctx);

        ImGui::End();
    }
}
