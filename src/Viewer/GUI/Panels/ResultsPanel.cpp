#include "Panels.h"
//
#include <algorithm>
#include <ctime>
#include <sstream>
#include <ImGui/imgui.h>
//
#include "Quantum/IO/MoleculeIO.h"
#include "Viewer/GUI/Theme.h"
#include "Viewer/Session/MoleculeEditor.h"
#include "Viewer/GUI/Widgets.h"

namespace SCESS::Viewer {
    namespace {
        enum Column : int {
            COLUMN_ID = 0,
            COLUMN_MOLECULE,
            COLUMN_METHOD,
            COLUMN_BASIS,
            COLUMN_TOTAL,
            COLUMN_DIFFERENCE,
            COLUMN_TIME,
            COLUMN_STATUS,
            COLUMN_COUNT
        };

        ImVec4 StatusColour(RecordStatus status) {
            switch (status) {
                default:
                case RecordStatus::Succeeded: return Theme::Colour::Success;
                case RecordStatus::NotConverged: return Theme::Colour::Warning;
                case RecordStatus::Failed: return Theme::Colour::Error;
                case RecordStatus::Cancelled: return Theme::Colour::Muted;
            }
        }

        std::string Describe(const CalculationRecord &r) {
            std::ostringstream ss;
            ss.precision(12);
            ss << r.Name() << " / " << r.basis;
            if (!r.cabs.empty())
                ss << " (CABS " << r.cabs << ")";
            ss << " on " << r.moleculeName << " (" << r.formula << ")\n";
            for (const EnergyComponent &c: r.components)
                ss << c.label << " = " << c.value << " Eh" << (c.partOfTotal ? "" : " (not in total)") << '\n';
            if (r.total)
                ss << "E(Total) = " << *r.total << " Eh\n";
            if (r.states)
                Excited::Print(*r.states, ss);
            ss << "Status: " << RecordStatusName(r.status);
            if (!r.message.empty())
                ss << " (" << r.message << ")";
            ss << '\n';
            if (r.optimisation && r.geometry) {
                ss << "Geometry optimisation (GDIIS, " << (r.optimisation->analyticGradient ? "analytic" :
                    "finite-difference") << " gradients, " << Optimise::ConvergenceName(r.optimisation->convergence)
                        << " convergence): " << (r.optimisation->converged ? "converged" : "not converged")
                        << " after " << r.optimisation->steps.size() << " geometries\n";
                Optimise::WriteXYZ(ss, *r.geometry, r.optimisation->converged
                                                        ? "Optimised geometry (angstrom)"
                                                        : "Last geometry (angstrom)");
            }
            return ss.str();
        }

        std::string TimeOfDay(std::chrono::system_clock::time_point t) {
            const std::time_t time = std::chrono::system_clock::to_time_t(t);
            std::tm local{};
#ifdef _WIN32
            localtime_s(&local, &time);
#else
            localtime_r(&time, &local);
#endif
            char text[16];
            std::strftime(text, sizeof(text), "%H:%M:%S", &local);
            return text;
        }
    }

    void ResultsPanel::Draw(ViewerContext &ctx) {
        if (!ctx.showResults)
            return;
        SetNextPanelClass();
        if (!ImGui::Begin(PanelName::RESULTS, &ctx.showResults)) {
            ImGui::End();
            return;
        }

        CalculationSession &session = ctx.session;
        if (const auto added = session.TakeNewRecord())
            ctx.selectedRecord = *added;
        if (ctx.baselineRecord && !session.FindRecord(*ctx.baselineRecord))
            ctx.baselineRecord.reset();

        // -- Toolbar --
        int unitCount = 0;
        const Widgets::EnergyUnit *units = Widgets::EnergyUnits(unitCount);
        ctx.energyUnit = std::clamp(ctx.energyUnit, 0, unitCount - 1);
        ImGui::AlignTextToFramePadding();
        ImGui::TextUnformatted("Differences in");
        ImGui::SameLine();
        ImGui::SetNextItemWidth(ImGui::GetFontSize() * 7.0f);
        if (ImGui::BeginCombo("##unit", units[ctx.energyUnit].name)) {
            for (int u = 0; u < unitCount; u++)
                if (ImGui::Selectable(units[u].name, u == ctx.energyUnit))
                    ctx.energyUnit = u;
            ImGui::EndCombo();
        }
        ImGui::SameLine();
        ImGui::TextDisabled("relative to");
        ImGui::SameLine();
        const CalculationRecord *baseline = ctx.baselineRecord ? session.FindRecord(*ctx.baselineRecord) : nullptr;
        if (baseline)
            ImGui::Text("#%u %s", baseline->id, baseline->Name().c_str());
        else
            ImGui::TextDisabled("(right click a row to choose)");

        const float buttonsWidth = ImGui::CalcTextSize("Export CSV...").x + ImGui::CalcTextSize("Clear").x +
                                   ImGui::GetStyle().FramePadding.x * 4.0f + ImGui::GetStyle().ItemSpacing.x;
        ImGui::SameLine(std::max(ImGui::GetCursorPosX(), ImGui::GetWindowContentRegionMax().x - buttonsWidth));
        ImGui::BeginDisabled(session.History().empty());
        if (ImGui::Button("Export CSV...")) {
            if (const auto path = Widgets::SaveFileDialog("csv", "csv")) {
                std::string error;
                mExportFailed = !session.ExportCSV(*path, error);
                mExportMessage = mExportFailed ? error : "Saved " + *path;
            }
        }
        ImGui::SameLine();
        if (ImGui::Button("Clear"))
            ImGui::OpenPopup("Clear results?");
        ImGui::EndDisabled();
        if (ImGui::BeginPopup("Clear results?")) {
            ImGui::TextUnformatted("Remove every result from the history?");
            if (Widgets::ColouredButton("Remove all", Theme::Colour::Stop, {0, 0})) {
                session.ClearHistory();
                ctx.selectedRecord.reset();
                ctx.baselineRecord.reset();
                ImGui::CloseCurrentPopup();
            }
            ImGui::SameLine();
            if (ImGui::Button("Cancel"))
                ImGui::CloseCurrentPopup();
            ImGui::EndPopup();
        }
        if (!mExportMessage.empty()) {
            ImGui::TextColored(mExportFailed ? Theme::Colour::Error : Theme::Colour::Muted, "%s",
                               mExportMessage.c_str());
            ImGui::SameLine();
            if (ImGui::SmallButton("x##dismiss"))
                mExportMessage.clear();
        }

        if (session.History().empty()) {
            ImGui::Spacing();
            Widgets::ColouredWrappedText(Theme::Colour::Muted,
                                         "Results appear here when a calculation finishes. Every calculation is kept "
                                         "so methods and basis sets can be compared.");
            ImGui::End();
            return;
        }

        // -- History and details, split by a draggable child height --
        const CalculationRecord *selected = ctx.SelectedRecord();
        const float available = ImGui::GetContentRegionAvail().y;
        static float sTableHeight = 0.0f;
        if (sTableHeight <= 0.0f || sTableHeight > available - 40.0f)
            sTableHeight = selected ? available * 0.5f : available;
        if (ImGui::BeginChild("##history", {0.0f, selected ? sTableHeight : 0.0f},
                              selected ? ImGuiChildFlags_ResizeY : ImGuiChildFlags_None))
            DrawTable(ctx);
        if (selected)
            sTableHeight = ImGui::GetWindowHeight();
        ImGui::EndChild();

        selected = ctx.SelectedRecord();
        if (selected && ImGui::BeginChild("##details"))
            DrawDetails(ctx, *selected);
        if (selected)
            ImGui::EndChild();

        ImGui::End();
    }

    void ResultsPanel::DrawTable(ViewerContext &ctx) {
        CalculationSession &session = ctx.session;
        int unitCount = 0;
        const Widgets::EnergyUnit &unit = Widgets::EnergyUnits(unitCount)[ctx.energyUnit];
        const CalculationRecord *baseline = ctx.baselineRecord ? session.FindRecord(*ctx.baselineRecord) : nullptr;

        constexpr ImGuiTableFlags flags = ImGuiTableFlags_RowBg | ImGuiTableFlags_BordersInnerV |
                                          ImGuiTableFlags_ScrollY | ImGuiTableFlags_Sortable |
                                          ImGuiTableFlags_Resizable | ImGuiTableFlags_Reorderable |
                                          ImGuiTableFlags_Hideable | ImGuiTableFlags_SizingFixedFit;
        if (!ImGui::BeginTable("##results", COLUMN_COUNT, flags))
            return;

        ImGui::TableSetupScrollFreeze(0, 1);
        ImGui::TableSetupColumn("#", ImGuiTableColumnFlags_DefaultSort | ImGuiTableColumnFlags_PreferSortDescending);
        ImGui::TableSetupColumn("Molecule");
        ImGui::TableSetupColumn("Method");
        ImGui::TableSetupColumn("Basis");
        ImGui::TableSetupColumn("E(total) / Eh");
        const std::string differenceHeader = std::string("dE / ") + unit.name;
        ImGui::TableSetupColumn(differenceHeader.c_str());
        ImGui::TableSetupColumn("Time");
        ImGui::TableSetupColumn("Status", ImGuiTableColumnFlags_WidthStretch);
        ImGui::TableHeadersRow();

        //Rows in the order of the sort specs
        std::vector<const CalculationRecord *> rows;
        for (const CalculationRecord &r: session.History())
            rows.push_back(&r);
        if (const ImGuiTableSortSpecs *specs = ImGui::TableGetSortSpecs(); specs && specs->SpecsCount > 0) {
            const ImGuiTableColumnSortSpecs &spec = specs->Specs[0];
            const bool ascending = spec.SortDirection == ImGuiSortDirection_Ascending;
            const auto key = [&spec](const CalculationRecord *r) -> std::pair<double, std::string> {
                switch (spec.ColumnIndex) {
                    case COLUMN_MOLECULE: return {0.0, r->moleculeName};
                    case COLUMN_METHOD: return {0.0, r->Name()};
                    case COLUMN_BASIS: return {0.0, r->basis};
                    case COLUMN_TOTAL:
                    case COLUMN_DIFFERENCE: return {r->total.value_or(1e300), ""};
                    case COLUMN_TIME: return {r->seconds, ""};
                    case COLUMN_STATUS: return {(double) r->status, ""};
                    default: return {(double) r->id, ""};
                }
            };
            std::ranges::stable_sort(rows, [&](const CalculationRecord *a, const CalculationRecord *b) {
                return ascending ? key(a) < key(b) : key(b) < key(a);
            });
        }

        std::optional<uint32_t> removeId;
        for (const CalculationRecord *r: rows) {
            ImGui::PushID((int) r->id);
            ImGui::TableNextRow();

            ImGui::TableSetColumnIndex(COLUMN_ID);
            const bool isSelected = ctx.selectedRecord == r->id;
            char idText[16];
            std::snprintf(idText, sizeof(idText), "%u", r->id);
            if (ImGui::Selectable(idText, isSelected, ImGuiSelectableFlags_SpanAllColumns |
                                                      ImGuiSelectableFlags_AllowOverlap))
                ctx.selectedRecord = r->id;
            if (ImGui::BeginPopupContextItem("row")) {
                ImGui::TextDisabled("#%u %s / %s", r->id, r->Name().c_str(), r->basis.c_str());
                ImGui::Separator();
                if (ImGui::MenuItem("Copy total energy", nullptr, false, r->total.has_value()))
                    Widgets::CopyToClipboard(Widgets::FullPrecision(*r->total));
                if (ImGui::MenuItem("Copy summary"))
                    Widgets::CopyToClipboard(Describe(*r));
                if (ImGui::MenuItem("Use as baseline for dE", nullptr, ctx.baselineRecord == r->id,
                                    r->total.has_value()))
                    ctx.baselineRecord = ctx.baselineRecord == r->id ? std::nullopt : std::optional(r->id);
                if (ImGui::MenuItem("View orbitals", nullptr, false, r->orbitals != nullptr)) {
                    ctx.selectedRecord = r->id;
                    ctx.showOrbitals = true;
                    ImGui::SetWindowFocus(PanelName::ORBITALS);
                }
                ImGui::Separator();
                if (ImGui::MenuItem("Remove"))
                    removeId = r->id;
                ImGui::EndPopup();
            }

            ImGui::TableSetColumnIndex(COLUMN_MOLECULE);
            ImGui::TextUnformatted(r->moleculeName.c_str());
            ImGui::TableSetColumnIndex(COLUMN_METHOD);
            ImGui::TextUnformatted(r->Name().c_str());
            ImGui::TableSetColumnIndex(COLUMN_BASIS);
            ImGui::TextUnformatted(r->basis.c_str());

            ImGui::TableSetColumnIndex(COLUMN_TOTAL);
            ImGui::PushFont(Theme::MonoFont(), 0.0f);
            if (r->total)
                ImGui::Text("%.8f", *r->total);
            else
                ImGui::TextDisabled("-");

            ImGui::TableSetColumnIndex(COLUMN_DIFFERENCE);
            if (baseline && baseline->id == r->id)
                ImGui::TextColored(Theme::Colour::Accent, "baseline");
            else if (baseline && baseline->total && r->total)
                ImGui::Text(unit.format, (*r->total - *baseline->total) * unit.perHartree);
            else
                ImGui::TextDisabled("-");
            ImGui::PopFont();

            ImGui::TableSetColumnIndex(COLUMN_TIME);
            ImGui::TextUnformatted(Widgets::FormatDuration(r->seconds).c_str());
            ImGui::TableSetColumnIndex(COLUMN_STATUS);
            ImGui::TextColored(StatusColour(r->status), "%s", RecordStatusName(r->status));
            if (!r->message.empty())
                Widgets::ItemTooltip(r->message.c_str());

            ImGui::PopID();
        }
        ImGui::EndTable();

        if (removeId) {
            if (ctx.selectedRecord == removeId)
                ctx.selectedRecord.reset();
            if (ctx.baselineRecord == removeId)
                ctx.baselineRecord.reset();
            session.RemoveRecord(*removeId);
        }
    }

    void ResultsPanel::DrawDetails(ViewerContext &ctx, const CalculationRecord &record) {
        int unitCount = 0;
        const Widgets::EnergyUnit &unit = Widgets::EnergyUnits(unitCount)[ctx.energyUnit];

        ImGui::Spacing();
        Theme::PushHeadingFont();
        ImGui::Text("%s / %s", record.Name().c_str(), record.basis.c_str());
        Theme::PopHeadingFont();
        ImGui::SameLine();
        ImGui::AlignTextToFramePadding();
        ImGui::TextColored(StatusColour(record.status), "%s", RecordStatusName(record.status));

        ImGui::TextDisabled("%s (%s) - finished %s in %s", record.moleculeName.c_str(), record.formula.c_str(),
                            TimeOfDay(record.finishedAt).c_str(), Widgets::FormatDuration(record.seconds).c_str());
        if (!record.cabs.empty())
            ImGui::TextDisabled("CABS: %s", record.cabs.c_str());
        if (record.seed)
            ImGui::TextDisabled("Seed: %llu", (unsigned long long) *record.seed);
        if (!record.message.empty())
            Widgets::ColouredWrappedText(record.status == RecordStatus::Succeeded
                                             ? Theme::Colour::Muted
                                             : StatusColour(record.status), record.message.c_str());

        //A second column in the chosen unit, unless that is hartrees
        const bool showUnit = unit.perHartree != 1.0;
        if (ImGui::BeginTable("##components", showUnit ? 3 : 2, ImGuiTableFlags_RowBg |
                                                                ImGuiTableFlags_BordersInnerH |
                                                                ImGuiTableFlags_SizingStretchProp)) {
            ImGui::TableSetupColumn("Component", ImGuiTableColumnFlags_WidthStretch);
            ImGui::TableSetupColumn("Eh", ImGuiTableColumnFlags_WidthFixed);
            if (showUnit)
                ImGui::TableSetupColumn(unit.name, ImGuiTableColumnFlags_WidthFixed);
            ImGui::TableHeadersRow();

            const auto Row = [&](const char *label, double value, const ImVec4 *colour, bool inUnit) {
                ImGui::TableNextRow();
                ImGui::TableNextColumn();
                if (colour)
                    ImGui::TextColored(*colour, "%s", label);
                else
                    ImGui::TextUnformatted(label);
                ImGui::TableNextColumn();
                Widgets::EnergyText(label, value, "%.10f");
                if (!showUnit)
                    return;
                ImGui::TableNextColumn();
                if (inUnit) {
                    ImGui::PushFont(Theme::MonoFont(), 0.0f);
                    ImGui::TextDisabled(unit.format, value * unit.perHartree);
                    ImGui::PopFont();
                }
            };

            for (const EnergyComponent &c: record.components)
                Row(c.label.c_str(), c.value, c.partOfTotal ? nullptr : &Theme::Colour::Muted, true);
            if (const auto correlation = record.CorrelationEnergy())
                Row("E(correlation)", *correlation, &Theme::Colour::Muted, true);
            if (record.total)
                Row("E(total)", *record.total, &Theme::Colour::Success, false);
            ImGui::EndTable();
        }

        if (record.optimisation)
            DrawOptimisation(ctx, record);
        if (record.states)
            DrawExcitedStates(ctx, record);

        if (ImGui::Button("Copy all"))
            Widgets::CopyToClipboard(Describe(record));
        if (record.orbitals) {
            ImGui::SameLine();
            if (ImGui::Button("View orbitals")) {
                ctx.showOrbitals = true;
                ImGui::SetWindowFocus(PanelName::ORBITALS);
            }
        }
        if (record.geometry && record.geometry != ctx.session.GetMoleculePtr()) {
            ImGui::SameLine();
            ImGui::BeginDisabled(ctx.session.IsRunning());
            if (ImGui::Button("Show this molecule"))
                ctx.SetMolecule(record.geometry, record.moleculeName);
            ImGui::EndDisabled();
        }
    }

    void ResultsPanel::DrawExcitedStates(ViewerContext &ctx, const CalculationRecord &record) {
        const Excited::ExcitedStateSet &set = *record.states;
        ImGui::SeparatorText("Excited states");
        if (set.states.empty()) {
            ImGui::TextDisabled("No excited states were found");
            return;
        }
        const bool anyF = std::ranges::any_of(set.states, [](const Excited::ExcitedState &s) {
            return s.oscillatorStrength.has_value();
        });
        if (ImGui::BeginTable("##states", anyF ? 6 : 5, ImGuiTableFlags_RowBg | ImGuiTableFlags_BordersInnerH |
                                                       ImGuiTableFlags_SizingStretchProp | ImGuiTableFlags_ScrollY,
                              {0.0f, std::min(ImGui::GetFrameHeightWithSpacing() * (float) (set.states.size() + 1.5f),
                                              ImGui::GetFrameHeightWithSpacing() * 12.0f)})) {
            ImGui::TableSetupScrollFreeze(0, 1);
            ImGui::TableSetupColumn("State", ImGuiTableColumnFlags_WidthFixed);
            ImGui::TableSetupColumn("omega / Eh", ImGuiTableColumnFlags_WidthFixed);
            ImGui::TableSetupColumn("omega / eV", ImGuiTableColumnFlags_WidthFixed);
            if (anyF)
                ImGui::TableSetupColumn("f", ImGuiTableColumnFlags_WidthFixed);
            ImGui::TableSetupColumn("Dominant configurations", ImGuiTableColumnFlags_WidthStretch);
            ImGui::TableSetupColumn("", ImGuiTableColumnFlags_WidthFixed);
            ImGui::TableHeadersRow();
            for (const Excited::ExcitedState &state: set.states) {
                ImGui::TableNextRow();
                ImGui::TableNextColumn();
                if (state.converged)
                    ImGui::TextUnformatted(state.label.c_str());
                else
                    ImGui::TextColored(Theme::Colour::Warning, "%s*", state.label.c_str());
                ImGui::PushFont(Theme::MonoFont(), 0.0f);
                ImGui::TableNextColumn();
                ImGui::Text("%.6f", state.omega);
                ImGui::TableNextColumn();
                ImGui::Text("%.3f", state.OmegaEV());
                if (anyF) {
                    ImGui::TableNextColumn();
                    if (state.oscillatorStrength)
                        ImGui::Text("%.4f", *state.oscillatorStrength);
                    else
                        ImGui::TextDisabled("-");
                }
                ImGui::PopFont();
                ImGui::TableNextColumn();
                std::string configurations;
                for (const Excited::Configuration &c: state.dominant)
                    configurations += (configurations.empty() ? "" : ", ") + c.label + " (" +
                            std::to_string((int) std::round(100.0 * c.weight)) + "%)";
                ImGui::TextUnformatted(configurations.c_str());
                ImGui::TableNextColumn();
                //The state's density and natural orbitals are in the Orbitals panel
                const bool hasDensity = std::ranges::any_of(record.densities, [&](const DensityRecord &d) {
                    return d.key == state.label;
                });
                ImGui::BeginDisabled(!hasDensity);
                ImGui::PushID(state.label.c_str());
                if (ImGui::SmallButton("Orbitals")) {
                    ctx.showOrbitals = true;
                    ImGui::SetWindowFocus(PanelName::ORBITALS);
                }
                ImGui::PopID();
                ImGui::EndDisabled();
                Widgets::ItemTooltip(hasDensity
                                         ? "Its density and natural orbitals are in the Orbitals panel (choose "
                                         "the state there)"
                                         : "Turn on Densities in the setup to compute the state's density");
            }
            ImGui::EndTable();
        }
        ImGui::TextDisabled("Ground state E = %.10f Eh; * not converged", set.groundEnergy);
    }

    void ResultsPanel::DrawOptimisation(ViewerContext &ctx, const CalculationRecord &record) {
        const OptimisationSummary &opt = *record.optimisation;
        ImGui::SeparatorText("Geometry optimisation");
        ImGui::TextDisabled("GDIIS with %s gradients, %s convergence",
                            opt.analyticGradient ? "analytic" : "finite-difference",
                            Optimise::ConvergenceName(opt.convergence));
        if (!opt.steps.empty()) {
            ImGui::TextColored(opt.converged ? Theme::Colour::Success : Theme::Colour::Warning, "%s after %zu %s",
                               opt.converged ? "Converged" : "Not converged", opt.steps.size(),
                               opt.steps.size() == 1 ? "geometry" : "geometries");
            if (opt.forceFieldGeometry)
                ImGui::TextDisabled("Started from the UFF force field geometry (%s in %d iterations)",
                                    opt.forceFieldConverged ? "converged" : "not converged", opt.forceFieldIterations);
            ImGui::TextUnformatted("E(final) - E(initial) =");
            ImGui::SameLine();
            Widgets::EnergyText("##optChange", opt.steps.back().energy - opt.steps.front().energy, "%.10f");
            ImGui::SameLine();
            ImGui::TextUnformatted("Eh");
        }

        if (!opt.steps.empty() && ImGui::TreeNode("Steps")) {
            constexpr ImGuiTableFlags flags = ImGuiTableFlags_RowBg | ImGuiTableFlags_BordersInnerH |
                                              ImGuiTableFlags_SizingFixedFit | ImGuiTableFlags_ScrollY;
            const float rows = (float) std::min<size_t>(opt.steps.size() + 1, 12);
            if (ImGui::BeginTable("##optSteps", 6, flags, {0.0f, rows * ImGui::GetFrameHeightWithSpacing()})) {
                ImGui::TableSetupScrollFreeze(0, 1);
                ImGui::TableSetupColumn("#");
                ImGui::TableSetupColumn("E / Eh");
                ImGui::TableSetupColumn("Max force");
                ImGui::TableSetupColumn("RMS force");
                ImGui::TableSetupColumn("Max step");
                ImGui::TableSetupColumn("Step");
                ImGui::TableHeadersRow();
                ImGui::PushFont(Theme::MonoFont(), 0.0f);
                for (const Optimise::Step &step: opt.steps) {
                    ImGui::TableNextRow();
                    ImGui::TableNextColumn();
                    ImGui::Text("%d", step.iteration);
                    ImGui::TableNextColumn();
                    ImGui::Text("%.10f", step.energy);
                    ImGui::TableNextColumn();
                    ImGui::Text("%.2e", step.maxForce);
                    ImGui::TableNextColumn();
                    ImGui::Text("%.2e", step.rmsForce);
                    ImGui::TableNextColumn();
                    if (step.converged)
                        ImGui::TextDisabled("-");
                    else
                        ImGui::Text("%.2e", step.maxStep);
                    ImGui::TableNextColumn();
                    ImGui::TextUnformatted(step.converged ? "converged" : step.stepType.c_str());
                }
                ImGui::PopFont();
                ImGui::EndTable();
            }
            ImGui::TreePop();
        }

        if (record.geometry && ImGui::Button("Copy XYZ")) {
            std::ostringstream xyz;
            Optimise::WriteXYZ(xyz, *record.geometry, record.moleculeName + " " + record.Name() + " / " + record.basis);
            Widgets::CopyToClipboard(xyz.str());
        }
        Widgets::ItemTooltip("Copy the optimised geometry in XYZ format (angstrom)");
        if (record.geometry) {
            ImGui::SameLine();
            if (ImGui::Button("Save geometry...")) {
                const std::string filters = IO::DialogFilterList(true, false);
                if (const auto path = Widgets::SaveFileDialog(filters.c_str(), "xyz")) {
                    //The bonds drawn in the editor if it has these atoms, otherwise perceived
                    Chem::Structure s = ctx.editor.GetStructure();
                    bool same = s.NoAtoms() == record.geometry->GetNoAtoms();
                    for (size_t i = 0; same && i < s.NoAtoms(); i++)
                        same = s.Atom(i).Z == record.geometry->GetAtom(i).GetCharge();
                    if (same)
                        s.SetPositions(*record.geometry);
                    else
                        s = Chem::Structure::FromMolecule(*record.geometry);
                    s.SetTitle(record.moleculeName + " " + record.Name() + " / " + record.basis);
                    s.SetNetCharge(record.geometry->GetNetCharge());
                    try {
                        IO::Write(std::filesystem::path(*path), s, nullptr,
                                  {GetInfo(record.method).name, record.basis});
                        mExportFailed = false;
                        mExportMessage = "Saved " + *path;
                    } catch (const std::exception &e) {
                        mExportFailed = true;
                        mExportMessage = e.what();
                    }
                }
            }
            Widgets::ItemTooltip("Save the optimised geometry in any molecule file format (from the extension)");
        }
        if (opt.initialGeometry && opt.initialGeometry != ctx.session.GetMoleculePtr()) {
            ImGui::SameLine();
            ImGui::BeginDisabled(ctx.session.IsRunning());
            if (ImGui::Button("Show initial geometry"))
                ctx.SetMolecule(opt.initialGeometry, record.moleculeName);
            ImGui::EndDisabled();
        }
        if (opt.forceFieldGeometry && opt.forceFieldGeometry != ctx.session.GetMoleculePtr()) {
            ImGui::SameLine();
            ImGui::BeginDisabled(ctx.session.IsRunning());
            if (ImGui::Button("Show UFF geometry"))
                ctx.SetMolecule(opt.forceFieldGeometry, record.moleculeName);
            ImGui::EndDisabled();
            Widgets::ItemTooltip("The geometry the quantum optimisation started from, after the force field");
        }
        ImGui::Spacing();
    }
}
