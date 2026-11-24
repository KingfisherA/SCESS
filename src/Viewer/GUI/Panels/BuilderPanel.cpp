#include "Panels.h"
//
#include <algorithm>
#include <cmath>
#include <fmt/format.h>
#include <ImGui/imgui.h>
//
#include "Quantum/ForceField/UFF.h"
#include "Quantum/Structure/Fragments.h"
#include "Quantum/Structure/PeriodicTable.h"
#include "Viewer/GUI/Theme.h"
#include "Viewer/GUI/Widgets.h"
#include "Viewer/Scene/Elements.h"
#include "Viewer/Session/ForceFieldTool.h"
#include "Viewer/Session/MoleculeEditor.h"

namespace SCESS::Viewer {
    namespace {
        constexpr double DEG = 3.14159265358979323846 / 180.0;
        //The elements on the palette; the rest are in the periodic table
        constexpr int COMMON[] = {1, 6, 7, 8, 9, 15, 16, 17, 35, 53};

        struct ToolInfo {
            EditTool tool;
            const char *key;
            const char *tooltip;
        };
        constexpr ToolInfo TOOLS[] = {
            {EditTool::Draw, "D", "Click empty space to place an atom, an atom to grow a bonded one (or change its "
                "element), a bond to change its order. Drag from an atom to draw a bond. Right click deletes."},
            {EditTool::Select, "S", "Click atoms and bonds to select them (Shift adds, Ctrl/Cmd toggles), Shift + "
                "drag a box; drag the selection to move it"},
            {EditTool::Move, "M", "Drag an atom to move the selection (or the atom's whole fragment) in the plane of "
                "the screen; Shift + drag rotates it"},
            {EditTool::Fragment, "G", "Click an atom (or one of its hydrogens) to attach the fragment chosen below, "
                "or empty space to place it"},
            {EditTool::Erase, "X", "Click atoms and bonds to delete them"},
        };

        const char *OrderLabel(Chem::BondOrder order) {
            switch (order) {
                case Chem::BondOrder::Single: return "Single";
                case Chem::BondOrder::Double: return "Double";
                case Chem::BondOrder::Triple: return "Triple";
                case Chem::BondOrder::Aromatic: return "Aromatic";
            }
            return "";
        }

        //The drawing colour of an element (grey for the ones without a colour of their own)
        ImVec4 ElementColour(int Z) {
            const glm::vec3 c = Elements::Get(Chem::ZToSymbol(Z)).colour;
            if (std::abs(c.x - 1.0f) < 1e-3f && std::abs(c.y - 0.08f) < 1e-3f && std::abs(c.z - 0.58f) < 1e-3f)
                return {0.45f, 0.47f, 0.50f, 1.0f};
            return {c.x, c.y, c.z, 1.0f};
        }

        //A square button in an element's colour, highlighted when it is the one chosen
        bool ElementButton(int Z, bool chosen, float size) {
            const ImVec4 colour = ElementColour(Z);
            const float luminance = 0.299f * colour.x + 0.587f * colour.y + 0.114f * colour.z;
            ImGui::PushStyleColor(ImGuiCol_Button, colour);
            ImGui::PushStyleColor(ImGuiCol_ButtonHovered, {std::min(colour.x + 0.12f, 1.0f),
                                                           std::min(colour.y + 0.12f, 1.0f),
                                                           std::min(colour.z + 0.12f, 1.0f), 1.0f});
            ImGui::PushStyleColor(ImGuiCol_Text, luminance > 0.55f ? ImVec4{0, 0, 0, 1} : ImVec4{1, 1, 1, 1});
            ImGui::PushStyleVar(ImGuiStyleVar_FrameBorderSize, chosen ? 2.5f : 0.0f);
            ImGui::PushStyleColor(ImGuiCol_Border, Theme::Colour::Accent);
            const std::string label = Chem::ZToSymbol(Z) + "##element" + std::to_string(Z);
            const bool pressed = ImGui::Button(label.c_str(), {size, size});
            ImGui::PopStyleColor(4);
            ImGui::PopStyleVar();
            if (ImGui::IsItemHovered())
                ImGui::SetTooltip("%s (%d)", Elements::Get(Chem::ZToSymbol(Z)).name.c_str(), Z);
            return pressed;
        }

        //Where an element goes in the periodic table: row (0-6 the periods, 8-9 the lanthanides and actinides)
        //and column (0-17)
        std::pair<int, int> TableCell(int Z) {
            if (Z >= 57 && Z <= 71)
                return {8, Z - 57 + 3};
            if (Z >= 89 && Z <= 103)
                return {9, Z - 89 + 3};
            return {Chem::Period(Z) - 1, Chem::Group(Z) - 1};
        }
    }

    void BuilderPanel::Draw(ViewerContext &ctx) {
        if (!ctx.showBuilder)
            return;
        SetNextPanelClass();
        if (!ImGui::Begin(PanelName::BUILDER, &ctx.showBuilder)) {
            ImGui::End();
            return;
        }
        MoleculeEditor &editor = ctx.editor;
        const bool running = ctx.session.IsRunning();
        const float spacing = ImGui::GetStyle().ItemSpacing.x;

        // -- Edit mode and the history --
        {
            const float width = ImGui::GetContentRegionAvail().x;
            if (Widgets::ColouredButton(editor.editMode ? "Stop editing (E)" : "Edit molecule (E)",
                                        editor.editMode ? Theme::Colour::Accent : Theme::Colour::Run,
                                        {width * 0.62f, 0.0f}))
                editor.editMode = !editor.editMode;
            Widgets::ItemTooltip("Edit the molecule in the viewport: the left mouse button draws, selects and moves "
                                 "atoms with the tool chosen below (dragging empty space still rotates the view)");
            ImGui::SameLine();
            ImGui::BeginDisabled(running);
            if (ImGui::Button("New", {-FLT_MIN, 0.0f}))
                ctx.NewMolecule();
            ImGui::EndDisabled();
            Widgets::ItemTooltip("Start a new, empty molecule to draw");

            ImGui::BeginDisabled(running || !editor.CanUndo());
            const float half = (ImGui::GetContentRegionAvail().x - spacing) * 0.5f;
            if (ImGui::Button("Undo", {half, 0.0f}))
                editor.Undo(ctx);
            ImGui::EndDisabled();
            if (editor.CanUndo())
                Widgets::ItemTooltip(("Undo " + editor.UndoLabel() + " (Ctrl/Cmd + Z)").c_str());
            ImGui::SameLine();
            ImGui::BeginDisabled(running || !editor.CanRedo());
            if (ImGui::Button("Redo", {-FLT_MIN, 0.0f}))
                editor.Redo(ctx);
            ImGui::EndDisabled();
            if (editor.CanRedo())
                Widgets::ItemTooltip(("Redo " + editor.RedoLabel() + " (Ctrl/Cmd + Shift + Z)").c_str());
        }
        if (running)
            Widgets::ColouredWrappedText(Theme::Colour::Muted, "The molecule cannot be edited while a calculation "
                                         "is running.");

        ImGui::BeginDisabled(running);
        DrawTools(ctx);
        if (ImGui::CollapsingHeader("Elements and bonds", ImGuiTreeNodeFlags_DefaultOpen))
            DrawElements(ctx);
        if (ImGui::CollapsingHeader("Fragments", ImGuiTreeNodeFlags_DefaultOpen))
            DrawFragments(ctx);
        if (ImGui::CollapsingHeader("Selection", ImGuiTreeNodeFlags_DefaultOpen))
            DrawSelection(ctx);
        if (ImGui::CollapsingHeader("Clean up (UFF)", ImGuiTreeNodeFlags_DefaultOpen))
            DrawCleanUp(ctx);
        ImGui::EndDisabled();

        if (!editor.error.empty() && ImGui::GetTime() - editor.errorTime < 10.0) {
            Widgets::ColouredWrappedText(Theme::Colour::Warning, editor.error.c_str());
            ImGui::SameLine();
            if (ImGui::SmallButton("Dismiss##builder"))
                editor.error.clear();
        }
        ImGui::End();
    }

    void BuilderPanel::DrawTools(ViewerContext &ctx) {
        MoleculeEditor &editor = ctx.editor;
        ImGui::Spacing();
        const float width = (ImGui::GetContentRegionAvail().x - ImGui::GetStyle().ItemSpacing.x * 4.0f) / 5.0f;
        for (size_t i = 0; i < std::size(TOOLS); i++) {
            const ToolInfo &t = TOOLS[i];
            if (i > 0)
                ImGui::SameLine();
            const bool chosen = editor.tool == t.tool;
            ImGui::PushStyleColor(ImGuiCol_Button, chosen ? ImVec4{0.20f, 0.36f, 0.52f, 1.0f}
                                                          : ImGui::GetStyleColorVec4(ImGuiCol_Button));
            if (ImGui::Button(EditToolName(t.tool), {width, 0.0f})) {
                editor.tool = t.tool;
                editor.editMode = true;
            }
            ImGui::PopStyleColor();
            Widgets::ItemTooltip(fmt::format("{} ({})", t.tooltip, t.key).c_str());
        }
    }

    void BuilderPanel::DrawElements(ViewerContext &ctx) {
        MoleculeEditor &editor = ctx.editor;
        MoleculeEditor::Options &options = editor.options;
        const ImGuiStyle &style = ImGui::GetStyle();
        const float size = std::max(ImGui::GetFrameHeight() * 1.15f,
                                    (ImGui::GetContentRegionAvail().x - style.ItemSpacing.x * 5.0f) / 6.0f);

        // -- The common elements, then the rest --
        int column = 0;
        const int perRow = std::max(1, (int) ((ImGui::GetContentRegionAvail().x + style.ItemSpacing.x) /
                                              (size + style.ItemSpacing.x)));
        for (const int Z: COMMON) {
            if (column > 0 && column < perRow)
                ImGui::SameLine();
            else
                column = 0;
            if (ElementButton(Z, options.element == Z, size)) {
                options.element = Z;
                if (editor.tool != EditTool::Draw)
                    editor.tool = EditTool::Draw;
                editor.editMode = true;
            }
            column++;
        }
        if (column > 0 && column < perRow)
            ImGui::SameLine();
        const bool other = std::ranges::find(COMMON, options.element) == std::end(COMMON);
        const std::string more = other ? Chem::ZToSymbol(options.element) + "...##more" : std::string("...##more");
        if (ImGui::Button(more.c_str(), {size, size}))
            ImGui::OpenPopup("##periodicTable");
        Widgets::ItemTooltip("Every element (the periodic table)");

        if (ImGui::BeginPopup("##periodicTable")) {
            const float cell = ImGui::GetFrameHeight() * 1.35f;
            const ImVec2 start = ImGui::GetCursorPos();
            for (int Z = 1; Z <= Chem::MAX_ATOMIC_NUMBER; Z++) {
                const auto [row, col] = TableCell(Z);
                ImGui::SetCursorPos({start.x + col * (cell + 2.0f), start.y + row * (cell + 2.0f)});
                if (ElementButton(Z, options.element == Z, cell)) {
                    options.element = Z;
                    editor.tool = EditTool::Draw;
                    editor.editMode = true;
                    ImGui::CloseCurrentPopup();
                }
            }
            ImGui::SetCursorPos({start.x, start.y + 10 * (cell + 2.0f)});
            Widgets::ColouredWrappedText(Theme::Colour::Muted, "UFF clean-up covers hydrogen to xenon.");
            ImGui::EndPopup();
        }

        // -- Bond order --
        ImGui::Spacing();
        ImGui::TextUnformatted("Bonds");
        for (int o = 1; o <= 4; o++) {
            const Chem::BondOrder order = (Chem::BondOrder) o;
            ImGui::SameLine();
            if (ImGui::RadioButton(OrderLabel(order), options.bondOrder == order))
                options.bondOrder = order;
            Widgets::ItemTooltip(fmt::format("Draw {} bonds (key {}; with a bond under the mouse it sets that "
                                             "bond's order)", OrderLabel(order), o).c_str());
        }

        // -- Hydrogens --
        ImGui::Checkbox("Fill valences with hydrogens", &options.autoHydrogens);
        Widgets::ItemTooltip("Keep each atom's usual valence filled with hydrogens while drawing: placing a C "
                             "gives CH4, and bonding to it replaces one of its hydrogens");
        const float half = (ImGui::GetContentRegionAvail().x - style.ItemSpacing.x) * 0.5f;
        const bool selection = !editor.SelectedAtoms().empty();
        if (ImGui::Button(selection ? "Add H (selection)" : "Add hydrogens", {half, 0.0f}))
            editor.AddHydrogens(ctx);
        Widgets::ItemTooltip("Fill the valences of the selected atoms (or every atom) with hydrogens");
        ImGui::SameLine();
        if (ImGui::Button(selection ? "Remove H (selection)" : "Remove hydrogens", {-FLT_MIN, 0.0f}))
            editor.RemoveHydrogens(ctx);
        Widgets::ItemTooltip("Remove the hydrogens of the selected atoms (or every hydrogen)");
    }

    void BuilderPanel::DrawFragments(ViewerContext &ctx) {
        MoleculeEditor &editor = ctx.editor;
        const ImGuiStyle &style = ImGui::GetStyle();
        const float width = (ImGui::GetContentRegionAvail().x - style.ItemSpacing.x * 2.0f) / 3.0f;
        int column = 0;
        for (const Chem::Fragment &fragment: Chem::FragmentLibrary()) {
            if (column % 3 != 0)
                ImGui::SameLine();
            column++;
            const bool chosen = editor.options.fragment == fragment.name && editor.tool == EditTool::Fragment;
            ImGui::PushStyleColor(ImGuiCol_Button, chosen ? ImVec4{0.20f, 0.36f, 0.52f, 1.0f}
                                                          : ImGui::GetStyleColorVec4(ImGuiCol_Button));
            if (ImGui::Button(fragment.name.c_str(), {width, 0.0f})) {
                editor.options.fragment = fragment.name;
                editor.tool = EditTool::Fragment;
                editor.editMode = true;
            }
            ImGui::PopStyleColor();
            Widgets::ItemTooltip(fmt::format("{} ({}): click an atom to attach it, or empty space to place it",
                                             fragment.name, fragment.structure.Formula()).c_str());
        }
    }

    void BuilderPanel::DrawSelection(ViewerContext &ctx) {
        MoleculeEditor &editor = ctx.editor;
        const Chem::Structure &s = editor.GetStructure();
        const std::vector<size_t> &atoms = editor.SelectedAtoms();
        const auto &bonds = editor.SelectedBonds();
        const ImGuiStyle &style = ImGui::GetStyle();

        if (!editor.HasSelection())
            Widgets::ColouredWrappedText(Theme::Colour::Muted, "Nothing is selected. Select atoms with the Select "
                                         "tool: 2, 3 or 4 atoms show (and set) their distance, angle or dihedral.");
        else if (Widgets::BeginProperties("##selection")) {
            if (atoms.size() == 1 && atoms[0] < s.NoAtoms()) {
                const Chem::StructAtom &a = s.Atom(atoms[0]);
                Widgets::PropertyRow("Atom");
                ImGui::Text("%s%zu  %s", Chem::ZToSymbol(a.Z).c_str(), atoms[0] + 1,
                            Elements::Get(Chem::ZToSymbol(a.Z)).name.c_str());
                Widgets::PropertyRow("Bonds");
                ImGui::Text("%zu (valence %.1f)", s.Neighbours(atoms[0]).size(), s.Valence(atoms[0]));
                Widgets::PropertyRow("Position", "In angstrom");
                const Eigen::Vector3d p = a.position / ANGSTROM_2_BOHR;
                ImGui::Text("%.4f, %.4f, %.4f", p.x(), p.y(), p.z());
            } else if (!atoms.empty()) {
                Widgets::PropertyRow("Atoms");
                ImGui::Text("%zu", atoms.size());
            }
            if (!bonds.empty()) {
                Widgets::PropertyRow("Bonds");
                if (bonds.size() == 1 && s.FindBond(bonds[0].first, bonds[0].second)) {
                    const Chem::StructBond &b = s.Bonds()[*s.FindBond(bonds[0].first, bonds[0].second)];
                    ImGui::Text("%s%zu-%s%zu, %s, %.4f A", Chem::ZToSymbol(s.Atom(b.a).Z).c_str(), b.a + 1,
                                Chem::ZToSymbol(s.Atom(b.b).Z).c_str(), b.b + 1, OrderLabel(b.order),
                                s.Distance(b.a, b.b) / ANGSTROM_2_BOHR);
                } else
                    ImGui::Text("%zu", bonds.size());
            }
            //A distance, angle or dihedral of the atoms in the order selected, which can be set
            if (atoms.size() >= 2 && atoms.size() <= 4) {
                const bool valid = std::ranges::all_of(atoms, [&](size_t a) { return a < s.NoAtoms(); });
                if (valid) {
                    const char *names[] = {"", "", "Distance", "Angle", "Dihedral"};
                    double current = atoms.size() == 2
                                         ? s.Distance(atoms[0], atoms[1]) / ANGSTROM_2_BOHR
                                         : atoms.size() == 3
                                               ? s.Angle(atoms[0], atoms[1], atoms[2]) / DEG
                                               : s.Dihedral(atoms[0], atoms[1], atoms[2], atoms[3]) / DEG;
                    Widgets::PropertyRow(names[atoms.size()], "Type a value and press Enter: the atoms on the side "
                                         "of the last atom selected move");
                    //Follows the molecule unless it is being typed into
                    if (mMeasureAtoms != atoms || !mMeasureEditing) {
                        mMeasureAtoms = atoms;
                        mMeasureValue = current;
                    }
                    ImGui::SetNextItemWidth(-FLT_MIN);
                    const bool entered = ImGui::InputDouble("##measure", &mMeasureValue, 0.0, 0.0,
                                           atoms.size() == 2 ? "%.4f A" : "%.2f deg",
                                           ImGuiInputTextFlags_EnterReturnsTrue);
                    mMeasureEditing = ImGui::IsItemActive();
                    if (entered) {
                        Chem::Structure edited = s;
                        if (atoms.size() == 2 && mMeasureValue > 0.0)
                            edited.SetDistance(atoms[0], atoms[1], mMeasureValue * ANGSTROM_2_BOHR);
                        else if (atoms.size() == 3)
                            edited.SetAngle(atoms[0], atoms[1], atoms[2], mMeasureValue * DEG);
                        else if (atoms.size() == 4)
                            edited.SetDihedral(atoms[0], atoms[1], atoms[2], atoms[3], mMeasureValue * DEG);
                        const std::vector<size_t> selection = atoms;
                        editor.Commit(ctx, std::move(edited), std::string("Set ") + names[selection.size()]);
                        editor.SelectAtoms(selection, false);
                    }
                }
            }
            Widgets::EndProperties();
        }

        // -- Actions on the selection --
        const float third = (ImGui::GetContentRegionAvail().x - style.ItemSpacing.x * 2.0f) / 3.0f;
        if (ImGui::Button("All", {third, 0.0f}))
            editor.SelectAll();
        Widgets::ItemTooltip("Select every atom (Ctrl/Cmd + A)");
        ImGui::SameLine();
        ImGui::BeginDisabled(!editor.HasSelection());
        if (ImGui::Button("None", {third, 0.0f}))
            editor.ClearSelection();
        Widgets::ItemTooltip("Clear the selection (Esc)");
        ImGui::SameLine();
        if (ImGui::Button("Delete", {-FLT_MIN, 0.0f}))
            editor.DeleteSelection(ctx);
        Widgets::ItemTooltip("Delete the selected atoms and bonds (Delete)");
        ImGui::EndDisabled();

        ImGui::BeginDisabled(atoms.empty());
        ImGui::TextUnformatted("Formal charge");
        ImGui::SameLine();
        if (ImGui::SmallButton(" - "))
            editor.ChangeFormalCharge(ctx, -1);
        ImGui::SameLine();
        if (ImGui::SmallButton(" + "))
            editor.ChangeFormalCharge(ctx, +1);
        ImGui::EndDisabled();
        ImGui::SameLine();
        ImGui::TextDisabled("molecule %+d (calculation charge %+d)", s.FormalChargeSum(),
                            ctx.session.Settings().charge);
        Widgets::ItemTooltip("Formal charges change the number of hydrogens an atom takes (N+ bonds like C, O- "
                             "like F) and the charge of the calculation");
    }

    void BuilderPanel::DrawCleanUp(ViewerContext &ctx) {
        MoleculeEditor &editor = ctx.editor;
        ForceFieldTool &ff = ctx.forceField;
        const Chem::Structure &s = editor.GetStructure();
        const ImGuiStyle &style = ImGui::GetStyle();
        const float half = (ImGui::GetContentRegionAvail().x - style.ItemSpacing.x) * 0.5f;

        ImGui::BeginDisabled(s.Empty() || !s.HasForceField());
        if (Widgets::ColouredButton("Clean geometry", Theme::Colour::Run, {half, 0.0f}))
            editor.Clean(ctx, false);
        Widgets::ItemTooltip("Relax every atom to the nearest UFF minimum with the bonds as drawn (Ctrl/Cmd + "
                             "Shift + C)");
        ImGui::SameLine();
        ImGui::BeginDisabled(editor.SelectedAtoms().empty());
        if (ImGui::Button("Clean selection", {-FLT_MIN, 0.0f}))
            editor.Clean(ctx, true);
        ImGui::EndDisabled();
        Widgets::ItemTooltip("Relax only the selected atoms, holding the others where they are");

        ImGui::Checkbox("Relax after every edit", &editor.options.relaxAfterEdits);
        Widgets::ItemTooltip("Watch UFF relax the molecule after each edit (undone with the edit)");

        // -- Pinned atoms, held by every relaxation --
        const std::vector<bool> &pinned = ff.PinnedAtoms();
        const size_t pinnedCount = pinned.size() == s.NoAtoms() ? (size_t) std::ranges::count(pinned, true) : 0;
        ImGui::BeginDisabled(editor.SelectedAtoms().empty());
        if (ImGui::Button("Pin selection", {half, 0.0f})) {
            std::vector<bool> pins(s.NoAtoms(), false);
            for (const size_t a: editor.SelectedAtoms())
                if (a < pins.size())
                    pins[a] = true;
            ff.SetPinnedAtoms(std::move(pins));
        }
        ImGui::EndDisabled();
        Widgets::ItemTooltip("Hold the selected atoms where they are while UFF relaxes the others");
        ImGui::SameLine();
        ImGui::BeginDisabled(pinnedCount == 0);
        if (ImGui::Button(pinnedCount ? fmt::format("Unpin {}", pinnedCount).c_str() : "Unpin", {-FLT_MIN, 0.0f}))
            ff.SetPinnedAtoms({});
        ImGui::EndDisabled();
        ImGui::EndDisabled();

        if (!s.Empty() && !s.HasForceField())
            Widgets::ColouredWrappedText(Theme::Colour::Muted, "UFF has no parameters beyond xenon, so this molecule "
                                         "cannot be cleaned up.");
        else if (const ForceField::Minimiser *minimiser = ff.GetMinimiser())
            ImGui::TextDisabled("E(UFF) %.4f kcal/mol, max force %.1e Eh/bohr",
                                minimiser->Energy() * ForceField::KCAL_PER_MOL_PER_HARTREE, minimiser->MaxForce());

        ImGui::Spacing();
        Widgets::ColouredWrappedText(Theme::Colour::Muted,
                                     "In the viewport: hover an atom and type H C N O F P S B I K (L = Cl, R = Br) to "
                                     "change it, 1-4 for bond orders, Delete to delete. Alt/Option + drag moves an "
                                     "atom with UFF.");
    }
}
