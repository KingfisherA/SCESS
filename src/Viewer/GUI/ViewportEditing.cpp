#include "ViewportEditing.h"
//
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <queue>
#include <fmt/format.h>
#include <glm/glm.hpp>
//
#include "Quantum/Structure/Builder.h"
#include "Quantum/Structure/Fragments.h"
#include "Quantum/Structure/PeriodicTable.h"
#include "Viewer/GUI/Panels/Panels.h"
#include "Viewer/GUI/Theme.h"
#include "Viewer/Scene/SceneRenderer.h"
#include "Viewer/Session/CalculationSession.h"
#include "Viewer/Session/MoleculeEditor.h"

namespace SCESS::Viewer {
    namespace {
        //Pixels the mouse moves before a press becomes a drag
        constexpr float DRAG_THRESHOLD = 4.0f;
        //The drawn bond radius (SceneRenderer), in bohr
        constexpr float BOND_RADIUS = 0.17f;
        constexpr double DEG = 3.14159265358979323846 / 180.0;

        ImU32 AccentColour(float alpha = 1.0f) {
            ImVec4 c = Theme::Colour::Accent;
            c.w = alpha;
            return ImGui::GetColorU32(c);
        }

        //Element keys: hovering an atom and pressing one changes its element
        struct ElementKey {
            ImGuiKey key;
            int Z;
        };
        constexpr ElementKey ELEMENT_KEYS[] = {
            {ImGuiKey_H, 1}, {ImGuiKey_C, 6}, {ImGuiKey_N, 7}, {ImGuiKey_O, 8}, {ImGuiKey_F, 9},
            {ImGuiKey_P, 15}, {ImGuiKey_S, 16}, {ImGuiKey_B, 5}, {ImGuiKey_I, 53}, {ImGuiKey_K, 19},
            {ImGuiKey_L, 17}, {ImGuiKey_R, 35},
        };

        //The atoms joined to one through bonds
        std::vector<size_t> Fragment(const Chem::Structure &s, size_t atom) {
            std::vector<bool> seen(s.NoAtoms(), false);
            std::vector<size_t> out;
            std::queue<size_t> queue;
            queue.push(atom);
            seen[atom] = true;
            while (!queue.empty()) {
                const size_t a = queue.front();
                queue.pop();
                out.push_back(a);
                for (const size_t b: s.Neighbours(a))
                    if (!seen[b]) {
                        seen[b] = true;
                        queue.push(b);
                    }
            }
            return out;
        }

        //Removes an atom (and, keeping hydrogens filled, its hydrogens) and fills its neighbours' valences
        void RemoveAtom(Chem::Structure &s, size_t atom, bool hydrogens) {
            std::vector<size_t> remove = {atom}, neighbours;
            for (const size_t b: s.Neighbours(atom)) {
                if (hydrogens && s.Atom(b).Z == 1 && s.Neighbours(b).size() == 1 && s.Atom(atom).Z != 1)
                    remove.push_back(b);
                else
                    neighbours.push_back(b);
            }
            const std::vector<size_t> map = s.RemoveAtoms(remove);
            if (!hydrogens)
                return;
            std::vector<size_t> adjust;
            for (const size_t b: neighbours)
                if (map[b] != SIZE_MAX && s.Atom(map[b]).Z != 1)
                    adjust.push_back(map[b]);
            Chem::AdjustHydrogens(s, adjust);
        }

        const char *OrderName(Chem::BondOrder order) {
            switch (order) {
                case Chem::BondOrder::Single: return "single";
                case Chem::BondOrder::Double: return "double";
                case Chem::BondOrder::Triple: return "triple";
                case Chem::BondOrder::Aromatic: return "aromatic";
            }
            return "";
        }
    }

    // -- ViewportView --

    bool ViewportView::Project(const Eigen::Vector3d &p, ImVec2 &screen, float *depth, float *ndc) const {
        const glm::vec4 clip = projection * view * glm::vec4((float) p.x(), (float) p.y(), (float) p.z(), 1.0f);
        if (clip.w <= 1e-4f)
            return false;
        const glm::vec3 n = glm::vec3(clip) / clip.w;
        screen = {origin.x + (n.x * 0.5f + 0.5f) * size.x, origin.y + (0.5f - n.y * 0.5f) * size.y};
        if (depth)
            *depth = clip.w;
        if (ndc)
            *ndc = n.z;
        return true;
    }

    Eigen::Vector3d ViewportView::Unproject(const ImVec2 &screen, float ndc) const {
        const glm::vec4 point{(screen.x - origin.x) / size.x * 2.0f - 1.0f,
                              1.0f - (screen.y - origin.y) / size.y * 2.0f, ndc, 1.0f};
        const glm::vec4 world = glm::inverse(projection * view) * point;
        if (std::abs(world.w) < 1e-12f)
            return cameraCentre;
        return {world.x / world.w, world.y / world.w, world.z / world.w};
    }

    float ViewportView::PixelsPerBohr(float depth) const {
        return projection[1][1] * size.y * 0.5f / std::max(depth, 1e-4f);
    }

    // -- Picking --

    int ViewportEditor::PickAtom(const ViewerContext &ctx, const ViewportView &view, const ImVec2 &point) const {
        const Molecule *molecule = ctx.renderer.GetMolecule();
        if (!molecule || !ctx.renderer.Style().showMolecule)
            return -1;
        int picked = -1;
        float nearest = FLT_MAX;
        for (size_t i = 0; i < molecule->GetNoAtoms(); i++) {
            ImVec2 screen;
            float depth;
            if (!view.Project(molecule->GetAtom(i).GetPos(), screen, &depth))
                continue;
            //A little larger than drawn, so small atoms (hydrogens) are easy to hit
            const float radius = std::max(ctx.renderer.AtomRadius(i) * view.PixelsPerBohr(depth), 5.0f) + 2.0f;
            const float dx = point.x - screen.x, dy = point.y - screen.y;
            if (dx * dx + dy * dy < radius * radius && depth < nearest) {
                picked = (int) i;
                nearest = depth;
            }
        }
        return picked;
    }

    std::optional<std::pair<size_t, size_t> > ViewportEditor::PickBond(const ViewerContext &ctx,
                                                                       const ViewportView &view,
                                                                       const ImVec2 &point) const {
        const Molecule *molecule = ctx.renderer.GetMolecule();
        if (!molecule || !ctx.renderer.Style().showMolecule ||
            ctx.renderer.Style().moleculeStyle != MoleculeStyle::BallStick)
            return std::nullopt;
        std::optional<std::pair<size_t, size_t> > picked;
        float nearest = FLT_MAX;
        for (const Chem::StructBond &bond: ctx.renderer.GetBonds()) {
            if (bond.a >= molecule->GetNoAtoms() || bond.b >= molecule->GetNoAtoms())
                continue;
            ImVec2 a, b;
            float da, db;
            if (!view.Project(molecule->GetAtom(bond.a).GetPos(), a, &da) ||
                !view.Project(molecule->GetAtom(bond.b).GetPos(), b, &db))
                continue;
            const float abx = b.x - a.x, aby = b.y - a.y;
            const float length2 = abx * abx + aby * aby;
            const float t = length2 > 1e-6f
                                ? std::clamp(((point.x - a.x) * abx + (point.y - a.y) * aby) / length2, 0.0f, 1.0f)
                                : 0.0f;
            const float dx = point.x - (a.x + t * abx), dy = point.y - (a.y + t * aby);
            const float depth = da + t * (db - da);
            const float width = std::max(BOND_RADIUS * 1.6f * view.PixelsPerBohr(depth), 4.0f);
            if (dx * dx + dy * dy < width * width && depth < nearest) {
                nearest = depth;
                picked = std::minmax(bond.a, bond.b);
            }
        }
        return picked;
    }

    Eigen::Vector3d ViewportEditor::PlacementPoint(const ViewportView &view, const ImVec2 &screen) const {
        ImVec2 centre;
        float ndc = 0.0f;
        if (!view.Project(view.cameraCentre, centre, nullptr, &ndc))
            return view.cameraCentre;
        return view.Unproject(screen, ndc);
    }

    // -- Mouse --

    bool ViewportEditor::HandleMouse(ViewerContext &ctx, const ViewportView &view, bool hovered, bool activated) {
        const ImGuiIO &io = ImGui::GetIO();
        mMouse = io.MousePos;
        MoleculeEditor &editor = ctx.editor;
        const Molecule *molecule = ctx.renderer.GetMolecule();
        const bool canEdit = editor.editMode && editor.CanEdit(ctx) && molecule &&
                             molecule->GetNoAtoms() == editor.GetStructure().NoAtoms();
        if (!canEdit) {
            mHoverAtom = -1;
            mHoverBond.reset();
            mGesture = Gesture::None;
            return false;
        }
        if (hovered || mGesture != Gesture::None) {
            mHoverAtom = PickAtom(ctx, view, mMouse);
            mHoverBond = mHoverAtom < 0 ? PickBond(ctx, view, mMouse) : std::nullopt;
        } else {
            mHoverAtom = -1;
            mHoverBond.reset();
        }

        //Alt + drag is the force field's (moving one atom while the others relax)
        if (activated && !io.KeyAlt) {
            if (ImGui::IsMouseClicked(ImGuiMouseButton_Left))
                mButton = ImGuiMouseButton_Left;
            else if (ImGui::IsMouseClicked(ImGuiMouseButton_Right))
                mButton = ImGuiMouseButton_Right;
            else {
                mButton = ImGuiMouseButton_Middle;
                mGesture = Gesture::Camera;
                return false;
            }
            mPress = mLast = mMouse;
            mPressAtom = mHoverAtom;
            mPressBond = mHoverBond;
            mGesture = Gesture::Pending;
            mShift = io.KeyShift;
            mToggle = io.KeyCtrl || io.KeySuper;
        }
        if (mGesture == Gesture::None)
            return false;

        if (!ImGui::IsMouseDown(mButton)) {
            const Gesture gesture = mGesture;
            mGesture = Gesture::None;
            if (gesture == Gesture::Pending)
                Click(ctx, view, mButton);
            else if (gesture != Gesture::Camera)
                Release(ctx, view, gesture);
            return gesture != Gesture::Camera;
        }

        if (mGesture == Gesture::Pending) {
            const float dx = mMouse.x - mPress.x, dy = mMouse.y - mPress.y;
            if (dx * dx + dy * dy > DRAG_THRESHOLD * DRAG_THRESHOLD) {
                Gesture next = Gesture::Camera;
                if (mButton == ImGuiMouseButton_Left) {
                    switch (editor.tool) {
                        case EditTool::Draw:
                            if (mPressAtom >= 0)
                                next = Gesture::Bond;
                            break;
                        case EditTool::Select:
                            if (mPressAtom >= 0) {
                                if (!editor.IsSelected((size_t) mPressAtom))
                                    editor.SelectAtom((size_t) mPressAtom, mShift);
                                next = Gesture::Move;
                            } else if (mShift)
                                next = Gesture::Box;
                            break;
                        case EditTool::Move:
                            if (mPressAtom >= 0)
                                next = mShift ? Gesture::Rotate : Gesture::Move;
                            break;
                        default:
                            break;
                    }
                }
                if (next == Gesture::Move || next == Gesture::Rotate) {
                    const Chem::Structure &s = editor.GetStructure();
                    //The selection if the atom is in it, else (moving) the whole fragment of the atom
                    if (editor.IsSelected((size_t) mPressAtom))
                        mMoving = editor.SelectedAtoms();
                    else if (editor.tool == EditTool::Move)
                        mMoving = Fragment(s, (size_t) mPressAtom);
                    else
                        mMoving = {(size_t) mPressAtom};
                    ImVec2 screen;
                    if (!view.Project(s.Atom((size_t) mPressAtom).position, screen, nullptr, &mMoveDepth))
                        next = Gesture::Camera;
                    mDragId++;
                }
                mGesture = next;
            }
        }
        if (mGesture == Gesture::Move || mGesture == Gesture::Rotate)
            DragAtoms(ctx, view);
        mLast = mMouse;
        return mGesture != Gesture::Camera;
    }

    void ViewportEditor::DragAtoms(ViewerContext &ctx, const ViewportView &view) {
        if (mMouse.x == mLast.x && mMouse.y == mLast.y)
            return;
        Chem::Structure s = ctx.editor.GetStructure();
        if (mGesture == Gesture::Move) {
            const Eigen::Vector3d delta = view.Unproject(mMouse, mMoveDepth) - view.Unproject(mLast, mMoveDepth);
            if (!delta.allFinite())
                return;
            s.Translate(mMoving, delta);
            ctx.editor.Commit(ctx, std::move(s), "Move atoms", "move" + std::to_string(mDragId));
            return;
        }
        //Rotate about the view direction through the centre of the atoms, as the mouse turns about it
        const Eigen::Vector3d centre = s.Centroid(mMoving);
        ImVec2 c;
        if (!view.Project(centre, c))
            return;
        const double before = std::atan2(mLast.y - c.y, mLast.x - c.x);
        const double after = std::atan2(mMouse.y - c.y, mMouse.x - c.x);
        //The screen's y points down, so a turn that looks anticlockwise is a negative angle here
        s.Rotate(mMoving, centre, view.towardsCamera, -(after - before));
        ctx.editor.Commit(ctx, std::move(s), "Rotate atoms", "move" + std::to_string(mDragId));
    }

    void ViewportEditor::Click(ViewerContext &ctx, const ViewportView &view, int button) {
        MoleculeEditor &editor = ctx.editor;
        const MoleculeEditor::Options &options = editor.options;
        Chem::Structure s = editor.GetStructure();
        const bool hydrogens = options.autoHydrogens;

        //Right click deletes, with the draw and erase tools
        if (button == ImGuiMouseButton_Right) {
            if (editor.tool != EditTool::Draw && editor.tool != EditTool::Erase)
                return;
            if (mPressAtom >= 0) {
                RemoveAtom(s, (size_t) mPressAtom, hydrogens);
                editor.ClearSelection();
                editor.Commit(ctx, std::move(s), "Delete atom");
            } else if (mPressBond) {
                s.RemoveBond(mPressBond->first, mPressBond->second);
                if (hydrogens)
                    Chem::AdjustHydrogens(s, {mPressBond->first, mPressBond->second});
                editor.ClearSelection();
                editor.Commit(ctx, std::move(s), "Delete bond");
            }
            return;
        }

        switch (editor.tool) {
            case EditTool::Draw: {
                if (mPressAtom >= 0) {
                    const size_t a = (size_t) mPressAtom;
                    if (s.Atom(a).Z != options.element) {
                        s.SetElement(a, options.element);
                        if (hydrogens && options.element != 1)
                            Chem::AdjustHydrogens(s, {a});
                        editor.ClearSelection();
                        editor.Commit(ctx, std::move(s), "Change to " + Chem::ZToSymbol(options.element));
                    } else if (s.Atom(a).Z != 1) {
                        const size_t added = Chem::AddBondedAtom(s, a, options.element, options.bondOrder,
                                                                 hydrogens);
                        if (hydrogens) {
                            //The new atom has the last index, and AdjustHydrogens keeps the heavy atoms' order
                            const std::vector<size_t> map = Chem::AdjustHydrogens(s, {a, added});
                            (void) map;
                        }
                        editor.ClearSelection();
                        editor.Commit(ctx, std::move(s), "Add " + Chem::ZToSymbol(options.element));
                    }
                } else if (mPressBond) {
                    const auto [a, b] = *mPressBond;
                    const Chem::BondOrder current = s.Bonds()[*s.FindBond(a, b)].order;
                    Chem::BondOrder order = options.bondOrder;
                    //Clicking a bond of the chosen order cycles it single, double, triple
                    if (current == options.bondOrder)
                        order = current == Chem::BondOrder::Single
                                    ? Chem::BondOrder::Double
                                    : current == Chem::BondOrder::Double
                                          ? Chem::BondOrder::Triple
                                          : Chem::BondOrder::Single;
                    s.SetBond(a, b, order);
                    if (hydrogens)
                        Chem::AdjustHydrogens(s, {a, b});
                    editor.ClearSelection();
                    editor.Commit(ctx, std::move(s), std::string("Make a ") + OrderName(order) + " bond");
                } else {
                    const size_t added = s.AddAtom(options.element, PlacementPoint(view, mPress));
                    if (hydrogens)
                        Chem::AddHydrogens(s, {added});
                    editor.Commit(ctx, std::move(s), "Add " + Chem::ZToSymbol(options.element));
                }
                break;
            }
            case EditTool::Select:
            case EditTool::Move:
                if (mPressAtom >= 0)
                    editor.SelectAtom((size_t) mPressAtom, mShift, mToggle);
                else if (mPressBond)
                    editor.SelectBond(mPressBond->first, mPressBond->second, mShift || mToggle);
                else if (!mShift && !mToggle)
                    editor.ClearSelection();
                break;
            case EditTool::Fragment: {
                const Chem::Fragment *fragment = Chem::FindFragment(options.fragment);
                if (!fragment) {
                    editor.SetError("Choose a fragment in the Builder panel.");
                    return;
                }
                if (mPressAtom >= 0) {
                    const size_t a = (size_t) mPressAtom;
                    if (s.Atom(a).Z == 1 && s.Neighbours(a).size() == 1) {
                        //Clicking a hydrogen attaches in its place
                        const size_t parent = s.Neighbours(a).front();
                        Chem::AttachFragment(s, parent, *fragment);
                    } else {
                        Chem::AttachFragment(s, a, *fragment);
                        if (hydrogens)
                            Chem::AdjustHydrogens(s, {a});
                    }
                    editor.Commit(ctx, std::move(s), "Attach " + fragment->name);
                } else if (!mPressBond) {
                    Chem::PlaceFragment(s, *fragment, PlacementPoint(view, mPress));
                    editor.Commit(ctx, std::move(s), "Add " + fragment->name);
                }
                break;
            }
            case EditTool::Erase:
                if (mPressAtom >= 0) {
                    RemoveAtom(s, (size_t) mPressAtom, hydrogens);
                    editor.ClearSelection();
                    editor.Commit(ctx, std::move(s), "Delete atom");
                } else if (mPressBond) {
                    s.RemoveBond(mPressBond->first, mPressBond->second);
                    if (hydrogens)
                        Chem::AdjustHydrogens(s, {mPressBond->first, mPressBond->second});
                    editor.ClearSelection();
                    editor.Commit(ctx, std::move(s), "Delete bond");
                }
                break;
        }
    }

    void ViewportEditor::Release(ViewerContext &ctx, const ViewportView &view, Gesture gesture) {
        MoleculeEditor &editor = ctx.editor;
        if (gesture == Gesture::Bond && mPressAtom >= 0) {
            //A bond drawn from the atom pressed
            Chem::Structure s = editor.GetStructure();
            const size_t a = (size_t) mPressAtom;
            const int target = PickAtom(ctx, view, mMouse);
            const MoleculeEditor::Options &options = editor.options;
            size_t b;
            std::string label;
            if (target >= 0 && (size_t) target != a) {
                b = (size_t) target;
                s.SetBond(a, b, options.bondOrder);
                label = std::string("Bond (") + OrderName(options.bondOrder) + ")";
            } else if (target < 0) {
                float ndc = 0.0f;
                ImVec2 screen;
                if (!view.Project(s.Atom(a).position, screen, nullptr, &ndc))
                    return;
                b = s.AddAtom(options.element, view.Unproject(mMouse, ndc));
                s.SetBond(a, b, options.bondOrder);
                label = "Add " + Chem::ZToSymbol(options.element);
            } else
                return;
            if (options.autoHydrogens) {
                std::vector<size_t> adjust;
                for (const size_t x: {a, b})
                    if (s.Atom(x).Z != 1)
                        adjust.push_back(x);
                Chem::AdjustHydrogens(s, adjust);
            }
            editor.ClearSelection();
            editor.Commit(ctx, std::move(s), label);
            return;
        }
        if (gesture == Gesture::Box) {
            //The atoms in the box
            const Molecule *molecule = ctx.renderer.GetMolecule();
            if (!molecule)
                return;
            const ImVec2 lo{std::min(mPress.x, mMouse.x), std::min(mPress.y, mMouse.y)};
            const ImVec2 hi{std::max(mPress.x, mMouse.x), std::max(mPress.y, mMouse.y)};
            std::vector<size_t> inside;
            for (size_t i = 0; i < molecule->GetNoAtoms(); i++) {
                ImVec2 screen;
                if (view.Project(molecule->GetAtom(i).GetPos(), screen) && screen.x >= lo.x && screen.x <= hi.x &&
                    screen.y >= lo.y && screen.y <= hi.y)
                    inside.push_back(i);
            }
            editor.SelectAtoms(inside, true);
        }
    }

    // -- Keys --

    void ViewportEditor::HandleKeys(ViewerContext &ctx, bool viewportHovered) {
        const ImGuiIO &io = ImGui::GetIO();
        if (io.WantTextInput || ImGui::IsPopupOpen(nullptr, ImGuiPopupFlags_AnyPopupId))
            return;
        MoleculeEditor &editor = ctx.editor;
        if (ctx.session.IsRunning())
            return;
        //ImGuiMod_Ctrl is the command key on macOS
        if (ImGui::IsKeyChordPressed(ImGuiMod_Ctrl | ImGuiKey_Z))
            editor.Undo(ctx);
        if (ImGui::IsKeyChordPressed(ImGuiMod_Ctrl | ImGuiMod_Shift | ImGuiKey_Z) ||
            ImGui::IsKeyChordPressed(ImGuiMod_Ctrl | ImGuiKey_Y))
            editor.Redo(ctx);
        if (!viewportHovered)
            return;
        if (ImGui::IsKeyPressed(ImGuiKey_E, false) && !io.KeyCtrl && !io.KeySuper && !io.KeyAlt && mHoverAtom < 0) {
            editor.editMode = !editor.editMode;
            return;
        }
        if (!editor.editMode || !editor.CanEdit(ctx))
            return;
        const bool plain = !io.KeyCtrl && !io.KeySuper && !io.KeyAlt;

        if (ImGui::IsKeyChordPressed(ImGuiMod_Ctrl | ImGuiKey_A))
            editor.SelectAll();
        if (ImGui::IsKeyPressed(ImGuiKey_Escape, false)) {
            if (IsBusy())
                mGesture = Gesture::None;
            else
                editor.ClearSelection();
        }
        if (plain && (ImGui::IsKeyPressed(ImGuiKey_Delete, false) || ImGui::IsKeyPressed(ImGuiKey_Backspace, false))) {
            if (editor.HasSelection())
                editor.DeleteSelection(ctx);
            else if (mHoverAtom >= 0) {
                Chem::Structure s = editor.GetStructure();
                RemoveAtom(s, (size_t) mHoverAtom, editor.options.autoHydrogens);
                editor.Commit(ctx, std::move(s), "Delete atom");
                mHoverAtom = -1;
            } else if (mHoverBond) {
                Chem::Structure s = editor.GetStructure();
                s.RemoveBond(mHoverBond->first, mHoverBond->second);
                if (editor.options.autoHydrogens)
                    Chem::AdjustHydrogens(s, {mHoverBond->first, mHoverBond->second});
                editor.Commit(ctx, std::move(s), "Delete bond");
                mHoverBond.reset();
            }
            return;
        }
        if (!plain)
            return;

        //1-4: the bond order to draw, and of the bond under the mouse
        constexpr std::pair<ImGuiKey, Chem::BondOrder> ORDER_KEYS[] = {
            {ImGuiKey_1, Chem::BondOrder::Single}, {ImGuiKey_2, Chem::BondOrder::Double},
            {ImGuiKey_3, Chem::BondOrder::Triple}, {ImGuiKey_4, Chem::BondOrder::Aromatic},
        };
        for (const auto &[key, order]: ORDER_KEYS)
            if (ImGui::IsKeyPressed(key, false)) {
                editor.options.bondOrder = order;
                if (mHoverBond) {
                    Chem::Structure s = editor.GetStructure();
                    s.SetBond(mHoverBond->first, mHoverBond->second, order);
                    if (editor.options.autoHydrogens)
                        Chem::AdjustHydrogens(s, {mHoverBond->first, mHoverBond->second});
                    editor.Commit(ctx, std::move(s), std::string("Make a ") + OrderName(order) + " bond");
                    mHoverBond.reset();
                }
            }

        if (mHoverAtom >= 0) {
            //An element key changes the atom under the mouse
            for (const ElementKey &e: ELEMENT_KEYS)
                if (ImGui::IsKeyPressed(e.key, false)) {
                    Chem::Structure s = editor.GetStructure();
                    const size_t a = (size_t) mHoverAtom;
                    if (s.Atom(a).Z == e.Z)
                        return;
                    s.SetElement(a, e.Z);
                    std::vector<size_t> map;
                    if (editor.options.autoHydrogens && e.Z != 1)
                        map = Chem::AdjustHydrogens(s, {a});
                    editor.ClearSelection();
                    editor.Commit(ctx, std::move(s), "Change to " + Chem::ZToSymbol(e.Z));
                    mHoverAtom = -1;
                    return;
                }
            return;
        }
        constexpr std::pair<ImGuiKey, EditTool> TOOL_KEYS[] = {
            {ImGuiKey_D, EditTool::Draw}, {ImGuiKey_S, EditTool::Select}, {ImGuiKey_M, EditTool::Move},
            {ImGuiKey_G, EditTool::Fragment}, {ImGuiKey_X, EditTool::Erase},
        };
        for (const auto &[key, tool]: TOOL_KEYS)
            if (ImGui::IsKeyPressed(key, false))
                editor.tool = tool;
    }

    // -- Drawing --

    void ViewportEditor::UpdateHighlights(ViewerContext &ctx) const {
        const MoleculeEditor &editor = ctx.editor;
        const Molecule *molecule = ctx.renderer.GetMolecule();
        if (!molecule || !editor.editMode || !editor.IsSynced(ctx.session)) {
            ctx.renderer.SetHighlights({}, {});
            return;
        }
        std::vector<uint8_t> atoms(molecule->GetNoAtoms(), 0);
        for (const size_t a: editor.SelectedAtoms())
            if (a < atoms.size())
                atoms[a] = 2;
        if (mHoverAtom >= 0 && (size_t) mHoverAtom < atoms.size() && atoms[mHoverAtom] == 0)
            atoms[mHoverAtom] = 1;
        std::vector<std::pair<size_t, size_t> > bonds = editor.SelectedBonds();
        if (mHoverBond)
            bonds.push_back(*mHoverBond);
        ctx.renderer.SetHighlights(std::move(atoms), std::move(bonds));
    }

    const char *ViewportEditor::AtomHint(const ViewerContext &ctx) const {
        switch (ctx.editor.tool) {
            case EditTool::Draw:
                return "Click: add a bonded atom of the element chosen, or change this atom to it\n"
                        "Drag to another atom or empty space: draw a bond\n"
                        "Right click or Delete: delete it\n"
                        "Type H C N O F P S B I K (L = Cl, R = Br) to change its element";
            case EditTool::Select:
                return "Click: select (Shift adds, Ctrl/Cmd toggles); drag: move the selection";
            case EditTool::Move:
                return "Drag: move the selection or this fragment; Shift + drag: rotate it";
            case EditTool::Fragment:
                return "Click: attach the fragment chosen in the Builder panel";
            case EditTool::Erase:
                return "Click: delete it";
        }
        return "";
    }

    void ViewportEditor::DrawOverlay(ViewerContext &ctx, const ViewportView &view, ImDrawList *drawList) {
        const MoleculeEditor &editor = ctx.editor;
        if (!editor.editMode)
            return;
        const Chem::Structure &s = editor.GetStructure();
        const bool synced = editor.IsSynced(ctx.session) && ctx.renderer.GetMolecule() &&
                            ctx.renderer.GetMolecule()->GetNoAtoms() == s.NoAtoms();
        const float font = ImGui::GetFontSize();

        // -- What the tool will do --
        {
            std::string text = std::string("Editing: ") + EditToolName(editor.tool);
            if (editor.tool == EditTool::Draw)
                text += fmt::format("  {}  {} bonds", Chem::ZToSymbol(editor.options.element),
                                    OrderName(editor.options.bondOrder));
            if (editor.tool == EditTool::Fragment)
                text += "  " + editor.options.fragment;
            if (editor.options.autoHydrogens && (editor.tool == EditTool::Draw || editor.tool == EditTool::Fragment))
                text += "  (hydrogens filled)";
            if (ctx.session.IsRunning())
                text = "Editing is paused while a calculation runs";
            const ImVec2 size = ImGui::CalcTextSize(text.c_str());
            const ImVec2 at{view.origin.x + (view.size.x - size.x) * 0.5f, view.origin.y + font * 2.6f};
            drawList->AddRectFilled({at.x - 8, at.y - 3}, {at.x + size.x + 8, at.y + size.y + 3},
                                    IM_COL32(0, 0, 0, 150), 4.0f);
            drawList->AddText(at, AccentColour(), text.c_str());
        }
        if (!synced)
            return;

        auto AtomScreen = [&](size_t a, ImVec2 &screen, float &radius) {
            float depth;
            if (!view.Project(s.Atom(a).position, screen, &depth))
                return false;
            radius = ctx.renderer.AtomRadius(a) * view.PixelsPerBohr(depth);
            return true;
        };

        // -- The selection --
        for (size_t k = 0; k < editor.SelectedAtoms().size(); k++) {
            const size_t a = editor.SelectedAtoms()[k];
            ImVec2 c;
            float r;
            if (a < s.NoAtoms() && AtomScreen(a, c, r))
                drawList->AddCircle(c, r + 3.0f, AccentColour(), 0, 2.0f);
        }

        // -- Measurements of 2, 3 or 4 selected atoms, in the order chosen --
        const std::vector<size_t> &sel = editor.SelectedAtoms();
        if (sel.size() >= 2 && sel.size() <= 4 && std::ranges::all_of(sel, [&](size_t a) { return a < s.NoAtoms(); })) {
            std::string text;
            if (sel.size() == 2)
                text = fmt::format("{:.4f} Å", s.Distance(sel[0], sel[1]) / ANGSTROM_2_BOHR);
            else if (sel.size() == 3)
                text = fmt::format("{:.2f}°", s.Angle(sel[0], sel[1], sel[2]) / DEG);
            else
                text = fmt::format("dihedral {:.2f}°", s.Dihedral(sel[0], sel[1], sel[2], sel[3]) / DEG);
            ImVec2 sum{0, 0};
            int count = 0;
            for (size_t k = 0; k + 1 < sel.size(); k++) {
                ImVec2 a, b;
                float ra, rb;
                if (AtomScreen(sel[k], a, ra) && AtomScreen(sel[k + 1], b, rb)) {
                    drawList->AddLine(a, b, AccentColour(0.8f), 1.5f);
                    sum.x += a.x + b.x;
                    sum.y += a.y + b.y;
                    count += 2;
                }
            }
            if (count > 0) {
                const ImVec2 size = ImGui::CalcTextSize(text.c_str());
                const ImVec2 at{sum.x / count - size.x * 0.5f, sum.y / count - size.y - 6.0f};
                drawList->AddRectFilled({at.x - 4, at.y - 2}, {at.x + size.x + 4, at.y + size.y + 2},
                                        IM_COL32(0, 0, 0, 170), 3.0f);
                drawList->AddText(at, IM_COL32(255, 255, 255, 240), text.c_str());
            }
        }

        // -- A bond being drawn --
        if (mGesture == Gesture::Bond && mPressAtom >= 0 && (size_t) mPressAtom < s.NoAtoms()) {
            ImVec2 from;
            float r;
            if (AtomScreen((size_t) mPressAtom, from, r)) {
                ImVec2 to = mMouse;
                ImVec2 target;
                float targetRadius;
                const bool onAtom = mHoverAtom >= 0 && mHoverAtom != mPressAtom &&
                                    AtomScreen((size_t) mHoverAtom, target, targetRadius);
                if (onAtom)
                    to = target;
                drawList->AddLine(from, to, AccentColour(), 3.0f);
                if (onAtom)
                    drawList->AddCircle(target, targetRadius + 3.0f, AccentColour(), 0, 2.5f);
                else {
                    //The atom that will be added
                    const std::string &symbol = Chem::ZToSymbol(editor.options.element);
                    drawList->AddCircleFilled(to, std::max(r, 8.0f), AccentColour(0.35f));
                    const ImVec2 size = ImGui::CalcTextSize(symbol.c_str());
                    drawList->AddText({to.x - size.x * 0.5f, to.y - size.y * 0.5f}, IM_COL32(255, 255, 255, 240),
                                      symbol.c_str());
                }
            }
        }

        // -- The box being selected --
        if (mGesture == Gesture::Box) {
            const ImVec2 lo{std::min(mPress.x, mMouse.x), std::min(mPress.y, mMouse.y)};
            const ImVec2 hi{std::max(mPress.x, mMouse.x), std::max(mPress.y, mMouse.y)};
            drawList->AddRectFilled(lo, hi, AccentColour(0.15f));
            drawList->AddRect(lo, hi, AccentColour(0.9f), 0.0f, 0, 1.5f);
        }

        // -- Next to the mouse over empty space: what a click adds --
        const bool overViewport = mMouse.x >= view.origin.x && mMouse.y >= view.origin.y &&
                                  mMouse.x <= view.origin.x + view.size.x && mMouse.y <= view.origin.y + view.size.y;
        if (overViewport && mGesture == Gesture::None && mHoverAtom < 0 && !mHoverBond &&
            ImGui::IsWindowHovered(ImGuiHoveredFlags_AllowWhenBlockedByActiveItem)) {
            std::string hint;
            if (editor.tool == EditTool::Draw)
                hint = "+" + Chem::ZToSymbol(editor.options.element);
            else if (editor.tool == EditTool::Fragment)
                hint = "+" + editor.options.fragment;
            if (!hint.empty())
                drawList->AddText({mMouse.x + 14.0f, mMouse.y + 10.0f}, AccentColour(), hint.c_str());
        }
    }
}
