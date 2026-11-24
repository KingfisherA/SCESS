#include "MoleculeEditor.h"
//
#include <algorithm>
#include <ImGui/imgui.h>
//
#include "Quantum/ForceField/Minimiser.h"
#include "Quantum/Structure/Builder.h"
#include "Viewer/GUI/Panels/Panels.h"
#include "Viewer/Scene/SceneRenderer.h"
#include "Viewer/Session/CalculationSession.h"
#include "Viewer/Session/ForceFieldTool.h"

namespace SCESS::Viewer {
    namespace {
        //Undo steps kept
        constexpr size_t MAX_UNDO = 200;
        const std::string NO_LABEL;

        bool SameAtoms(const Chem::Structure &s, const Molecule &m) {
            if (s.NoAtoms() != m.GetNoAtoms())
                return false;
            for (size_t i = 0; i < s.NoAtoms(); i++)
                if (s.Atom(i).Z != m.GetAtom(i).GetCharge())
                    return false;
            return true;
        }
    }

    const char *EditToolName(EditTool tool) {
        switch (tool) {
            case EditTool::Draw: return "Draw";
            case EditTool::Select: return "Select";
            case EditTool::Move: return "Move";
            case EditTool::Fragment: return "Fragment";
            case EditTool::Erase: return "Erase";
        }
        return "";
    }

    bool MoleculeEditor::IsSynced(const CalculationSession &session) const {
        return mSynced && session.GetMoleculePtr() == mSynced;
    }

    bool MoleculeEditor::CanEdit(const ViewerContext &ctx) const {
        return !ctx.session.IsRunning() && IsSynced(ctx.session);
    }

    void MoleculeEditor::SetError(std::string message) {
        error = std::move(message);
        errorTime = ImGui::GetCurrentContext() ? ImGui::GetTime() : 0.0;
    }

    void MoleculeEditor::Push(Chem::Structure structure, const std::string &label, const std::string &coalesce) {
        const bool merge = !coalesce.empty() && coalesce == mCoalesce && !mUndo.empty();
        if (!merge) {
            mUndo.push_back({mStructure, label});
            if (mUndo.size() > MAX_UNDO)
                mUndo.erase(mUndo.begin());
        }
        mRedo.clear();
        mCoalesce = coalesce;
        mStructure = std::make_shared<const Chem::Structure>(std::move(structure));
    }

    void MoleculeEditor::Apply(ViewerContext &ctx, const std::string *name) {
        //The calculation's charge and multiplicity are its settings', so the molecule given to the session is
        //neutral (a structure's own charge could leave fewer than zero electrons while it is being drawn)
        Chem::Structure neutral = *mStructure;
        neutral.SetNetCharge(0);
        neutral.SetMultiplicity(0);
        auto molecule = std::make_shared<const Molecule>(neutral.ToMolecule());
        if (name)
            ctx.SetMolecule(molecule, *name, &mStructure->Bonds());
        else
            ctx.UpdateGeometry(molecule, &mStructure->Bonds());
        mSynced = ctx.session.GetMoleculePtr();
        Remap();
    }

    void MoleculeEditor::Commit(ViewerContext &ctx, Chem::Structure structure, const std::string &label,
                                const std::string &coalesce) {
        if (ctx.session.IsRunning()) {
            SetError("The molecule cannot be edited while a calculation is running.");
            return;
        }
        //Formal charges added or removed change the charge of the calculation as well
        const int chargeChange = structure.FormalChargeSum() - mStructure->FormalChargeSum();
        ctx.session.Settings().charge += chargeChange;
        Push(std::move(structure), label, coalesce);
        Apply(ctx);
        error.clear();
        if (options.relaxAfterEdits && mStructure->HasForceField() && !mStructure->Empty() && coalesce.empty()) {
            //The relaxation is undone with the edit
            mCoalesce = "relax";
            ctx.forceField.Relax(ctx.session);
        }
    }

    void MoleculeEditor::SetStructure(ViewerContext &ctx, Chem::Structure structure, const std::string &name) {
        if (ctx.session.IsRunning()) {
            SetError("The molecule cannot be changed while a calculation is running.");
            return;
        }
        ctx.session.Settings().charge = structure.NetCharge();
        ctx.session.Settings().multiplicity = structure.Multiplicity();
        ClearSelection();
        Push(std::move(structure), "Open " + name, {});
        Apply(ctx, &name);
        error.clear();
    }

    void MoleculeEditor::Sync(ViewerContext &ctx) {
        const std::shared_ptr<const Molecule> molecule = ctx.session.GetMoleculePtr();
        if (!molecule || molecule == mSynced || ctx.session.IsRunning())
            return;
        const bool first = !mSynced;
        mSynced = molecule;
        Chem::Structure structure;
        std::string label, coalesce;
        if (SameAtoms(*mStructure, *molecule)) {
            //A new geometry of the same atoms (the force field, an optimisation, a result's geometry): the bonds
            //are kept
            structure = *mStructure;
            structure.SetPositions(*molecule);
            const bool relaxing = ctx.forceField.HasForceField();
            label = relaxing ? "Relax (UFF)" : "New geometry";
            coalesce = relaxing ? "relax" : "";
        } else {
            structure = Chem::Structure::FromMolecule(*molecule);
            structure.SetNetCharge(ctx.session.Settings().charge);
            label = "Change molecule";
            ClearSelection();
        }
        if (first) {
            mStructure = std::make_shared<const Chem::Structure>(std::move(structure));
            mCoalesce.clear();
        } else
            Push(std::move(structure), label, coalesce);
        //The renderer draws the bonds (with their orders) of the structure
        ctx.renderer.SetMolecule(molecule, &mStructure->Bonds());
        Remap();
    }

    const std::string &MoleculeEditor::UndoLabel() const {
        return mUndo.empty() ? NO_LABEL : mUndo.back().label;
    }

    const std::string &MoleculeEditor::RedoLabel() const {
        return mRedo.empty() ? NO_LABEL : mRedo.back().label;
    }

    void MoleculeEditor::Undo(ViewerContext &ctx) {
        if (mUndo.empty() || ctx.session.IsRunning())
            return;
        ctx.forceField.Stop();
        const int before = mStructure->FormalChargeSum();
        mRedo.push_back({mStructure, mUndo.back().label});
        mStructure = mUndo.back().structure;
        mUndo.pop_back();
        mCoalesce.clear();
        ctx.session.Settings().charge += mStructure->FormalChargeSum() - before;
        Apply(ctx);
    }

    void MoleculeEditor::Redo(ViewerContext &ctx) {
        if (mRedo.empty() || ctx.session.IsRunning())
            return;
        ctx.forceField.Stop();
        const int before = mStructure->FormalChargeSum();
        mUndo.push_back({mStructure, mRedo.back().label});
        mStructure = mRedo.back().structure;
        mRedo.pop_back();
        mCoalesce.clear();
        ctx.session.Settings().charge += mStructure->FormalChargeSum() - before;
        Apply(ctx);
    }

    // -- Selection --

    bool MoleculeEditor::IsSelected(size_t atom) const {
        return std::ranges::find(mSelectedAtoms, atom) != mSelectedAtoms.end();
    }

    bool MoleculeEditor::IsBondSelected(size_t a, size_t b) const {
        return std::ranges::find(mSelectedBonds, std::pair<size_t, size_t>(std::minmax(a, b))) != mSelectedBonds.end();
    }

    void MoleculeEditor::SelectAtom(size_t atom, bool add, bool toggle) {
        if (!add && !toggle) {
            mSelectedAtoms.clear();
            mSelectedBonds.clear();
        }
        if (const auto it = std::ranges::find(mSelectedAtoms, atom); it != mSelectedAtoms.end()) {
            if (toggle)
                mSelectedAtoms.erase(it);
            return;
        }
        mSelectedAtoms.push_back(atom);
    }

    void MoleculeEditor::SelectBond(size_t a, size_t b, bool add) {
        if (!add) {
            mSelectedAtoms.clear();
            mSelectedBonds.clear();
        }
        const std::pair<size_t, size_t> key = std::minmax(a, b);
        if (std::ranges::find(mSelectedBonds, key) == mSelectedBonds.end())
            mSelectedBonds.push_back(key);
    }

    void MoleculeEditor::SelectAtoms(const std::vector<size_t> &atoms, bool add) {
        if (!add)
            ClearSelection();
        for (const size_t a: atoms)
            SelectAtom(a, true);
    }

    void MoleculeEditor::SelectAll() {
        ClearSelection();
        for (size_t a = 0; a < mStructure->NoAtoms(); a++)
            mSelectedAtoms.push_back(a);
    }

    void MoleculeEditor::ClearSelection() {
        mSelectedAtoms.clear();
        mSelectedBonds.clear();
    }

    void MoleculeEditor::Remap(const std::vector<size_t> *map) {
        const size_t n = mStructure->NoAtoms();
        auto New = [&](size_t a) { return map ? (a < map->size() ? (*map)[a] : SIZE_MAX) : a; };
        std::vector<size_t> atoms;
        for (const size_t a: mSelectedAtoms)
            if (const size_t b = New(a); b < n && std::ranges::find(atoms, b) == atoms.end())
                atoms.push_back(b);
        mSelectedAtoms = std::move(atoms);
        std::vector<std::pair<size_t, size_t> > bonds;
        for (const auto &[a, b]: mSelectedBonds) {
            const size_t na = New(a), nb = New(b);
            if (na < n && nb < n && mStructure->FindBond(na, nb))
                bonds.push_back(std::minmax(na, nb));
        }
        mSelectedBonds = std::move(bonds);
    }

    // -- Edits --

    void MoleculeEditor::DeleteSelection(ViewerContext &ctx) {
        if (!CanEdit(ctx) || !HasSelection())
            return;
        Chem::Structure s = *mStructure;
        for (const auto &[a, b]: mSelectedBonds)
            s.RemoveBond(a, b);
        //A deleted atom takes its hydrogens with it when they are kept filled
        std::vector<size_t> remove = mSelectedAtoms;
        std::vector<size_t> neighbours;
        for (const size_t a: mSelectedAtoms)
            for (const size_t b: s.Neighbours(a)) {
                if (options.autoHydrogens && s.Atom(b).Z == 1 && s.Neighbours(b).size() == 1)
                    remove.push_back(b);
                else if (!IsSelected(b))
                    neighbours.push_back(b);
            }
        for (const auto &[a, b]: mSelectedBonds)
            for (const size_t x: {a, b})
                if (!IsSelected(x))
                    neighbours.push_back(x);
        std::vector<size_t> map = s.RemoveAtoms(remove);
        if (options.autoHydrogens) {
            std::vector<size_t> adjust;
            for (const size_t b: neighbours)
                if (map[b] != SIZE_MAX)
                    adjust.push_back(map[b]);
            Chem::AdjustHydrogens(s, adjust);
        }
        const size_t count = mSelectedAtoms.size() + mSelectedBonds.size();
        ClearSelection();
        Commit(ctx, std::move(s), count == 1 ? "Delete" : "Delete " + std::to_string(count) + " items");
    }

    void MoleculeEditor::ChangeFormalCharge(ViewerContext &ctx, int delta) {
        if (!CanEdit(ctx) || mSelectedAtoms.empty())
            return;
        Chem::Structure s = *mStructure;
        for (const size_t a: mSelectedAtoms)
            s.SetFormalCharge(a, s.Atom(a).formalCharge + delta);
        std::vector<size_t> map;
        if (options.autoHydrogens) {
            map = Chem::AdjustHydrogens(s, mSelectedAtoms);
            std::vector<size_t> selection = mSelectedAtoms;
            Commit(ctx, std::move(s), delta > 0 ? "Raise charge" : "Lower charge");
            mSelectedAtoms = selection;
            Remap(&map);
            return;
        }
        Commit(ctx, std::move(s), delta > 0 ? "Raise charge" : "Lower charge");
    }

    void MoleculeEditor::AddHydrogens(ViewerContext &ctx) {
        if (!CanEdit(ctx))
            return;
        Chem::Structure s = *mStructure;
        const size_t added = Chem::AddHydrogens(s, mSelectedAtoms).size();
        if (added == 0) {
            SetError("Every valence is already filled.");
            return;
        }
        Commit(ctx, std::move(s), "Add " + std::to_string(added) + " hydrogens");
    }

    void MoleculeEditor::RemoveHydrogens(ViewerContext &ctx) {
        if (!CanEdit(ctx))
            return;
        Chem::Structure s = *mStructure;
        const std::vector<size_t> map = Chem::RemoveHydrogens(s, mSelectedAtoms);
        const size_t removed = mStructure->NoAtoms() - s.NoAtoms();
        if (removed == 0)
            return;
        const std::vector<size_t> selection = mSelectedAtoms;
        Commit(ctx, std::move(s), "Remove " + std::to_string(removed) + " hydrogens");
        mSelectedAtoms = selection;
        Remap(&map);
    }

    void MoleculeEditor::Clean(ViewerContext &ctx, bool selectionOnly) {
        if (!CanEdit(ctx) || mStructure->Empty())
            return;
        if (!mStructure->HasForceField()) {
            SetError("UFF has no parameters beyond xenon, so this molecule cannot be relaxed.");
            return;
        }
        if (selectionOnly && mSelectedAtoms.empty()) {
            SetError("Select the atoms to relax.");
            return;
        }
        try {
            std::vector<bool> fixed;
            if (selectionOnly) {
                fixed.assign(mStructure->NoAtoms(), true);
                for (const size_t a: mSelectedAtoms)
                    fixed[a] = false;
            }
            ctx.forceField.Stop();
            ForceField::MinimiseSettings settings = ctx.forceField.GetOptions().minimiser;
            settings.maxIterations = std::max(settings.maxIterations, 5000);
            const ForceField::MinimiseResult result =
                    ForceField::MinimiseUFF(mStructure->ToMolecule(), mStructure->ToTopology(), settings, fixed);
            Chem::Structure s = *mStructure;
            s.SetPositions(result.geometry);
            Commit(ctx, std::move(s), selectionOnly ? "Clean selection" : "Clean geometry");
            if (!result.Converged())
                SetError(std::string("The UFF relaxation stopped: ") + ForceField::MinimiseStatusName(result.status));
        } catch (const std::exception &e) {
            SetError(std::string("UFF cannot relax this molecule: ") + e.what());
        }
    }

    std::optional<ForceField::Topology> MoleculeEditor::TopologyFor(const Molecule &molecule) const {
        if (!SameAtoms(*mStructure, molecule) || !mStructure->HasForceField())
            return std::nullopt;
        try {
            return mStructure->ToTopology();
        } catch (const std::exception &) {
            return std::nullopt;
        }
    }

    Chem::Structure MoleculeEditor::StructureToSave(const CalculationSession &session) const {
        Chem::Structure s = *mStructure;
        s.SetNetCharge(session.Settings().charge);
        s.SetMultiplicity(session.Settings().multiplicity);
        if (s.Title().empty())
            s.SetTitle(session.GetMoleculeName());
        return s;
    }
}
