#pragma once
//
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>
//
#include "Quantum/ForceField/UFF.h"
#include "Quantum/Molecule.h"
#include "Quantum/Structure/Structure.h"

namespace SCESS::Viewer {
    struct ViewerContext;
    class CalculationSession;
    //
    //
    enum class EditTool : int {
        //Click to place atoms and grow bonded ones, drag between atoms to bond them, click a bond for its order
        Draw,
        //Click or box select atoms and bonds; drag the selection
        Select,
        //Drag atoms (the selection, or the fragment of the atom) in the plane of the screen; Shift rotates
        Move,
        //Click an atom to attach the fragment chosen, or empty space to place it
        Fragment,
        //Click atoms and bonds to delete them
        Erase
    };
    const char *EditToolName(EditTool tool);
    //
    //
    /**
     * The molecule editor's model of the session's molecule: its atoms with their bonds (and bond orders) and formal
     * charges, the selection and the undo history.
     *
     * Every edit makes a new Structure, which is given to the session as a new Molecule (with the bonds for the
     * renderer). The session's molecule can also change elsewhere (an example or a result chosen, a geometry
     * optimisation, the force field relaxing it); Sync() takes those changes in: a new geometry of the same atoms
     * keeps the bonds, any other molecule has them perceived. Both kinds can be undone.
     */
    class MoleculeEditor {
    public:
        struct Options {
            //Keep every atom's valence filled with hydrogens while drawing
            bool autoHydrogens = true;
            //Relax the geometry with UFF after every edit
            bool relaxAfterEdits = false;
            //What the draw tool places and the fragment tool attaches
            int element = 6;
            Chem::BondOrder bondOrder = Chem::BondOrder::Single;
            std::string fragment = "Phenyl";
        };

        bool editMode = false;
        EditTool tool = EditTool::Draw;
        Options options;

        [[nodiscard]] const Chem::Structure &GetStructure() const { return *mStructure; }
        //Whether the structure is of the session's molecule (atom for atom), so edits can be made
        [[nodiscard]] bool IsSynced(const CalculationSession &session) const;
        //Whether edits can be made now (synced, no calculation running)
        [[nodiscard]] bool CanEdit(const ViewerContext &ctx) const;

        //Once a frame, before the panels: takes in changes of the session's molecule made elsewhere
        void Sync(ViewerContext &ctx);
        /**
         * Replaces the structure by an edited one: it can be undone (as `label`). Successive edits with the same
         * non-empty coalesce key (e.g. the frames of one drag) are undone together.
         */
        void Commit(ViewerContext &ctx, Chem::Structure structure, const std::string &label,
                    const std::string &coalesce = {});
        //A new molecule (opened from a file, or a new empty one): named, with its charge and multiplicity, and the
        //camera pointed at it
        void SetStructure(ViewerContext &ctx, Chem::Structure structure, const std::string &name);

        // -- Undo --
        [[nodiscard]] bool CanUndo() const { return !mUndo.empty(); }
        [[nodiscard]] bool CanRedo() const { return !mRedo.empty(); }
        [[nodiscard]] const std::string &UndoLabel() const;
        [[nodiscard]] const std::string &RedoLabel() const;
        void Undo(ViewerContext &ctx);
        void Redo(ViewerContext &ctx);

        // -- Selection (atoms in the order chosen, for measuring) --
        [[nodiscard]] const std::vector<size_t> &SelectedAtoms() const { return mSelectedAtoms; }
        [[nodiscard]] const std::vector<std::pair<size_t, size_t> > &SelectedBonds() const { return mSelectedBonds; }
        [[nodiscard]] bool IsSelected(size_t atom) const;
        [[nodiscard]] bool IsBondSelected(size_t a, size_t b) const;
        void SelectAtom(size_t atom, bool add, bool toggle = false);
        void SelectBond(size_t a, size_t b, bool add);
        void SelectAtoms(const std::vector<size_t> &atoms, bool add);
        void SelectAll();
        void ClearSelection();
        [[nodiscard]] bool HasSelection() const { return !mSelectedAtoms.empty() || !mSelectedBonds.empty(); }

        // -- Edits of the selection (or the whole molecule) --
        void DeleteSelection(ViewerContext &ctx);
        //Changes the formal charges of the selected atoms
        void ChangeFormalCharge(ViewerContext &ctx, int delta);
        //Fills (or removes) the hydrogens of the selected atoms, or of every atom with no selection
        void AddHydrogens(ViewerContext &ctx);
        void RemoveHydrogens(ViewerContext &ctx);
        //Relaxes the geometry with UFF and the drawn bonds: every atom, or only the selected ones (the others held)
        void Clean(ViewerContext &ctx, bool selectionOnly);

        //The UFF topology of the drawn bonds if the structure is of this molecule (for the force field tool)
        [[nodiscard]] std::optional<ForceField::Topology> TopologyFor(const Molecule &molecule) const;
        //The structure to save: with the charge and multiplicity of the calculation settings
        [[nodiscard]] Chem::Structure StructureToSave(const CalculationSession &session) const;

        //The last edit that could not be made, and when (ImGui time)
        std::string error;
        double errorTime = 0.0;
        void SetError(std::string message);

    private:
        struct Entry {
            std::shared_ptr<const Chem::Structure> structure;
            std::string label;
        };
        //Pushes the current structure onto the undo stack (unless coalesced) and makes `structure` current
        void Push(Chem::Structure structure, const std::string &label, const std::string &coalesce);
        //Gives the current structure to the session and the renderer
        void Apply(ViewerContext &ctx, const std::string *name = nullptr);
        //Keeps the selection to atoms that exist, renumbered by an old to new map if given
        void Remap(const std::vector<size_t> *map = nullptr);

        std::shared_ptr<const Chem::Structure> mStructure = std::make_shared<const Chem::Structure>();
        std::vector<Entry> mUndo, mRedo;
        std::string mCoalesce;
        //The session's molecule the structure is of
        std::shared_ptr<const Molecule> mSynced;
        std::vector<size_t> mSelectedAtoms;
        std::vector<std::pair<size_t, size_t> > mSelectedBonds;
    };
    //
    //
}
