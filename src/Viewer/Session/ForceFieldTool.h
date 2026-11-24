#pragma once
//
#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <vector>
#include <Eigen/Core>
//
#include "Quantum/ForceField/Minimiser.h"
#include "Quantum/ForceField/UFF.h"
#include "Quantum/Molecule.h"

namespace SCESS::Viewer {
    class CalculationSession;
    //
    //
    //Relaxes the session's molecule with the UFF force field in real time: a few L-BFGS iterations every frame on
    //the UI thread (UFF costs microseconds for these molecules), so the atoms are seen to move. An atom may be dragged
    //meanwhile; it is held where it is put and the others relax around it.
    //
    //The tool works on the geometry it last gave the session. If the session's molecule is replaced by anything else
    //(another molecule, a quantum optimisation, a result's geometry) the tool lets go of it.
    class ForceFieldTool {
    public:
        struct Options {
            //L-BFGS iterations each frame while relaxing; 0 relaxes as far as a few milliseconds a frame allow
            int iterationsPerFrame = 2;
            //Relax the other atoms while one is dragged, and the whole molecule when it is let go
            bool relaxWhileDragging = true;
            ForceField::MinimiseSettings minimiser;
        };

        [[nodiscard]] Options &GetOptions() { return mOptions; }

        //Where the bonds come from: when this gives a topology for the molecule (the molecule editor's bonds) it is
        //used, otherwise the bonds are perceived from the distances
        std::function<std::optional<ForceField::Topology>(const Molecule &)> topologySource;
        //Atoms held where they are while relaxing (one flag per atom; empty for none)
        void SetPinnedAtoms(std::vector<bool> pinned);
        [[nodiscard]] const std::vector<bool> &PinnedAtoms() const { return mPinned; }

        //Starts relaxing the session's molecule. Its bonds and atom types are perceived when the tool first takes
        //the molecule and kept while it moves the atoms (so a dragged atom returns to its bonds); they are perceived
        //again once the molecule is replaced or reverted. Returns false (see GetError()) if UFF cannot describe the
        //molecule or a calculation is running.
        bool Relax(const CalculationSession &session);
        //Stops relaxing; the force field is kept for dragging
        void Stop();
        [[nodiscard]] bool IsRelaxing() const { return mRelaxing; }

        //Holds the atom at a position (bohr) until EndDrag(), relaxing the others if Options::relaxWhileDragging
        bool BeginDrag(const CalculationSession &session, size_t atom);
        void DragTo(const Eigen::Vector3d &position);
        void EndDrag();
        [[nodiscard]] std::optional<size_t> DraggedAtom() const { return mDragAtom; }

        //Called once a frame before the panels are drawn. Returns the new geometry when the atoms moved, for the
        //caller to give to the session and the renderer.
        std::shared_ptr<const Molecule> Update(const CalculationSession &session);

        //The geometry before this molecule was first relaxed or had an atom dragged, or null
        [[nodiscard]] std::shared_ptr<const Molecule> OriginalGeometry() const { return mOriginal; }
        //Lets go of the molecule (e.g. after going back to the original geometry)
        void Reset();

        // -- State of the force field, for the molecule panel --
        [[nodiscard]] bool HasForceField() const { return mUFF != nullptr; }
        [[nodiscard]] const ForceField::Minimiser *GetMinimiser() const { return mMinimiser.get(); }
        [[nodiscard]] const ForceField::UFF *GetUFF() const { return mUFF.get(); }
        //The parts of the energy at the current geometry
        [[nodiscard]] ForceField::UFFEnergy EnergyComponents() const;
        //UFF atom types of the session's molecule (perceived when it changes), or null if it has none
        [[nodiscard]] const std::vector<std::string> *AtomTypes(const CalculationSession &session);
        [[nodiscard]] const std::string &GetError() const { return mError; }
        void ClearError() { mError.clear(); }

    private:
        //Builds the force field for the session's molecule unless it is already the one worked on
        bool Attach(const CalculationSession &session);
        //Runs iterations for this frame; returns true if the atoms moved
        bool Iterate(int iterations, double seconds);

        Options mOptions;
        //The geometry last given to the session, and the coordinates the force field works on
        std::shared_ptr<const Molecule> mMolecule;
        Eigen::VectorXd mX;
        std::shared_ptr<const Molecule> mOriginal;
        std::unique_ptr<ForceField::UFF> mUFF;
        std::unique_ptr<ForceField::Minimiser> mMinimiser;
        bool mRelaxing = false;

        std::optional<size_t> mDragAtom;
        Eigen::Vector3d mDragTarget = Eigen::Vector3d::Zero();
        bool mDragMoved = false;

        std::vector<bool> mPinned;
        //The pinned atoms, if they are of the molecule worked on
        [[nodiscard]] std::vector<bool> Fixed() const;

        uint64_t mTypesVersion = ~0ull;
        std::vector<std::string> mTypes;
        std::string mError;
    };
    //
    //
}
