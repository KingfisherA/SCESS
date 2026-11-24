#include "ForceFieldTool.h"
//
#include <chrono>
//
#include "Viewer/Session/CalculationSession.h"

namespace SCESS::Viewer {
    namespace {
        //Most time spent iterating in one frame, in seconds, when the iterations per frame are not limited and while
        //an atom is dragged
        constexpr double FRAME_BUDGET = 0.006;
        //Most iterations in a frame while an atom is dragged
        constexpr int DRAG_ITERATIONS = 50;
    }

    bool ForceFieldTool::Attach(const CalculationSession &session) {
        const std::shared_ptr<const Molecule> current = session.GetMoleculePtr();
        if (!current || session.IsRunning()) {
            mError = current ? "The geometry cannot be changed while a calculation is running." : "There is no molecule.";
            return false;
        }
        if (mUFF && current == mMolecule)
            return true;
        try {
            std::unique_ptr<ForceField::UFF> uff;
            if (topologySource)
                if (std::optional<ForceField::Topology> topology = topologySource(*current))
                    uff = std::make_unique<ForceField::UFF>(*current, std::move(*topology));
            if (!uff)
                uff = std::make_unique<ForceField::UFF>(*current);
            mX = ForceField::UFF::Coordinates(*current);
            mMinimiser = std::make_unique<ForceField::Minimiser>(
                [field = uff.get()](const Eigen::VectorXd &x, Eigen::VectorXd &gradient) {
                    return field->Energy(x, &gradient);
                }, mX, mOptions.minimiser);
            mUFF = std::move(uff);
            if (mPinned.size() == current->GetNoAtoms())
                mMinimiser->SetFixedAtoms(mPinned);
        } catch (const std::exception &e) {
            mError = std::string("UFF cannot describe this molecule: ") + e.what();
            Reset();
            return false;
        }
        if (current != mMolecule)
            mOriginal = current;
        mMolecule = current;
        mError.clear();
        return true;
    }

    bool ForceFieldTool::Relax(const CalculationSession &session) {
        //The bonds found when the force field first took this molecule are kept, so atoms dragged out of place
        //go back to them rather than bond to whatever they were left next to. A fresh minimiser takes the current
        //options.
        if (!Attach(session))
            return false;
        mMinimiser = std::make_unique<ForceField::Minimiser>(
            [field = mUFF.get()](const Eigen::VectorXd &x, Eigen::VectorXd &gradient) {
                return field->Energy(x, &gradient);
            }, mX, mOptions.minimiser);
        mMinimiser->SetFixedAtoms(Fixed());
        mRelaxing = mMinimiser->IsRunning();
        return true;
    }

    void ForceFieldTool::SetPinnedAtoms(std::vector<bool> pinned) {
        mPinned = std::move(pinned);
        if (mMinimiser && !mDragAtom)
            mMinimiser->SetFixedAtoms(Fixed());
    }

    std::vector<bool> ForceFieldTool::Fixed() const {
        if (!mMolecule || mPinned.size() != mMolecule->GetNoAtoms())
            return {};
        return mPinned;
    }

    void ForceFieldTool::Stop() {
        mRelaxing = false;
    }

    bool ForceFieldTool::BeginDrag(const CalculationSession &session, size_t atom) {
        if (!Attach(session) || atom >= mMolecule->GetNoAtoms())
            return false;
        mDragAtom = atom;
        mDragTarget = mX.segment<3>(3 * (Eigen::Index) atom);
        mDragMoved = false;
        std::vector<bool> fixed = Fixed();
        fixed.resize(mMolecule->GetNoAtoms(), false);
        fixed[atom] = true;
        mMinimiser->SetFixedAtoms(std::move(fixed));
        return true;
    }

    void ForceFieldTool::DragTo(const Eigen::Vector3d &position) {
        if (!mDragAtom || !position.allFinite())
            return;
        mDragTarget = position;
        mDragMoved = true;
    }

    void ForceFieldTool::EndDrag() {
        if (!mDragAtom)
            return;
        mDragAtom.reset();
        if (mMinimiser) {
            mMinimiser->SetFixedAtoms(Fixed());
            //Let the whole molecule settle around where the atom was put
            mRelaxing = mOptions.relaxWhileDragging && mMinimiser->IsRunning();
        }
    }

    void ForceFieldTool::Reset() {
        mMolecule.reset();
        mOriginal.reset();
        mUFF.reset();
        mMinimiser.reset();
        mRelaxing = false;
        mDragAtom.reset();
        mDragMoved = false;
    }

    bool ForceFieldTool::Iterate(int iterations, double seconds) {
        const auto start = std::chrono::steady_clock::now();
        bool moved = false;
        for (int i = 0; iterations <= 0 || i < iterations; i++) {
            moved = true;
            if (!mMinimiser->Step() ||
                std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() > seconds)
                break;
        }
        mX = mMinimiser->Coordinates();
        return moved;
    }

    std::shared_ptr<const Molecule> ForceFieldTool::Update(const CalculationSession &session) {
        //Let go if the molecule was replaced by anything else, or a calculation started (which may replace it)
        if (mMolecule && (session.GetMoleculePtr() != mMolecule || session.IsRunning())) {
            const bool running = session.IsRunning() && session.GetMoleculePtr() == mMolecule;
            mRelaxing = false;
            mDragAtom.reset();
            mUFF.reset();
            mMinimiser.reset();
            //The original geometry can still be gone back to once the calculation finishes on this geometry
            if (!running) {
                mMolecule.reset();
                mOriginal.reset();
            }
            return nullptr;
        }
        if (!mMinimiser)
            return nullptr;

        bool moved = false;
        if (mDragAtom) {
            if (mDragMoved) {
                mX.segment<3>(3 * (Eigen::Index) *mDragAtom) = mDragTarget;
                mMinimiser->SetCoordinates(mX, true);
                mDragMoved = false;
                moved = true;
            }
            if (mOptions.relaxWhileDragging && mMinimiser->IsRunning())
                moved |= Iterate(DRAG_ITERATIONS, FRAME_BUDGET);
        } else if (mRelaxing) {
            moved = Iterate(mOptions.iterationsPerFrame, FRAME_BUDGET);
            mRelaxing = mMinimiser->IsRunning();
        }
        if (!moved)
            return nullptr;

        mMolecule = std::make_shared<const Molecule>(ForceField::UFF::WithCoordinates(*mMolecule, mX));
        return mMolecule;
    }

    ForceField::UFFEnergy ForceFieldTool::EnergyComponents() const {
        ForceField::UFFEnergy components;
        if (mUFF)
            mUFF->Energy(mX, nullptr, &components);
        return components;
    }

    const std::vector<std::string> *ForceFieldTool::AtomTypes(const CalculationSession &session) {
        if (mUFF && session.GetMoleculePtr() == mMolecule)
            return &mUFF->GetTopology().types;
        const Molecule *molecule = session.GetMolecule();
        if (!molecule)
            return nullptr;
        if (mTypesVersion != session.GetMoleculeVersion()) {
            mTypesVersion = session.GetMoleculeVersion();
            try {
                std::optional<ForceField::Topology> topology;
                if (topologySource)
                    topology = topologySource(*molecule);
                mTypes = topology ? topology->types : ForceField::PerceiveTopology(*molecule).types;
            } catch (const std::exception &) {
                mTypes.clear();
            }
        }
        return mTypes.empty() ? nullptr : &mTypes;
    }
}
