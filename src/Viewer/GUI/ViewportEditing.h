#pragma once
//
#include <optional>
#include <utility>
#include <Eigen/Core>
#include <glm/mat4x4.hpp>
#include <ImGui/imgui.h>

namespace SCESS::Viewer {
    struct ViewerContext;
    //
    //
    //The viewport's camera and place on the screen, for going between the scene (bohr) and the screen
    struct ViewportView {
        ImVec2 origin, size;
        glm::mat4 projection{1.0f}, view{1.0f};
        //The point the camera orbits, and its direction to the camera
        Eigen::Vector3d cameraCentre = Eigen::Vector3d::Zero();
        Eigen::Vector3d towardsCamera = Eigen::Vector3d::UnitZ();

        //The screen position of a point; depth gets its distance along the view (clip w) and ndc its normalised
        //device depth. False behind the camera.
        bool Project(const Eigen::Vector3d &p, ImVec2 &screen, float *depth = nullptr, float *ndc = nullptr) const;
        //The point under a screen position at a normalised device depth
        [[nodiscard]] Eigen::Vector3d Unproject(const ImVec2 &screen, float ndc) const;
        //Screen pixels per bohr at a depth
        [[nodiscard]] float PixelsPerBohr(float depth) const;
    };
    //
    //
    //The molecule editor's mouse and keyboard handling in the viewport and what it draws over the scene
    class ViewportEditor {
    public:
        /**
         * Handles the mouse over the viewport while the editor is in edit mode. Called right after the viewport's
         * input button, with its state.
         * @return Whether the editor has the mouse (so the camera should not move with it)
         */
        bool HandleMouse(ViewerContext &ctx, const ViewportView &view, bool hovered, bool activated);
        //The editor's keys: undo and redo anywhere, the rest with the viewport hovered
        void HandleKeys(ViewerContext &ctx, bool viewportHovered);
        //Selection rings, the bond being drawn, the box being selected, measurements and the tool's hint
        void DrawOverlay(ViewerContext &ctx, const ViewportView &view, ImDrawList *drawList);
        //Highlights the hovered and selected atoms and bonds in the scene (call once a frame)
        void UpdateHighlights(ViewerContext &ctx) const;

        [[nodiscard]] int HoveredAtom() const { return mHoverAtom; }
        //Whether a drag of the editor's is under way
        [[nodiscard]] bool IsBusy() const { return mGesture != Gesture::None && mGesture != Gesture::Camera; }
        //A tooltip for the atom under the mouse, describing what the tool does with it
        [[nodiscard]] const char *AtomHint(const ViewerContext &ctx) const;

    private:
        enum class Gesture {
            None,
            //Pressed, not yet moved far enough to be a drag
            Pending,
            //Dragging a new bond from an atom
            Bond,
            //Moving or rotating atoms
            Move,
            Rotate,
            //Selecting the atoms in a rectangle
            Box,
            //The camera has the drag
            Camera
        };

        int PickAtom(const ViewerContext &ctx, const ViewportView &view, const ImVec2 &point) const;
        std::optional<std::pair<size_t, size_t> > PickBond(const ViewerContext &ctx, const ViewportView &view,
                                                           const ImVec2 &point) const;
        //A click (press and release without moving) of a button
        void Click(ViewerContext &ctx, const ViewportView &view, int button);
        //The end of a drag
        void Release(ViewerContext &ctx, const ViewportView &view, Gesture gesture);
        //Moves the atoms being dragged to follow the mouse
        void DragAtoms(ViewerContext &ctx, const ViewportView &view);
        //Where a click on empty space puts an atom: under the mouse in the plane of the camera's centre
        [[nodiscard]] Eigen::Vector3d PlacementPoint(const ViewportView &view, const ImVec2 &screen) const;

        Gesture mGesture = Gesture::None;
        int mButton = 0;
        ImVec2 mPress{0.0f, 0.0f}, mLast{0.0f, 0.0f};
        int mPressAtom = -1;
        std::optional<std::pair<size_t, size_t> > mPressBond;
        //The atoms moved by a Move or Rotate drag, and the normalised device depth they move at
        std::vector<size_t> mMoving;
        float mMoveDepth = 0.0f;
        //Distinguishes the undo steps of separate drags
        int mDragId = 0;
        bool mShift = false, mToggle = false;

        int mHoverAtom = -1;
        std::optional<std::pair<size_t, size_t> > mHoverBond;
        ImVec2 mMouse{0.0f, 0.0f};
    };
    //
    //
}
