#pragma once

#include "Dahlia/Application/GraphicsApp.h"
#include "Dahlia/Utilities/Memory.h"
#include "Dahlia/Scene/Camera3D.h"
#include "Viewer/GUI/ViewportEditing.h"

#include <string>

namespace DH {
    class Texture2D;
}

namespace SCESS::Viewer {
    class CalculationLayer;

    class Application : public DH::GraphicsApp {
    public:
        Application();
        ~Application() override = default;

        [[nodiscard]] static Application &Get() { return *sInstance; }

        [[nodiscard]] const DH::Camera3D &GetCamera() const { return mCam; }
        [[nodiscard]] DH::Camera3D &GetCamera() { return mCam; }

        void UpdateProjectionMatrix();
        [[nodiscard]] glm::mat4 &GetProjectionMatrix() { return mProjectionMatrix; }
        [[nodiscard]] const glm::mat4 &GetProjectionMatrix() const { return mProjectionMatrix; }

    private:
        void OnViewportResize() override;
        void OnRender(DH::CommandList &cmd) override;
        void OnImGuiRender() override;
        bool OnInit() override;
        void OnDestroy() override;

        void LoadSettings();
        void SaveSettings() const;

        void HandleShortcuts();
        void RenderMenuBar();
        void RenderViewportWindow();
        void RenderViewportOverlay(const ImVec2 &origin, const ImVec2 &size, bool hovered);
        void RenderStatusBar();
        void RenderAboutPopup();
        void RenderShortcutsPopup();

        //Points the camera at the whole molecule
        void FrameMolecule();
        //Starts or stops relaxing the geometry with the force field
        void ToggleRelax();
        //The atom drawn under a point of the viewport (nearest the camera), or -1; screen gets its centre
        int PickAtom(const ImVec2 &origin, const ImVec2 &size, const ImVec2 &point, ImVec2 *screen = nullptr) const;
        void OpenFile();
        //Saves the molecule (to its file, or one asked for when there is none or saveAs)
        void SaveMolecule(bool saveAs);
        void ExportResults();
        //The viewport's camera for the editor
        [[nodiscard]] ViewportView MakeView(const ImVec2 &origin, const ImVec2 &size) const;
        void SetStatus(const std::string &message);

        CalculationLayer *mCalcLayer = nullptr;

        DH::Camera3D mCam;
        static Application *sInstance;
        glm::mat4 mProjectionMatrix;

        sRef<DH::Texture2D> mAppIcon;

        bool mThemeApplied = false;
        bool mOpenAbout = false, mOpenShortcuts = false;
        //Shown on the first run only
        bool mFirstRun = true;
        //Mouse button dragging in the viewport, or -1
        int mViewportDragButton = -1;
        //An atom is being dragged (Alt + left drag), grabbed this far from its centre on the screen
        bool mDraggingAtom = false;
        ImVec2 mAtomGrabOffset{0.0f, 0.0f};
        bool mViewportHovered = false;
        //The molecule editor's handling of the viewport
        ViewportEditor mViewportEditor;
        //Errors of the menu actions, shown in the status bar
        std::string mStatusMessage;
        double mStatusMessageTime = 0.0;
    };
}
