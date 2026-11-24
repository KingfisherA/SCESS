#pragma once
//
#include <glm/mat4x4.hpp>
//
#include "Dahlia/Graphics/GraphicsTypes.h"
#include "Dahlia/Layers/Layer.h"
//
#include "Viewer/GUI/Panels/Panels.h"
#include "Viewer/Scene/OrbitalSurface.h"
#include "Viewer/Scene/SceneRenderer.h"
#include "Viewer/Session/CalculationSession.h"
#include "Viewer/Session/ForceFieldTool.h"
#include "Viewer/Session/MoleculeEditor.h"

namespace DH {
    class Camera3D;
    class CommandList;
}

namespace SCESS::Viewer {
    //
    //
    //Owns the calculation session, the scene and the panels. The application owns the window, the camera, the menus
    //and the viewport.
    class CalculationLayer : public DH::Layer {
    public:
        //targetLayout: attachment formats of the framebuffer the scene is drawn into
        explicit CalculationLayer(const DH::RenderTargetLayout &targetLayout);
        ~CalculationLayer() override;

        void OnInit() override;
        void OnDestroy() override;
        void OnImGuiRender() override;
        void OnEvent(DH::Event &e) override;

        //Records the scene's draws. Must be called inside a render pass targeting a framebuffer with the layout
        //given to the constructor.
        void Render(DH::CommandList &cmd, const DH::Camera3D &cam, const glm::mat4 &projectionMatrix);

        [[nodiscard]] ViewerContext &Context() { return mContext; }
        [[nodiscard]] CalculationSession &Session() { return mSession; }
        [[nodiscard]] SceneRenderer &Renderer() { return mRenderer; }
        [[nodiscard]] MoleculeEditor &Editor() { return mEditor; }
        [[nodiscard]] ConsolePanel &Console() { return mConsolePanel; }

        //Docks the panels in the default layout at the start of the next frame
        void RequestDefaultLayout() { mBuildDefaultLayout = true; }

    private:
        void BuildDefaultLayout();

        CalculationSession mSession;
        SceneRenderer mRenderer;
        OrbitalSurface mSurface;
        ForceFieldTool mForceField;
        MoleculeEditor mEditor;
        ViewerContext mContext;

        MoleculePanel mMoleculePanel;
        BuilderPanel mBuilderPanel;
        SetupPanel mSetupPanel;
        ResultsPanel mResultsPanel;
        OrbitalsPanel mOrbitalsPanel;
        MonitorPanel mMonitorPanel;
        ConsolePanel mConsolePanel;

        bool mBuildDefaultLayout = false;
    };
    //
    //
}
