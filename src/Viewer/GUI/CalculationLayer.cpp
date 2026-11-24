#include "CalculationLayer.h"
//
#include <ImGui/imgui.h>
#include <ImGui/imgui_internal.h>
#include <implot.h>

namespace SCESS::Viewer {
    using namespace DH;

    CalculationLayer::CalculationLayer(const RenderTargetLayout &targetLayout) : Layer("Calculation Layer"),
        mRenderer(targetLayout), mContext{mSession, mRenderer, mSurface, mForceField, mEditor} {
        //The force field relaxes the bonds drawn in the editor rather than perceiving them
        mForceField.topologySource = [this](const Molecule &molecule) { return mEditor.TopologyFor(molecule); };
    }

    CalculationLayer::~CalculationLayer() = default;

    void CalculationLayer::OnInit() {
        ImPlot::CreateContext();
        mRenderer.Init();
    }

    void CalculationLayer::OnDestroy() {
        mSession.RequestStop();
        mSurface.Clear(mRenderer);
        mRenderer.Destroy();
        ImPlot::DestroyContext();
    }

    void CalculationLayer::OnEvent(Event &) {
    }

    void CalculationLayer::Render(CommandList &cmd, const Camera3D &cam, const glm::mat4 &projectionMatrix) {
        mRenderer.Render(cmd, cam, projectionMatrix);
    }

    void CalculationLayer::BuildDefaultLayout() {
        //The layer is drawn inside Dahlia's dockspace window, so this is the ID its DockSpace() uses
        const ImGuiID dockspace = ImGui::GetID("MyDockSpace");
        const ImGuiViewport *viewport = ImGui::GetMainViewport();

        ImGui::DockBuilderRemoveNode(dockspace);
        ImGui::DockBuilderAddNode(dockspace, ImGuiDockNodeFlags_DockSpace);
        ImGui::DockBuilderSetNodeSize(dockspace, viewport->WorkSize);

        ImGuiID centre = dockspace;
        ImGuiID left = ImGui::DockBuilderSplitNode(centre, ImGuiDir_Left, 0.24f, nullptr, &centre);
        ImGuiID right = ImGui::DockBuilderSplitNode(centre, ImGuiDir_Right, 0.30f, nullptr, &centre);
        const ImGuiID bottom = ImGui::DockBuilderSplitNode(centre, ImGuiDir_Down, 0.35f, nullptr, &centre);
        const ImGuiID leftBottom = ImGui::DockBuilderSplitNode(left, ImGuiDir_Down, 0.58f, nullptr, &left);
        const ImGuiID rightBottom = ImGui::DockBuilderSplitNode(right, ImGuiDir_Down, 0.42f, nullptr, &right);

        ImGui::DockBuilderDockWindow(PanelName::BUILDER, left);
        ImGui::DockBuilderDockWindow(PanelName::MOLECULE, left);
        ImGui::DockBuilderDockWindow(PanelName::SETUP, leftBottom);
        ImGui::DockBuilderDockWindow(PanelName::VIEWPORT, centre);
        //The last window docked in a node is its selected tab
        ImGui::DockBuilderDockWindow(PanelName::CONSOLE, bottom);
        ImGui::DockBuilderDockWindow(PanelName::RESULTS, bottom);
        ImGui::DockBuilderDockWindow(PanelName::ORBITALS, right);
        ImGui::DockBuilderDockWindow(PanelName::MONITOR, rightBottom);
        ImGui::DockBuilderFinish(dockspace);

        mContext.showMolecule = mContext.showSetup = mContext.showResults = mContext.showOrbitals =
                                mContext.showMonitor = mContext.showConsole = mContext.showBuilder = true;
    }

    void CalculationLayer::OnImGuiRender() {
        //Before any panel is begun this frame, so they are docked straight away
        if (mBuildDefaultLayout) {
            BuildDefaultLayout();
            mBuildDefaultLayout = false;
        }

        mSession.Update();
        //A geometry optimisation shows each geometry as it is reached
        if (const std::shared_ptr<const Molecule> geometry = mSession.TakeGeometryUpdate()) {
            mSurface.Clear(mRenderer);
            mRenderer.SetMolecule(geometry);
        }
        //The force field moves the atoms a little every frame while it relaxes them or one is dragged
        if (std::shared_ptr<const Molecule> geometry = mForceField.Update(mSession))
            mContext.UpdateGeometry(std::move(geometry));
        //The editor takes in the molecule changes made above (and by the panels last frame)
        mEditor.Sync(mContext);
        mSurface.Update(mRenderer);

        mMoleculePanel.Draw(mContext);
        mBuilderPanel.Draw(mContext);
        mSetupPanel.Draw(mContext);
        mResultsPanel.Draw(mContext);
        mOrbitalsPanel.Draw(mContext);
        mMonitorPanel.Draw(mContext);
        mConsolePanel.Draw(mContext);
    }
}
