#include "Viewer/Scene/OrbitalSurface.h"
#include<Quantum/Q_PCH.h>
#include "Viewer/Application/Application.h"
#include <ImGui/imgui.h>
#include <ImGui/imgui_internal.h>
#include <glm/gtc/matrix_transform.hpp>

#include "Dahlia/Events/KeyEvents.h"
#include "Dahlia/Events/MouseEvents.h"
#include "Dahlia/Platform/GPUContext.h"
#include "Dahlia/GUI/Display.h"
#include "Dahlia/Graphics/CommandList.h"
#include "Dahlia/Graphics/Texture.h"
#include "Dahlia/Graphics/Framebuffer.h"
#include "Dahlia/GUI/ImGuiLayer.h"
#include "Dahlia/Utilities/Assert.h"

#include "Viewer/GUI/CalculationLayer.h"
#include "Viewer/Session/MoleculeEditor.h"
#include "Viewer/GUI/ImSpinner.h"
#include "Viewer/GUI/Theme.h"
#include "Viewer/GUI/Widgets.h"
#include "Viewer/Scene/Elements.h"
#include "Viewer/Session/ForceFieldTool.h"
#include <boost/filesystem.hpp>
#include <cfloat>
#include <string_view>

#include "xc.h"
#include "Quantum/Integrals/IntegralsLibInt.h"
#include "Resources/AssetFolder.h"

#pragma region Entry Point

int main(int argc, char **argv) {
#ifdef PLATFORM_WIN
	SCESS::Console::SetHandle(GetStdHandle(STD_OUTPUT_HANDLE));
#endif // PLATFORM_WIN
    std::cout << "Schrodinger's Cat's Electronic System Solver\n    By Charlie Wheelwright (cspw2) \n    Meow!\n";

    std::cout << "---Libraries---\n";
    int vmajor, vminor, vmicro;
    xc_version(&vmajor, &vminor, &vmicro);
    printf("    Using LibXC Version: %i.%i.%i\n", vmajor, vminor, vmicro);

    using namespace SCESS;

    // Metal is the default on macOS, OpenGL 4.1 elsewhere. Override with --metal, --vulkan or --opengl.
#ifdef __APPLE__
    DH::GraphicsAPI api = DH::GraphicsAPI::Metal;
    uint32_t apiMajor = 0, apiMinor = 0;
#else
    DH::GraphicsAPI api = DH::GraphicsAPI::OpenGL;
    uint32_t apiMajor = 4, apiMinor = 1;
#endif
    for (int i = 1; i < argc; i++) {
        const std::string_view arg = argv[i];
        if (arg == "--metal") {
            api = DH::GraphicsAPI::Metal;
            apiMajor = 0;
            apiMinor = 0;
        } else if (arg == "--vulkan") {
            api = DH::GraphicsAPI::Vulkan;
            apiMajor = 1;
            apiMinor = 3;
        } else if (arg == "--opengl") {
            api = DH::GraphicsAPI::OpenGL;
            apiMajor = 4;
            apiMinor = 1;
        }
    }

    Viewer::Application app;

    //Initilise libint2
    Integrals::LibInt::InitLibInt();

    if (!Res::AssetsFolder::Get().Init() || !app.Init(api, apiMajor, apiMinor)) {
        std::cout << "Failed to initialise SCESS application. Program will now close. \n";
        std::cout << "Press any key to continue...\n";

        //Close connection to libint2
        Integrals::LibInt::CloseLibInt();

        std::cin.get();
        return 1;
    }

    app.Run();

    //Close connection to libint2
    Integrals::LibInt::CloseLibInt();

    return 0;
}

#pragma endregion

namespace SCESS::Viewer {
    using namespace DH;
    // Constants
    constexpr float FIELD_OF_VIEW = 45.0f;
    constexpr float NEAR_PLANE = 0.1f;
    constexpr float FAR_PLANE = 500.0f;
    //Bump when the panels change so the saved dock layout of an older version is replaced
    constexpr int LAYOUT_VERSION = 3;
    constexpr const char *SETTINGS_FILE = "viewer-settings.json";

#ifdef __APPLE__
    constexpr const char *SHORTCUT_OPEN = "Cmd+O";
    constexpr const char *SHORTCUT_SAVE = "Cmd+S";
    constexpr const char *SHORTCUT_SAVE_AS = "Cmd+Shift+S";
    constexpr const char *SHORTCUT_RUN = "Cmd+R";
    constexpr const char *SHORTCUT_RELAX = "Cmd+U";
    constexpr const char *SHORTCUT_UNDO = "Cmd+Z";
    constexpr const char *SHORTCUT_REDO = "Cmd+Shift+Z";
    constexpr const char *SHORTCUT_SELECT_ALL = "Cmd+A";
    constexpr const char *SHORTCUT_CLEAN = "Cmd+Shift+C";
#else
    constexpr const char *SHORTCUT_OPEN = "Ctrl+O";
    constexpr const char *SHORTCUT_SAVE = "Ctrl+S";
    constexpr const char *SHORTCUT_SAVE_AS = "Ctrl+Shift+S";
    constexpr const char *SHORTCUT_RUN = "Ctrl+R";
    constexpr const char *SHORTCUT_RELAX = "Ctrl+U";
    constexpr const char *SHORTCUT_UNDO = "Ctrl+Z";
    constexpr const char *SHORTCUT_REDO = "Ctrl+Shift+Z";
    constexpr const char *SHORTCUT_SELECT_ALL = "Ctrl+A";
    constexpr const char *SHORTCUT_CLEAN = "Ctrl+Shift+C";
#endif

    // Static Variable Initilisation
    Application *Application::sInstance = nullptr;

    namespace {
        //Saved between runs, see LoadSettings
        struct ViewerSettings {
            int layoutVersion = 0;
        };
        ViewerSettings sLoadedSettings;
    }

    Application::Application() : GraphicsApp("SCESS - Schrodinger's Cat's Electronic System Solver",
                                             1280, 800,
                                             FramebufferSpecification{
                                                 800, 600, 1,
                                                 {
                                                     FramebufferAttachment(Format::RGBA8),
                                                     FramebufferAttachment(Format::D24S8)
                                                 }
                                             }),
                                 mProjectionMatrix(1.0f) {
        DH_ASSERT(sInstance != nullptr, Application::Application,
                    "There can only exist one instantiation of \"Application\"");
        sInstance = this;
    }

    bool Application::OnInit() {
        //The viewer's ImGui calls (and ImPlot's) go to the ImGui library linked into this executable: point it at
        //Dahlia's context. Where libDahlia provides the only ImGui (a macOS build from Dahlia's source) this changes
        //nothing.
        GRAPHICS_APP_INIT_IMGUI_CTX

        //The viewport window is drawn here (with its overlay) rather than by GraphicsApp
        this->mRenderViewport = false;
        mWindow->SetSize(1280, 800);

        // Depth, culling and blending state lives in the scene renderer's pipelines
        mCalcLayer = new CalculationLayer(mViewportFramebuffer->GetLayout());
        this->PushLayer((Layer*)mCalcLayer);
        mCalcLayer->Context().frameMolecule = [this]() { FrameMolecule(); };

        mCam.SetCentrePosition({0.0f, 0.0f, 0.0f});
        mCam.SetZoom(10.0f);
        UpdateProjectionMatrix();

        // The window layout is saved per user (the working directory may not be writable, e.g. "/" for the macOS
        // app bundle). Without one, or with one from an older version, the default layout is built.
        {
            namespace fs = boost::filesystem;
            const fs::path iniPath = Res::AssetsFolder::GetUserDataDirectory() / "imgui.ini";
            static std::string sIniFilename; // ImGui keeps the pointer
            sIniFilename = iniPath.string();
            ImGui::GetIO().IniFilename = sIniFilename.c_str();

            LoadSettings();
            boost::system::error_code ec;
            if (!fs::exists(iniPath, ec) || sLoadedSettings.layoutVersion < LAYOUT_VERSION)
                mCalcLayer->RequestDefaultLayout();
        }

        // Load as RGBA8 so Metal/Vulkan don't have to expand RGB on upload
        TextureLoader loader(Res::AssetsFolder::Get().GetResourcePath("Icon/SCESS Icon.png").string(), 4);
        mAppIcon = Texture2D::Create(loader);

        //Start with something to look at
        ViewerContext &ctx = mCalcLayer->Context();
        ctx.SetMolecule(std::make_shared<const Molecule>(Molecule::GenerateWaterMolecule()), "Water");

        mOpenAbout = mFirstRun;
        return true;
    }

    void Application::OnDestroy() {
        SaveSettings();
        mAppIcon.reset();
        GraphicsApp::OnDestroy();
    }

    void Application::LoadSettings() {
        const boost::filesystem::path path = Res::AssetsFolder::GetUserDataDirectory() / SETTINGS_FILE;
        std::ifstream in(path.string());
        if (!in.is_open())
            return;
        try {
            const nlohmann::json json = nlohmann::json::parse(in);
            ViewerContext &ctx = mCalcLayer->Context();
            sLoadedSettings.layoutVersion = json.value("layoutVersion", 0);
            mFirstRun = !json.value("aboutShown", false);
            Theme::SetTextScale(json.value("textScale", 1.0f));
            ctx.energyUnit = json.value("energyUnit", ctx.energyUnit);
            if (json.contains("editor")) {
                MoleculeEditor::Options &options = mCalcLayer->Editor().options;
                options.autoHydrogens = json["editor"].value("autoHydrogens", options.autoHydrogens);
                options.relaxAfterEdits = json["editor"].value("relaxAfterEdits", options.relaxAfterEdits);
            }
            for (const auto &file: json.value("recentFiles", std::vector<std::string>{}))
                ctx.recentFiles.push_back(file);
            if (json.contains("panels")) {
                const nlohmann::json &panels = json["panels"];
                ctx.showMolecule = panels.value("molecule", true);
                ctx.showSetup = panels.value("setup", true);
                ctx.showResults = panels.value("results", true);
                ctx.showOrbitals = panels.value("orbitals", true);
                ctx.showMonitor = panels.value("monitor", true);
                ctx.showConsole = panels.value("console", true);
                ctx.showBuilder = panels.value("builder", true);
            }
            SceneStyle &style = mCalcLayer->Renderer().Style();
            if (json.contains("background") && json["background"].is_array() && json["background"].size() == 3)
                for (int i = 0; i < 3; i++)
                    style.background[i] = json["background"][i].get<float>();
        } catch (const std::exception &e) {
            std::cout << "Ignoring the viewer settings in " << path.string() << ": " << e.what() << '\n';
        }
    }

    void Application::SaveSettings() const {
        const ViewerContext &ctx = mCalcLayer->Context();
        const SceneStyle &style = mCalcLayer->Renderer().Style();
        nlohmann::json json;
        json["layoutVersion"] = LAYOUT_VERSION;
        json["aboutShown"] = true;
        json["textScale"] = Theme::GetTextScale();
        json["energyUnit"] = ctx.energyUnit;
        json["recentFiles"] = ctx.recentFiles;
        json["panels"] = {
            {"molecule", ctx.showMolecule}, {"setup", ctx.showSetup}, {"results", ctx.showResults},
            {"orbitals", ctx.showOrbitals}, {"monitor", ctx.showMonitor}, {"console", ctx.showConsole},
            {"builder", ctx.showBuilder}
        };
        const MoleculeEditor::Options &editorOptions = mCalcLayer->Editor().options;
        json["editor"] = {
            {"autoHydrogens", editorOptions.autoHydrogens}, {"relaxAfterEdits", editorOptions.relaxAfterEdits}
        };
        json["background"] = {style.background.x, style.background.y, style.background.z};

        const boost::filesystem::path path = Res::AssetsFolder::GetUserDataDirectory() / SETTINGS_FILE;
        std::ofstream out(path.string());
        if (out.is_open())
            out << json.dump(2) << '\n';
    }

    void Application::OnViewportResize() {
        GraphicsApp::OnViewportResize();
        UpdateProjectionMatrix();
    }

    void Application::OnRender(CommandList &cmd) {
        mCam.UpdateCamera((float) mDeltaTime * 0.1f);

        RenderPassDesc pass;
        pass.target = mViewportFramebuffer.get();
        pass.clearColour = {mCalcLayer->Renderer().Style().background, 1.0f};
        cmd.BeginRenderPass(pass);

        mCalcLayer->Render(cmd, mCam, mProjectionMatrix);

        cmd.EndRenderPass();
    }

    void Application::FrameMolecule() {
        const SceneRenderer &renderer = mCalcLayer->Renderer();
        mCam.SetCentrePosition(renderer.MoleculeCentre());
        //Distance at which a sphere around the molecule fits the narrower field of view
        const float aspect = mViewPortPanelSize.y > 0.0f ? mViewPortPanelSize.x / mViewPortPanelSize.y : 1.0f;
        const float halfFov = glm::radians(FIELD_OF_VIEW * 0.5f);
        const float narrowHalfFov = aspect < 1.0f ? std::atan(std::tan(halfFov) * aspect) : halfFov;
        mCam.SetZoom(renderer.MoleculeRadius() / std::sin(narrowHalfFov) * 1.15f);
    }

    void Application::ToggleRelax() {
        ViewerContext &ctx = mCalcLayer->Context();
        if (ctx.forceField.IsRelaxing())
            ctx.forceField.Stop();
        else if (!ctx.forceField.Relax(ctx.session)) {
            mStatusMessage = ctx.forceField.GetError();
            mStatusMessageTime = ImGui::GetTime();
        }
    }

    int Application::PickAtom(const ImVec2 &origin, const ImVec2 &size, const ImVec2 &point, ImVec2 *screen) const {
        const SceneRenderer &renderer = mCalcLayer->Renderer();
        const Molecule *molecule = renderer.GetMolecule();
        if (!molecule || !renderer.Style().showMolecule)
            return -1;
        const glm::mat4 pv = mProjectionMatrix * mCam.GetViewMatrix();
        int picked = -1;
        float nearest = FLT_MAX;
        for (size_t i = 0; i < molecule->GetNoAtoms(); i++) {
            const Eigen::Vector3d &p = molecule->GetAtom(i).GetPos();
            const glm::vec4 clip = pv * glm::vec4((float) p.x(), (float) p.y(), (float) p.z(), 1.0f);
            if (clip.w <= 1e-4f)
                continue;
            const ImVec2 centre{origin.x + (clip.x / clip.w * 0.5f + 0.5f) * size.x,
                                origin.y + (0.5f - clip.y / clip.w * 0.5f) * size.y};
            const float radius = renderer.AtomRadius(i) * mProjectionMatrix[1][1] * size.y * 0.5f / clip.w;
            const float dx = point.x - centre.x, dy = point.y - centre.y;
            if (dx * dx + dy * dy < radius * radius && clip.w < nearest) {
                picked = (int) i;
                nearest = clip.w;
                if (screen)
                    *screen = centre;
            }
        }
        return picked;
    }

    void Application::SetStatus(const std::string &message) {
        mStatusMessage = message;
        mStatusMessageTime = ImGui::GetTime();
    }

    void Application::OpenFile() {
        std::string error;
        if (!mCalcLayer->Context().OpenFile(error) || !error.empty())
            SetStatus(error);
    }

    void Application::SaveMolecule(bool saveAs) {
        ViewerContext &ctx = mCalcLayer->Context();
        std::string error;
        const bool saved = saveAs ? ctx.SaveAs(error) : ctx.Save(error);
        if (!saved)
            SetStatus(error);
        else if (!ctx.currentFile.empty())
            SetStatus("Saved " + ctx.currentFile);
    }

    ViewportView Application::MakeView(const ImVec2 &origin, const ImVec2 &size) const {
        ViewportView view;
        view.origin = origin;
        view.size = size;
        view.projection = mProjectionMatrix;
        view.view = mCam.GetViewMatrix();
        const glm::vec3 centre = mCam.GetCentrePosition(), eye = mCam.GetActualPosition();
        view.cameraCentre = {centre.x, centre.y, centre.z};
        const glm::vec3 towards = glm::length(eye - centre) > 1e-6f ? glm::normalize(eye - centre)
                                                                      : glm::vec3(0.0f, 0.0f, 1.0f);
        view.towardsCamera = {towards.x, towards.y, towards.z};
        return view;
    }

    void Application::ExportResults() {
        if (const auto path = Widgets::SaveFileDialog("csv", "csv")) {
            std::string error;
            mStatusMessage = mCalcLayer->Session().ExportCSV(*path, error) ? "Saved " + *path : error;
            mStatusMessageTime = ImGui::GetTime();
        }
    }

    void Application::OnImGuiRender() {
        if (!mThemeApplied) {
            //ImGui works in points on macOS (where the content scale is the framebuffer scale) and in pixels
            //elsewhere
            const float framebufferScale = std::max(ImGui::GetIO().DisplayFramebufferScale.x, 1.0f);
            Theme::Apply(mWindow->GetContentScaling().x / framebufferScale);
            mThemeApplied = true;
        }

        HandleShortcuts();
        RenderMenuBar();
        RenderViewportWindow();
        RenderStatusBar();
        RenderAboutPopup();
        RenderShortcutsPopup();
    }

    void Application::HandleShortcuts() {
        CalculationSession &session = mCalcLayer->Session();
        //ImGuiMod_Ctrl is the command key on macOS
        if (ImGui::IsKeyChordPressed(ImGuiMod_Ctrl | ImGuiKey_O) && !session.IsRunning())
            OpenFile();
        if (ImGui::IsKeyChordPressed(ImGuiMod_Ctrl | ImGuiKey_S) && session.GetMolecule())
            SaveMolecule(false);
        if (ImGui::IsKeyChordPressed(ImGuiMod_Ctrl | ImGuiMod_Shift | ImGuiKey_S) && session.GetMolecule())
            SaveMolecule(true);
        if (ImGui::IsKeyChordPressed(ImGuiMod_Ctrl | ImGuiMod_Shift | ImGuiKey_C) && !session.IsRunning())
            mCalcLayer->Editor().Clean(mCalcLayer->Context(), false);
        mViewportEditor.HandleKeys(mCalcLayer->Context(), mViewportHovered);
        if (ImGui::IsKeyChordPressed(ImGuiMod_Ctrl | ImGuiKey_R) && session.CanStart())
            session.Start();
        if (ImGui::IsKeyChordPressed(ImGuiMod_Ctrl | ImGuiKey_U) && !session.IsRunning() && session.GetMolecule())
            ToggleRelax();
        if (session.IsRunning() && !ImGui::GetIO().WantTextInput && !ImGui::IsPopupOpen(nullptr, ImGuiPopupFlags_AnyPopup) &&
            ImGui::IsKeyPressed(ImGuiKey_Escape, false))
            session.RequestStop();
        //In edit mode F over an atom makes it fluorine
        const bool overAtom = mCalcLayer->Editor().editMode && mViewportEditor.HoveredAtom() >= 0;
        if (mViewportHovered && !overAtom && !ImGui::GetIO().WantTextInput && !ImGui::GetIO().KeyCtrl &&
            ImGui::IsKeyPressed(ImGuiKey_F, false))
            FrameMolecule();
    }

    void Application::RenderMenuBar() {
        if (!ImGui::BeginMenuBar())
            return;

        ViewerContext &ctx = mCalcLayer->Context();
        CalculationSession &session = ctx.session;
        SceneRenderer &renderer = mCalcLayer->Renderer();
        const bool running = session.IsRunning();

        MoleculeEditor &editor = mCalcLayer->Editor();
        if (ImGui::BeginMenu("File")) {
            if (ImGui::MenuItem("New Molecule", nullptr, false, !running))
                ctx.NewMolecule();
            if (ImGui::MenuItem("Open...", SHORTCUT_OPEN, false, !running))
                OpenFile();
            if (ImGui::BeginMenu("Examples", !running)) {
                for (const ExampleMolecule &example: ExampleMolecules())
                    if (ImGui::MenuItem(example.name))
                        ctx.SetMolecule(std::make_shared<const Molecule>(example.make()), example.name);
                ImGui::EndMenu();
            }
            if (ImGui::BeginMenu("Open Recent", !running && !ctx.recentFiles.empty())) {
                const std::vector<std::string> recent = ctx.recentFiles;
                for (const std::string &file: recent)
                    if (ImGui::MenuItem(file.c_str())) {
                        std::string error;
                        if (!ctx.LoadFile(file, error) || !error.empty())
                            SetStatus(error);
                    }
                ImGui::Separator();
                if (ImGui::MenuItem("Clear Recent"))
                    ctx.recentFiles.clear();
                ImGui::EndMenu();
            }
            ImGui::Separator();
            if (ImGui::MenuItem("Save Molecule", SHORTCUT_SAVE, false, session.GetMolecule() != nullptr))
                SaveMolecule(false);
            if (ImGui::MenuItem("Save Molecule As...", SHORTCUT_SAVE_AS, false, session.GetMolecule() != nullptr))
                SaveMolecule(true);
            ImGui::Separator();
            if (ImGui::MenuItem("Export Results (CSV)...", nullptr, false, !session.History().empty()))
                ExportResults();
            {
                //The orbital or density isosurface shown, as a Gaussian cube file
                OrbitalSurface &surface = mCalcLayer->Context().surface;
                const bool canExport = surface.GetState() == OrbitalSurface::State::Ready &&
                                       session.GetMolecule() != nullptr;
                if (ImGui::MenuItem("Export Cube...", nullptr, false, canExport))
                    if (const auto path = Widgets::SaveFileDialog("cube", "cube")) {
                        std::string error;
                        mStatusMessage = surface.ExportCube(*path, *session.GetMolecule(), error)
                                             ? "Saved " + *path
                                             : error;
                        mStatusMessageTime = ImGui::GetTime();
                    }
            }
            if (ImGui::MenuItem("Save Console Log...")) {
                if (const auto path = Widgets::SaveFileDialog("txt,log", "txt")) {
                    std::string error;
                    mStatusMessage = mCalcLayer->Console().Save(*path, error) ? "Saved " + *path : error;
                    mStatusMessageTime = ImGui::GetTime();
                }
            }
            ImGui::Separator();
            if (ImGui::MenuItem("Quit"))
                mIsRunning = false;
            ImGui::EndMenu();
        }

        if (ImGui::BeginMenu("Edit")) {
            if (ImGui::MenuItem(editor.CanUndo() ? ("Undo " + editor.UndoLabel()).c_str() : "Undo", SHORTCUT_UNDO,
                                false, editor.CanUndo() && !running))
                editor.Undo(ctx);
            if (ImGui::MenuItem(editor.CanRedo() ? ("Redo " + editor.RedoLabel()).c_str() : "Redo", SHORTCUT_REDO,
                                false, editor.CanRedo() && !running))
                editor.Redo(ctx);
            ImGui::Separator();
            ImGui::MenuItem("Edit Molecule", "E", &editor.editMode);
            if (ImGui::BeginMenu("Tool")) {
                for (const EditTool tool: {EditTool::Draw, EditTool::Select, EditTool::Move, EditTool::Fragment,
                                           EditTool::Erase})
                    if (ImGui::MenuItem(EditToolName(tool), nullptr, editor.tool == tool)) {
                        editor.tool = tool;
                        editor.editMode = true;
                    }
                ImGui::EndMenu();
            }
            ImGui::Separator();
            if (ImGui::MenuItem("Select All", SHORTCUT_SELECT_ALL, false, !running))
                editor.SelectAll();
            if (ImGui::MenuItem("Select None", "Esc", false, editor.HasSelection()))
                editor.ClearSelection();
            if (ImGui::MenuItem("Delete Selection", "Delete", false, editor.HasSelection() && !running))
                editor.DeleteSelection(ctx);
            ImGui::Separator();
            if (ImGui::MenuItem("Add Hydrogens", nullptr, false, !running))
                editor.AddHydrogens(ctx);
            if (ImGui::MenuItem("Remove Hydrogens", nullptr, false, !running))
                editor.RemoveHydrogens(ctx);
            if (ImGui::MenuItem("Clean Geometry (UFF)", SHORTCUT_CLEAN, false, !running))
                editor.Clean(ctx, false);
            ImGui::EndMenu();
        }

        if (ImGui::BeginMenu("Calculation")) {
            if (ImGui::MenuItem("Run", SHORTCUT_RUN, false, session.CanStart()))
                session.Start();
            if (ImGui::MenuItem("Stop", "Esc", false, running && !session.IsStopping()))
                session.RequestStop();
            ImGui::Separator();
            if (ImGui::MenuItem("Relax Geometry (UFF)", SHORTCUT_RELAX, ctx.forceField.IsRelaxing(),
                                !running && session.GetMolecule()))
                ToggleRelax();
            if (ImGui::MenuItem("Revert Force Field Geometry", nullptr, false,
                                !running && ctx.forceField.OriginalGeometry()))
                ctx.RevertForceField();
            ImGui::EndMenu();
        }

        if (ImGui::BeginMenu("View")) {
            ImGui::MenuItem(PanelName::MOLECULE, nullptr, &ctx.showMolecule);
            ImGui::MenuItem(PanelName::BUILDER, nullptr, &ctx.showBuilder);
            ImGui::MenuItem(PanelName::SETUP, nullptr, &ctx.showSetup);
            ImGui::MenuItem(PanelName::RESULTS, nullptr, &ctx.showResults);
            ImGui::MenuItem(PanelName::ORBITALS, nullptr, &ctx.showOrbitals);
            ImGui::MenuItem(PanelName::MONITOR, nullptr, &ctx.showMonitor);
            ImGui::MenuItem(PanelName::CONSOLE, nullptr, &ctx.showConsole);
            ImGui::Separator();
            if (ImGui::MenuItem("Frame Molecule", "F"))
                FrameMolecule();
            SceneStyle &style = renderer.Style();
            const bool ballStick = style.moleculeStyle == MoleculeStyle::BallStick;
            if (ImGui::MenuItem("Ball and Stick", nullptr, ballStick) && !ballStick) {
                style.moleculeStyle = MoleculeStyle::BallStick;
                renderer.OnMoleculeStyleChanged();
            }
            if (ImGui::MenuItem("Space Filling", nullptr, !ballStick) && ballStick) {
                style.moleculeStyle = MoleculeStyle::SpaceFill;
                renderer.OnMoleculeStyleChanged();
            }
            ImGui::MenuItem("Atom Labels", nullptr, &style.showAtomLabels);
            ImGui::MenuItem("Wireframe Isosurface", nullptr, &style.wireframe);
            ImGui::Separator();
            if (ImGui::BeginMenu("Text Size")) {
                const std::pair<const char *, float> sizes[] = {
                    {"Small", 0.9f}, {"Medium", 1.0f}, {"Large", 1.15f}, {"Larger", 1.3f}
                };
                for (const auto &[name, scale]: sizes)
                    if (ImGui::MenuItem(name, nullptr, std::abs(Theme::GetTextScale() - scale) < 0.01f))
                        Theme::SetTextScale(scale);
                ImGui::EndMenu();
            }
            if (ImGui::MenuItem("Reset Layout"))
                mCalcLayer->RequestDefaultLayout();
            ImGui::EndMenu();
        }

        if (ImGui::BeginMenu("Help")) {
            if (ImGui::MenuItem("Mouse and Keyboard"))
                mOpenShortcuts = true;
            if (ImGui::MenuItem("About SCESS"))
                mOpenAbout = true;
            ImGui::EndMenu();
        }

        ImGui::EndMenuBar();
    }

    void Application::RenderViewportWindow() {
        ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2{0, 0});
        SetNextPanelClass();
        const bool open = ImGui::Begin(PanelName::VIEWPORT, nullptr, ImGuiWindowFlags_NoScrollbar |
                                                                   ImGuiWindowFlags_NoScrollWithMouse);
        ImGui::PopStyleVar();
        if (!open) {
            mViewportHovered = false;
            ImGui::End();
            return;
        }

        mIsViewportFocused = ImGui::IsWindowFocused();
        const ImVec2 available = ImGui::GetContentRegionAvail();
        mViewPortPanelSize = {std::max(available.x, 1.0f), std::max(available.y, 1.0f)};
        const ImVec2 origin = ImGui::GetCursorScreenPos();

        // Render target textures are stored bottom-up on OpenGL, so flip V there
        const bool flipV = GPUContext::Get()->GetLimits().textureOriginBottomLeft;
        ImGui::Image((ImTextureID) mViewportFramebuffer->GetAttachmentTexture(0)->GetImGuiID(),
                     ImVec2{(float) mViewportFramebuffer->GetWidth(), (float) mViewportFramebuffer->GetHeight()},
                     {0, flipV ? 1.0f : 0.0f}, {1, flipV ? 0.0f : 1.0f});

        //An invisible button over the image takes the mouse for the camera; the overlay's widgets drawn after it
        //take priority
        ImGui::SetCursorScreenPos(origin);
        ImGui::SetNextItemAllowOverlap();
        ImGui::InvisibleButton("##viewportInput", mViewPortPanelSize,
                               ImGuiButtonFlags_MouseButtonLeft | ImGuiButtonFlags_MouseButtonRight |
                               ImGuiButtonFlags_MouseButtonMiddle);
        const bool hovered = ImGui::IsItemHovered();
        const bool active = ImGui::IsItemActive();
        const bool activated = ImGui::IsItemActivated();
        mViewportHovered = hovered || active;

        const ImGuiIO &io = ImGui::GetIO();
        ViewerContext &ctx = mCalcLayer->Context();

        //In edit mode the editor takes the left and right clicks and drags from atoms; drags from empty space
        //still move the camera
        const ViewportView view = MakeView(origin, mViewPortPanelSize);
        const bool editorHasMouse = mViewportEditor.HandleMouse(ctx, view, hovered, activated);
        mViewportEditor.UpdateHighlights(ctx);

        //Alt (Option) + left drag moves the atom under the mouse in the plane of the screen, and the force field
        //relaxes the others around it
        ForceFieldTool &forceField = ctx.forceField;
        if (ImGui::IsItemActivated() && ImGui::IsMouseClicked(ImGuiMouseButton_Left) && io.KeyAlt) {
            ImVec2 centre;
            const int atom = PickAtom(origin, mViewPortPanelSize, io.MousePos, &centre);
            if (atom >= 0 && forceField.BeginDrag(ctx.session, (size_t) atom)) {
                mDraggingAtom = true;
                mAtomGrabOffset = {io.MousePos.x - centre.x, io.MousePos.y - centre.y};
            } else if (atom >= 0) {
                mStatusMessage = forceField.GetError();
                mStatusMessageTime = ImGui::GetTime();
            }
        }
        if (mDraggingAtom) {
            const Molecule *molecule = mCalcLayer->Renderer().GetMolecule();
            const std::optional<size_t> atom = forceField.DraggedAtom();
            if (active && ImGui::IsMouseDown(ImGuiMouseButton_Left) && atom && molecule &&
                *atom < molecule->GetNoAtoms()) {
                if (io.MouseDelta.x != 0.0f || io.MouseDelta.y != 0.0f) {
                    //The atom keeps its depth: unproject the mouse at the atom's normalised device depth
                    const glm::mat4 pv = mProjectionMatrix * mCam.GetViewMatrix();
                    const Eigen::Vector3d &p = molecule->GetAtom(*atom).GetPos();
                    const glm::vec4 clip = pv * glm::vec4((float) p.x(), (float) p.y(), (float) p.z(), 1.0f);
                    const ImVec2 target{io.MousePos.x - mAtomGrabOffset.x, io.MousePos.y - mAtomGrabOffset.y};
                    const glm::vec4 ndc{(target.x - origin.x) / mViewPortPanelSize.x * 2.0f - 1.0f,
                                        1.0f - (target.y - origin.y) / mViewPortPanelSize.y * 2.0f,
                                        clip.z / clip.w, 1.0f};
                    const glm::vec4 world = glm::inverse(pv) * ndc;
                    if (clip.w > 1e-4f && std::abs(world.w) > 1e-12f)
                        forceField.DragTo(Eigen::Vector3d(world.x / world.w, world.y / world.w, world.z / world.w));
                }
            } else {
                forceField.EndDrag();
                mDraggingAtom = false;
            }
        }

        if (active && !mDraggingAtom && !editorHasMouse) {
            if (mViewportDragButton < 0)
                for (int b = 0; b < 3; b++)
                    if (ImGui::IsMouseDown(b)) {
                        mViewportDragButton = b;
                        break;
                    }
            if (mViewportDragButton >= 0 && (io.MouseDelta.x != 0.0f || io.MouseDelta.y != 0.0f)) {
                const glm::vec2 delta(io.MouseDelta.x / mViewPortPanelSize.x, io.MouseDelta.y / mViewPortPanelSize.y);
                //Left rotates, right (or middle) pans, shift + drag zooms
                const MouseButton button = mViewportDragButton == ImGuiMouseButton_Left
                                               ? MouseButton::Left
                                               : MouseButton::Right;
                mCam.UpdateMovement(delta, button, KeyCode::UNKNOWN, io.KeyShift ? MOD_BIT_SHIFT : 0);
            }
        } else
            mViewportDragButton = -1;

        //Each notch moves 10% of the way to the centre, so zooming feels the same at any distance
        if (hovered && io.MouseWheel != 0.0f)
            mCam.SetZoom(std::clamp(mCam.GetZoom() * std::pow(0.9f, io.MouseWheel), 0.5f, 400.0f));

        RenderViewportOverlay(origin, mViewPortPanelSize, hovered && !active);
        ImGui::End();
    }

    void Application::RenderViewportOverlay(const ImVec2 &origin, const ImVec2 &size, bool hovered) {
        ImDrawList *drawList = ImGui::GetWindowDrawList();
        SceneRenderer &renderer = mCalcLayer->Renderer();
        SceneStyle &style = renderer.Style();
        CalculationSession &session = mCalcLayer->Session();
        ViewerContext &ctxRef = mCalcLayer->Context();
        const Molecule *molecule = renderer.GetMolecule();
        const ImGuiStyle &imStyle = ImGui::GetStyle();
        const float pad = imStyle.WindowPadding.x;

        const glm::mat4 pv = mProjectionMatrix * mCam.GetViewMatrix();
        const auto Project = [&](const glm::vec3 &p, ImVec2 &screen, float &depth) {
            const glm::vec4 clip = pv * glm::vec4(p, 1.0f);
            if (clip.w <= 1e-4f)
                return false;
            const glm::vec3 ndc = glm::vec3(clip) / clip.w;
            screen = {origin.x + (ndc.x * 0.5f + 0.5f) * size.x, origin.y + (0.5f - ndc.y * 0.5f) * size.y};
            depth = clip.w;
            return true;
        };

        // -- Atom labels and the atom under the mouse --
        if (molecule) {
            const ImVec2 mouse = ImGui::GetIO().MousePos;
            int hoveredAtom = -1;
            float hoveredDepth = FLT_MAX, hoveredRadius = 0.0f;
            ImVec2 hoveredScreen;
            for (size_t i = 0; i < molecule->GetNoAtoms(); i++) {
                const Atom &atom = molecule->GetAtom(i);
                const glm::vec3 pos((float) atom.GetPos().x(), (float) atom.GetPos().y(), (float) atom.GetPos().z());
                ImVec2 screen;
                float depth;
                if (!Project(pos, screen, depth))
                    continue;
                const float radius = renderer.AtomRadius(i) * mProjectionMatrix[1][1] * size.y * 0.5f / depth;

                if (style.showAtomLabels && style.showMolecule) {
                    char label[24];
                    std::snprintf(label, sizeof(label), "%s%zu", atom.GetAtomSymbol().c_str(), i + 1);
                    const ImVec2 textSize = ImGui::CalcTextSize(label);
                    const ImVec2 at{screen.x - textSize.x * 0.5f, screen.y - textSize.y * 0.5f};
                    drawList->AddRectFilled({at.x - 3, at.y - 1}, {at.x + textSize.x + 3, at.y + textSize.y + 1},
                                            IM_COL32(0, 0, 0, 140), 3.0f);
                    drawList->AddText(at, IM_COL32(255, 255, 255, 230), label);
                }

                const float dx = mouse.x - screen.x, dy = mouse.y - screen.y;
                if (hovered && style.showMolecule && dx * dx + dy * dy < radius * radius && depth < hoveredDepth) {
                    hoveredAtom = (int) i;
                    hoveredDepth = depth;
                    hoveredRadius = radius;
                    hoveredScreen = screen;
                }
            }

            if (hoveredAtom >= 0) {
                const Atom &atom = molecule->GetAtom(hoveredAtom);
                const Elements::Element &element = Elements::Get(atom.GetAtomSymbol());
                drawList->AddCircle(hoveredScreen, hoveredRadius + 2.0f, ImGui::GetColorU32(Theme::Colour::Accent),
                                    0, 2.0f);
                const Eigen::Vector3d angstrom = atom.GetPos() / ANGSTROM_2_BOHR;
                const bool editing = mCalcLayer->Editor().editMode && !session.IsRunning();
                if (!mViewportEditor.IsBusy())
                    ImGui::SetTooltip("%s%d  %s\n(%.4f, %.4f, %.4f) angstrom%s%s", atom.GetAtomSymbol().c_str(),
                                      hoveredAtom + 1, element.name.c_str(), angstrom.x(), angstrom.y(),
                                      angstrom.z(), session.IsRunning() ? "" : "\nAlt/Option + drag to move it",
                                      editing ? (std::string("\n") + mViewportEditor.AtomHint(ctxRef)).c_str() : "");
            }
            //The atom being dragged
            if (const std::optional<size_t> dragged = mCalcLayer->Context().forceField.DraggedAtom();
                dragged && *dragged < molecule->GetNoAtoms()) {
                ImVec2 centre;
                const Eigen::Vector3d &p = molecule->GetAtom(*dragged).GetPos();
                float depth;
                if (Project(glm::vec3((float) p.x(), (float) p.y(), (float) p.z()), centre, depth)) {
                    const float radius = renderer.AtomRadius(*dragged) * mProjectionMatrix[1][1] * size.y * 0.5f /
                                         depth;
                    drawList->AddCircle(centre, radius + 3.0f, ImGui::GetColorU32(Theme::Colour::Accent), 0, 3.0f);
                }
            }
            if (molecule->GetNoAtoms() == 0) {
                const char *text = mCalcLayer->Editor().editMode
                                       ? "Click to place an atom (choose the element in the Builder panel)"
                                       : "An empty molecule: press E or Edit molecule in the Builder panel to draw";
                const ImVec2 textSize = ImGui::CalcTextSize(text);
                drawList->AddText({origin.x + (size.x - textSize.x) * 0.5f, origin.y + (size.y - textSize.y) * 0.5f},
                                  ImGui::GetColorU32(Theme::Colour::Muted), text);
            }
        } else {
            const char *text = "Open a molecule file (File > Open...), choose an example in the Molecule panel, or "
                    "draw one (File > New Molecule)";
            const ImVec2 textSize = ImGui::CalcTextSize(text);
            drawList->AddText({origin.x + (size.x - textSize.x) * 0.5f, origin.y + (size.y - textSize.y) * 0.5f},
                              ImGui::GetColorU32(Theme::Colour::Muted), text);
        }

        // -- The molecule editor --
        mViewportEditor.DrawOverlay(ctxRef, MakeView(origin, size), drawList);

        // -- Axes --
        {
            const float length = ImGui::GetFontSize() * 2.0f;
            const ImVec2 centre{origin.x + pad + length + 6.0f, origin.y + size.y - pad - length - 6.0f};
            const glm::mat3 rotation(mCam.GetViewMatrix());
            struct Axis {
                glm::vec3 dir;
                ImU32 colour;
                const char *name;
            };
            Axis axes[3] = {
                {rotation * glm::vec3(1, 0, 0), IM_COL32(230, 80, 80, 255), "x"},
                {rotation * glm::vec3(0, 1, 0), IM_COL32(110, 200, 100, 255), "y"},
                {rotation * glm::vec3(0, 0, 1), IM_COL32(90, 140, 240, 255), "z"},
            };
            //Furthest first, so the nearer axes are drawn over them
            std::sort(std::begin(axes), std::end(axes), [](const Axis &a, const Axis &b) { return a.dir.z < b.dir.z; });
            drawList->AddCircleFilled(centre, length + 6.0f, IM_COL32(0, 0, 0, 70));
            for (const Axis &axis: axes) {
                const ImVec2 end{centre.x + axis.dir.x * length, centre.y - axis.dir.y * length};
                drawList->AddLine(centre, end, axis.colour, 2.0f);
                drawList->AddText({end.x - 3.0f, end.y - ImGui::GetFontSize() * 0.5f}, axis.colour, axis.name);
            }
        }

        // -- Toolbar --
        ImGui::SetCursorScreenPos({origin.x + pad, origin.y + pad});
        ImGui::PushStyleColor(ImGuiCol_Button, {0.10f, 0.11f, 0.12f, 0.75f});
        ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, {imStyle.FramePadding.x * 0.8f, imStyle.FramePadding.y * 0.8f});
        if (ImGui::Button("Frame"))
            FrameMolecule();
        Widgets::ItemTooltip("Point the camera at the molecule (F)");
        ImGui::SameLine();
        {
            MoleculeEditor &editor = mCalcLayer->Editor();
            ImGui::PushStyleColor(ImGuiCol_Button, editor.editMode ? ImVec4{0.20f, 0.36f, 0.52f, 0.85f}
                                                                   : ImVec4{0.10f, 0.11f, 0.12f, 0.75f});
            if (ImGui::Button("Edit"))
                editor.editMode = !editor.editMode;
            ImGui::PopStyleColor();
            Widgets::ItemTooltip("Edit the molecule: draw, select and move atoms with the tools of the Builder "
                                 "panel (E)");
            ImGui::SameLine();
        }
        const bool ballStick = style.moleculeStyle == MoleculeStyle::BallStick;
        if (ImGui::Button(ballStick ? "Ball & stick" : "Space filling")) {
            style.moleculeStyle = ballStick ? MoleculeStyle::SpaceFill : MoleculeStyle::BallStick;
            renderer.OnMoleculeStyleChanged();
        }
        Widgets::ItemTooltip("Switch the molecule style");
        ImGui::SameLine();
        ImGui::PushStyleColor(ImGuiCol_Button, style.showAtomLabels ? ImVec4{0.20f, 0.36f, 0.52f, 0.85f}
                                                                     : ImVec4{0.10f, 0.11f, 0.12f, 0.75f});
        if (ImGui::Button("Labels"))
            style.showAtomLabels = !style.showAtomLabels;
        ImGui::PopStyleColor();
        if (renderer.HasIsosurface()) {
            ImGui::SameLine();
            ImGui::PushStyleColor(ImGuiCol_Button, style.showIsosurface ? ImVec4{0.20f, 0.36f, 0.52f, 0.85f}
                                                                         : ImVec4{0.10f, 0.11f, 0.12f, 0.75f});
            if (ImGui::Button("Isosurface"))
                style.showIsosurface = !style.showIsosurface;
            ImGui::PopStyleColor();
        }
        {
            const ForceFieldTool &forceField = mCalcLayer->Context().forceField;
            ImGui::SameLine();
            ImGui::BeginDisabled(session.IsRunning() || !molecule);
            ImGui::PushStyleColor(ImGuiCol_Button, forceField.IsRelaxing() ? ImVec4{0.20f, 0.36f, 0.52f, 0.85f}
                                                                            : ImVec4{0.10f, 0.11f, 0.12f, 0.75f});
            if (ImGui::Button("Relax (UFF)"))
                ToggleRelax();
            ImGui::PopStyleColor();
            ImGui::EndDisabled();
            Widgets::ItemTooltip("Relax the geometry with the UFF force field, e.g. before a quantum optimisation "
                                 "(Ctrl/Cmd + U). Alt/Option + drag an atom to move it.");
        }
        ImGui::PopStyleVar();
        ImGui::PopStyleColor();

        // -- Force field relaxation --
        if (const ForceFieldTool &forceField = mCalcLayer->Context().forceField;
            !session.IsRunning() && (forceField.IsRelaxing() || forceField.DraggedAtom()) &&
            forceField.GetMinimiser()) {
            char text[160];
            std::snprintf(text, sizeof(text), "%s with UFF  E = %.4f kcal/mol",
                          forceField.DraggedAtom() ? "Dragging" : "Relaxing",
                          forceField.GetMinimiser()->Energy() * ForceField::KCAL_PER_MOL_PER_HARTREE);
            //Bottom right, clear of the toolbar
            const ImVec2 textSize = ImGui::CalcTextSize(text);
            const ImVec2 at{origin.x + size.x - textSize.x - pad * 2.0f, origin.y + size.y - textSize.y - pad * 2.0f};
            drawList->AddRectFilled({at.x - pad, at.y}, {origin.x + size.x - pad, at.y + textSize.y + pad},
                                    IM_COL32(0, 0, 0, 150), 4.0f);
            drawList->AddText({at.x, at.y + pad * 0.5f}, ImGui::GetColorU32(Theme::Colour::Accent), text);
        }

        // -- Running calculation --
        if (session.IsRunning()) {
            char text[256];
            std::snprintf(text, sizeof(text), "%s %s  %s", session.IsStopping() ? "Stopping" : "Running",
                          session.RunningDescription().c_str(),
                          Widgets::FormatDuration(session.ElapsedSeconds()).c_str());
            const ImVec2 textSize = ImGui::CalcTextSize(text);
            const float spinner = ImGui::GetFontSize();
            const ImVec2 at{origin.x + size.x - textSize.x - spinner - pad * 3.0f, origin.y + pad};
            drawList->AddRectFilled({at.x - pad, at.y}, {origin.x + size.x - pad, at.y + textSize.y + pad},
                                    IM_COL32(0, 0, 0, 150), 4.0f);
            ImGui::SetCursorScreenPos({at.x, at.y + pad * 0.5f});
            ImSpinner::SpinnerAtom("##viewportSpinner", spinner * 0.45f, 1.2f);
            ImGui::SameLine();
            ImGui::TextUnformatted(text);
        }
    }

    void Application::RenderStatusBar() {
        const ImGuiWindowFlags flags = ImGuiWindowFlags_NoScrollbar | ImGuiWindowFlags_NoSavedSettings |
                                       ImGuiWindowFlags_MenuBar;
        if (ImGui::BeginViewportSideBar("##statusBar", ImGui::GetMainViewport(), ImGuiDir_Down,
                                        ImGui::GetFrameHeight(), flags)) {
            if (ImGui::BeginMenuBar()) {
                CalculationSession &session = mCalcLayer->Session();
                if (const Molecule *molecule = session.GetMolecule())
                    ImGui::Text("%s (%s)", session.GetMoleculeName().c_str(), Elements::Formula(*molecule).c_str());
                else
                    ImGui::TextDisabled("No molecule");
                ImGui::Separator();

                if (session.IsRunning()) {
                    ImGui::TextColored(Theme::Colour::Accent, "%s %s (%s)",
                                       session.IsStopping() ? "Stopping" : "Running",
                                       session.RunningDescription().c_str(),
                                       Widgets::FormatDuration(session.ElapsedSeconds()).c_str());
                } else if (!session.History().empty()) {
                    const CalculationRecord &last = session.History().back();
                    if (last.total)
                        ImGui::Text("Last: %s / %s = %.8f Eh", last.Name().c_str(), last.basis.c_str(), *last.total);
                    else
                        ImGui::Text("Last: %s / %s %s", last.Name().c_str(), last.basis.c_str(),
                                    RecordStatusName(last.status));
                } else
                    ImGui::TextDisabled("Ready");

                if (!mStatusMessage.empty() && ImGui::GetTime() - mStatusMessageTime < 8.0) {
                    ImGui::Separator();
                    ImGui::TextColored(Theme::Colour::Warning, "%s", mStatusMessage.c_str());
                }

                char fps[32];
                std::snprintf(fps, sizeof(fps), "%.0f fps", ImGui::GetIO().Framerate);
                const float width = ImGui::CalcTextSize(fps).x + ImGui::GetStyle().ItemSpacing.x;
                ImGui::SameLine(std::max(ImGui::GetCursorPosX(), ImGui::GetWindowWidth() - width -
                                                                 ImGui::GetStyle().WindowPadding.x));
                ImGui::TextDisabled("%s", fps);
                ImGui::EndMenuBar();
            }
        }
        ImGui::End();
    }

    void Application::RenderAboutPopup() {
        if (mOpenAbout) {
            ImGui::OpenPopup("About SCESS");
            mOpenAbout = false;
        }
        ImGui::SetNextWindowPos(ImGui::GetMainViewport()->GetCenter(), ImGuiCond_Appearing, {0.5f, 0.5f});
        if (!ImGui::BeginPopupModal("About SCESS", nullptr, ImGuiWindowFlags_AlwaysAutoResize))
            return;

        const float iconSize = ImGui::GetFontSize() * 9.0f;
        const float width = std::max(iconSize, ImGui::GetFontSize() * 24.0f);
        ImGui::SetCursorPosX(ImGui::GetCursorPosX() + (width - iconSize) * 0.5f);
        ImGui::Image((ImTextureID) mAppIcon->GetImGuiID(), {iconSize, iconSize});

        Theme::PushHeadingFont();
        const char *title = "SCESS";
        ImGui::SetCursorPosX(ImGui::GetCursorPosX() + (width - ImGui::CalcTextSize(title).x) * 0.5f);
        ImGui::TextUnformatted(title);
        Theme::PopHeadingFont();
        const char *subtitle = "Schrodinger's Cat's Electronic System Solver";
        ImGui::SetCursorPosX(ImGui::GetCursorPosX() + (width - ImGui::CalcTextSize(subtitle).x) * 0.5f);
        ImGui::TextUnformatted(subtitle);
        const char *author = "By Charlie Wheelwright (cspw2). Meow!";
        ImGui::SetCursorPosX(ImGui::GetCursorPosX() + (width - ImGui::CalcTextSize(author).x) * 0.5f);
        ImGui::TextDisabled("%s", author);

        ImGui::Spacing();
        if (ImGui::CollapsingHeader("System")) {
            int major, minor, micro;
            xc_version(&major, &minor, &micro);
            ImGui::BulletText("Renderer: %s", mVersionStr.c_str());
            ImGui::BulletText("Device: %s", mVendorStr.c_str());
            ImGui::BulletText("Shading language: %s", mShadingLanguageStr.c_str());
            ImGui::BulletText("Libxc %d.%d.%d, Dear ImGui %s", major, minor, micro, IMGUI_VERSION);
            ImGui::BulletText("Assets: %s", Res::AssetsFolder::Get().GetAssetsPath().string().c_str());
        }

        ImGui::Spacing();
        if (ImGui::Button("Close", {width, 0.0f}) || ImGui::IsKeyPressed(ImGuiKey_Escape, false))
            ImGui::CloseCurrentPopup();
        ImGui::EndPopup();
    }

    void Application::RenderShortcutsPopup() {
        if (mOpenShortcuts) {
            ImGui::OpenPopup("Mouse and Keyboard");
            mOpenShortcuts = false;
        }
        ImGui::SetNextWindowPos(ImGui::GetMainViewport()->GetCenter(), ImGuiCond_Appearing, {0.5f, 0.5f});
        if (!ImGui::BeginPopupModal("Mouse and Keyboard", nullptr, ImGuiWindowFlags_AlwaysAutoResize))
            return;

        if (ImGui::BeginTable("##shortcuts", 2, ImGuiTableFlags_RowBg | ImGuiTableFlags_BordersInnerH)) {
            const std::pair<const char *, const char *> rows[] = {
                {"Left drag", "Rotate the view"},
                {"Right drag", "Pan"},
                {"Shift + drag, scroll", "Zoom"},
                {"F", "Frame the molecule (viewport hovered)"},
                {"E", "Edit the molecule (viewport hovered)"},
                {"Editing: left click / drag", "Use the tool: draw, select, move, attach a fragment, erase"},
                {"Editing: right click", "Delete the atom or bond (Draw and Erase tools)"},
                {"Editing: D S M G X", "Draw, Select, Move, Fragment, Erase tools"},
                {"Editing: atom + H C N O F P S B I K L R", "Change its element (L = Cl, R = Br)"},
                {"Editing: 1 2 3 4", "Single, double, triple, aromatic bonds (sets the bond under the mouse)"},
                {"Editing: Delete, Ctrl/Cmd + A, Esc", "Delete, select all, select none"},
                {"Ctrl/Cmd + Z, Ctrl/Cmd + Shift + Z", "Undo, redo"},
                {"Ctrl/Cmd + Shift + C", "Clean the geometry with UFF and the bonds drawn"},
                {"Ctrl/Cmd + S, Ctrl/Cmd + Shift + S", "Save the molecule, save it as (any format)"},
                {"Alt/Option + left drag", "Move an atom (UFF relaxes the others)"},
                {"Ctrl/Cmd + U", "Relax the geometry with the UFF force field"},
                {"Ctrl/Cmd + O", "Open a molecule file"},
                {"Ctrl/Cmd + R", "Run the calculation"},
                {"Esc", "Stop the running calculation"},
                {"Up / Down", "Previous / next orbital (Orbitals panel focused)"},
                {"Right click a value", "Copy it at full precision"},
            };
            for (const auto &[keys, action]: rows) {
                ImGui::TableNextRow();
                ImGui::TableNextColumn();
                ImGui::TextColored(Theme::Colour::Accent, "%s", keys);
                ImGui::TableNextColumn();
                ImGui::TextUnformatted(action);
            }
            ImGui::EndTable();
        }
        if (ImGui::Button("Close", {-FLT_MIN, 0.0f}) || ImGui::IsKeyPressed(ImGuiKey_Escape, false))
            ImGui::CloseCurrentPopup();
        ImGui::EndPopup();
    }

    void Application::UpdateProjectionMatrix() {
        mProjectionMatrix = glm::perspective<float>(glm::radians(FIELD_OF_VIEW),
                                                    (float) mViewportFramebuffer->GetSpecification().width / (float)
                                                    mViewportFramebuffer->GetSpecification().height, NEAR_PLANE,
                                                    FAR_PLANE);
    }
}
