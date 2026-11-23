#pragma once
//
#include <cstdint>
#include <functional>
#include <optional>
#include <span>
#include <string>
#include <vector>
//
#include "Viewer/Session/CalculationSession.h"

namespace SCESS::Viewer {
    class SceneRenderer;
    class OrbitalSurface;
    class ForceFieldTool;
    //
    //
    //Window names; also used to build the default dock layout
    namespace PanelName {
        inline constexpr const char *MOLECULE = "Molecule";
        inline constexpr const char *SETUP = "Calculation";
        inline constexpr const char *RESULTS = "Results";
        inline constexpr const char *ORBITALS = "Orbitals";
        inline constexpr const char *MONITOR = "Live Monitor";
        inline constexpr const char *CONSOLE = "Console";
        inline constexpr const char *VIEWPORT = "Viewport";
    }
    //
    //Panels keep their own close button (on the tab) but their dock nodes have none, so there is one way to close
    //each. Call before ImGui::Begin of a panel.
    void SetNextPanelClass();
    //
    //The molecules which can be chosen without a file
    struct ExampleMolecule {
        const char *name;
        Molecule (*make)();
    };
    std::span<const ExampleMolecule> ExampleMolecules();
    //The XYZ files in Assets/Molecules
    std::vector<std::string> AssetMoleculeFiles();
    //
    //What the panels share: the session, the scene and the selection, plus the actions which need the
    //application (e.g. moving the camera)
    struct ViewerContext {
        CalculationSession &session;
        SceneRenderer &renderer;
        OrbitalSurface &surface;
        ForceFieldTool &forceField;

        //The record shown in the results details and the orbitals panel
        std::optional<uint32_t> selectedRecord;
        //Differences in the results table are relative to this record
        std::optional<uint32_t> baselineRecord;
        //Index into Widgets::EnergyUnits()
        int energyUnit = 1;

        bool showMolecule = true, showSetup = true, showResults = true, showOrbitals = true, showMonitor = true,
                showConsole = true;

        //Points the camera at the molecule
        std::function<void()> frameMolecule;

        [[nodiscard]] const CalculationRecord *SelectedRecord() const {
            return selectedRecord ? session.FindRecord(*selectedRecord) : nullptr;
        }

        //Replaces the molecule shown and calculated on (no-op while a calculation runs)
        void SetMolecule(std::shared_ptr<const Molecule> molecule, const std::string &name);
        //Moves the atoms of the molecule shown and calculated on, without moving the camera
        void UpdateGeometry(std::shared_ptr<const Molecule> molecule);
        //Goes back to the geometry before the force field moved the atoms
        void RevertForceField();
        //Asks for an XYZ file and loads it; returns false (and sets error) if it could not be loaded
        bool OpenXYZ(std::string &error);
        bool LoadXYZ(const std::string &path, std::string &error);
        //Recently opened XYZ files, most recent first
        std::vector<std::string> recentFiles;
    };
    //
    //
    class MoleculePanel {
    public:
        void Draw(ViewerContext &ctx);

    private:
        void DrawForceField(ViewerContext &ctx);
        bool mGeometryInAngstrom = true;
        std::string mError;
    };
    //
    class SetupPanel {
    public:
        void Draw(ViewerContext &ctx);

    private:
        void DrawBasisCombo(ViewerContext &ctx, const char *id, std::string &selected, bool cabs);
        char mBasisFilter[64] = "";
        std::string mNote;
    };
    //
    class ResultsPanel {
    public:
        void Draw(ViewerContext &ctx);

    private:
        void DrawTable(ViewerContext &ctx);
        void DrawDetails(ViewerContext &ctx, const CalculationRecord &record);
        void DrawOptimisation(ViewerContext &ctx, const CalculationRecord &record);
        std::string mExportMessage;
        bool mExportFailed = false;
    };
    //
    class OrbitalsPanel {
    public:
        void Draw(ViewerContext &ctx);

    private:
        void DrawSurfaceSettings(ViewerContext &ctx);
        int mSpinTab = 0;
        bool mScrollToSelection = false;
    };
    //
    class MonitorPanel {
    public:
        void Draw(ViewerContext &ctx);

    private:
        uint64_t mVersion = ~0ull;
        std::vector<LiveSeries> mSeries;
        bool mFollow = true;
    };
    //
    class ConsolePanel {
    public:
        void Draw(ViewerContext &ctx);
        //Saves the console text; returns false and sets error on failure
        bool Save(const std::string &path, std::string &error) const;
        [[nodiscard]] const std::string &GetText() const { return mText; }

    private:
        void Refresh(ViewerContext &ctx);
        std::string mText;
        //Offsets of the starts of the lines in mText
        std::vector<size_t> mLineStarts;
        uint64_t mGeneration = ~0ull;
        bool mAutoScroll = true;
        bool mScrollToBottom = false;
        char mFilter[128] = "";
        std::string mLastFilter;
        std::vector<size_t> mFilteredLines;
        size_t mFilteredUpTo = 0;
        std::string mMessage;
    };
    //
    //
}
