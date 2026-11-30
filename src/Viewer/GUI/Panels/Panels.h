#pragma once
//
#include <cstdint>
#include <functional>
#include <optional>
#include <span>
#include <string>
#include <vector>
//
#include "Quantum/Structure/Structure.h"
#include "Viewer/Session/CalculationSession.h"

namespace SCESS::Viewer {
    class SceneRenderer;
    class OrbitalSurface;
    class ForceFieldTool;
    class MoleculeEditor;
    //
    //
    //Window names; also used to build the default dock layout
    namespace PanelName {
        inline constexpr const char *MOLECULE = "Molecule";
        inline constexpr const char *BUILDER = "Builder";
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
    //The molecule files (of any format SCESS reads) in Assets/Molecules
    std::vector<std::string> AssetMoleculeFiles();
    //
    //What the panels share: the session, the scene and the selection, plus the actions which need the
    //application (e.g. moving the camera)
    struct ViewerContext {
        CalculationSession &session;
        SceneRenderer &renderer;
        OrbitalSurface &surface;
        ForceFieldTool &forceField;
        MoleculeEditor &editor;

        //The record shown in the results details and the orbitals panel
        std::optional<uint32_t> selectedRecord;
        //Differences in the results table are relative to this record
        std::optional<uint32_t> baselineRecord;
        //Index into Widgets::EnergyUnits()
        int energyUnit = 1;

        bool showMolecule = true, showSetup = true, showResults = true, showOrbitals = true, showMonitor = true,
                showConsole = true, showBuilder = true;

        //Points the camera at the molecule
        std::function<void()> frameMolecule;

        [[nodiscard]] const CalculationRecord *SelectedRecord() const {
            return selectedRecord ? session.FindRecord(*selectedRecord) : nullptr;
        }

        //Replaces the molecule shown and calculated on (no-op while a calculation runs), with its bonds if known
        void SetMolecule(std::shared_ptr<const Molecule> molecule, const std::string &name,
                         const std::vector<Chem::StructBond> *bonds = nullptr);
        //Changes the molecule shown and calculated on (e.g. moves its atoms, or an edit), keeping its name and the
        //camera
        void UpdateGeometry(std::shared_ptr<const Molecule> molecule,
                            const std::vector<Chem::StructBond> *bonds = nullptr);
        //Goes back to the geometry before the force field moved the atoms
        void RevertForceField();
        //An empty molecule to build in the editor
        void NewMolecule();

        // -- Molecule files (every format of Quantum/IO) --
        //Asks for a molecule file and loads it; returns false (and sets error) if it could not be loaded
        bool OpenFile(std::string &error);
        bool LoadFile(const std::string &path, std::string &error);
        //Saves the molecule to the file it was opened from or last saved to (asking for one if none)
        bool Save(std::string &error);
        //Asks for a file to save the molecule to, in the format of its extension
        bool SaveAs(std::string &error);
        bool SaveFile(const std::string &path, std::string &error);
        //Recently opened molecule files, most recent first
        std::vector<std::string> recentFiles;
        //The file the molecule was opened from or saved to, if any, and the format it was written in
        std::string currentFile;
        //Every molecule of the file opened (an SD file's records, an XYZ trajectory's frames), and the one shown
        std::vector<Chem::Structure> fileRecords;
        size_t fileRecord = 0;
        void ShowRecord(size_t record);
        //For the inputs of other programs written by Save
        std::string writeMethod = "HF";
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
    //The molecule editor's tools: the element, bond order and fragment drawn, hydrogens, clean-up with UFF,
    //the selection and the undo history
    class BuilderPanel {
    public:
        void Draw(ViewerContext &ctx);

    private:
        void DrawTools(ViewerContext &ctx);
        void DrawElements(ViewerContext &ctx);
        void DrawFragments(ViewerContext &ctx);
        void DrawSelection(ViewerContext &ctx);
        void DrawCleanUp(ViewerContext &ctx);
        //The value being typed into the selection's measurement, and which measurement it is of
        double mMeasureValue = 0.0;
        std::vector<size_t> mMeasureAtoms;
        bool mMeasureEditing = false;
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
        void DrawExcitedStates(ViewerContext &ctx, const CalculationRecord &record);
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
        //The orbitals listed: 0 for the reference's, k for the natural orbitals of density k - 1 of the record
        int mOrbitalSet = 0;
        //The density of the record the density buttons show
        int mDensity = 0;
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
