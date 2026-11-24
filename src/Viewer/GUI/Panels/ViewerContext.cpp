#include "Panels.h"
//
#include <algorithm>
#include <array>
#include <boost/filesystem.hpp>
#include <ImGui/imgui.h>
#include <ImGui/imgui_internal.h>
//
#include "Quantum/IO/MoleculeIO.h"
#include "Resources/AssetFolder.h"
#include "Viewer/GUI/Widgets.h"
#include "Viewer/Session/ForceFieldTool.h"
#include "Viewer/Session/Methods.h"
#include "Viewer/Session/MoleculeEditor.h"
#include "Viewer/Scene/OrbitalSurface.h"
#include "Viewer/Scene/SceneRenderer.h"

namespace SCESS::Viewer {
    namespace {
        constexpr size_t MAX_RECENT_FILES = 8;

        constexpr std::array EXAMPLES = {
            ExampleMolecule{"Hydrogen", &Molecule::GenerateHydrogenMolecule},
            ExampleMolecule{"Lithium Hydride", &Molecule::GenerateLithiumHydrideMolecule},
            ExampleMolecule{"Water", &Molecule::GenerateWaterMolecule},
            ExampleMolecule{"Ammonia", &Molecule::GenerateAmmoniaMolecule},
            ExampleMolecule{"Methane", &Molecule::GenerateMethaneMolecule},
            ExampleMolecule{"Carbon Monoxide", &Molecule::GenerateCOMolecule},
            ExampleMolecule{"Ethene", &Molecule::GenerateEtheneMolecule},
            //Relativistic examples (Dirac-Hartree-Fock): noble gases and a heavy metal
            ExampleMolecule{"Helium atom", &Molecule::GenerateHeliumAtom},
            ExampleMolecule{"Neon atom", &Molecule::GenerateNeonAtom},
            ExampleMolecule{"Argon atom", &Molecule::GenerateArgonAtom},
            ExampleMolecule{"Krypton atom", &Molecule::GenerateKryptonAtom},
            ExampleMolecule{"Xenon atom", &Molecule::GenerateXenonAtom},
            ExampleMolecule{"Silver atom", &Molecule::GenerateSilverAtom},
            ExampleMolecule{"Silver Hydride", &Molecule::GenerateSilverHydrideMolecule},
        };
    }

    void SetNextPanelClass() {
        ImGuiWindowClass windowClass;
        windowClass.DockNodeFlagsOverrideSet = ImGuiDockNodeFlags_NoCloseButton;
        ImGui::SetNextWindowClass(&windowClass);
    }

    std::span<const ExampleMolecule> ExampleMolecules() {
        return EXAMPLES;
    }

    std::vector<std::string> AssetMoleculeFiles() {
        namespace fs = boost::filesystem;
        std::vector<std::string> files;
        const fs::path folder = Res::AssetsFolder::Get().GetResourcePath("Molecules");
        boost::system::error_code ec;
        for (fs::directory_iterator it(folder, ec), end; !ec && it != end; it.increment(ec))
            if (fs::is_regular_file(it->path(), ec) && IO::IsReadable(std::filesystem::path(it->path().string())))
                files.push_back(it->path().string());
        std::ranges::sort(files);
        return files;
    }

    void ViewerContext::SetMolecule(std::shared_ptr<const Molecule> molecule, const std::string &name,
                                    const std::vector<Chem::StructBond> *bonds) {
        if (session.IsRunning() || !molecule)
            return;
        const bool changed = molecule != session.GetMoleculePtr();
        session.SetMolecule(std::move(molecule), name);
        if (!changed)
            return;
        surface.Clear(renderer);
        renderer.SetMolecule(session.GetMoleculePtr(), bonds);
        if (frameMolecule)
            frameMolecule();
    }

    void ViewerContext::UpdateGeometry(std::shared_ptr<const Molecule> molecule,
                                       const std::vector<Chem::StructBond> *bonds) {
        if (session.IsRunning() || !molecule || molecule == session.GetMoleculePtr())
            return;
        session.UpdateGeometry(molecule);
        //An orbital isosurface is of the geometry it was calculated on
        surface.Clear(renderer);
        renderer.SetMolecule(std::move(molecule), bonds);
    }

    void ViewerContext::RevertForceField() {
        const std::shared_ptr<const Molecule> original = forceField.OriginalGeometry();
        if (!original || session.IsRunning())
            return;
        forceField.Reset();
        UpdateGeometry(original);
    }

    void ViewerContext::NewMolecule() {
        if (session.IsRunning())
            return;
        Chem::Structure empty;
        empty.SetTitle("New molecule");
        fileRecords.clear();
        currentFile.clear();
        editor.SetStructure(*this, std::move(empty), "New molecule");
        editor.editMode = true;
    }

    bool ViewerContext::OpenFile(std::string &error) {
        const std::string filters = IO::DialogFilterList(false);
        const std::optional<std::string> path = Widgets::OpenFileDialog(filters.c_str());
        if (!path)
            return true;
        return LoadFile(*path, error);
    }

    bool ViewerContext::LoadFile(const std::string &path, std::string &error) {
        if (session.IsRunning()) {
            error = "A molecule cannot be loaded while a calculation is running.";
            return false;
        }
        const std::string fileName = boost::filesystem::path(path).filename().string();
        try {
            IO::ReadResult read = IO::Read(std::filesystem::path(path));
            fileRecords = std::move(read.structures);
            fileRecord = 0;
            const IO::FileFormat *format = IO::DetectFormat(std::filesystem::path(path));
            currentFile = format && format->CanWrite() ? path : "";
            const Chem::Structure &first = fileRecords.front();
            editor.SetStructure(*this, first, first.Title().empty() ? boost::filesystem::path(path).stem().string()
                                                                    : first.Title());
            error.clear();
            for (const std::string &warning: read.warnings)
                error += (error.empty() ? "" : " ") + warning + ".";
            if (fileRecords.size() > 1)
                error += (error.empty() ? "" : " ") + fileName + " holds " + std::to_string(fileRecords.size()) +
                        " molecules: choose one in the Molecule panel.";
        } catch (const std::exception &e) {
            error = std::string("Could not load ") + fileName + ": " + e.what();
            std::erase(recentFiles, path);
            return false;
        }

        std::erase(recentFiles, path);
        recentFiles.insert(recentFiles.begin(), path);
        if (recentFiles.size() > MAX_RECENT_FILES)
            recentFiles.resize(MAX_RECENT_FILES);
        return true;
    }

    void ViewerContext::ShowRecord(size_t record) {
        if (record >= fileRecords.size() || session.IsRunning())
            return;
        fileRecord = record;
        const Chem::Structure &s = fileRecords[record];
        editor.SetStructure(*this, s, s.Title().empty() ? "Molecule " + std::to_string(record + 1) : s.Title());
    }

    bool ViewerContext::Save(std::string &error) {
        if (currentFile.empty())
            return SaveAs(error);
        return SaveFile(currentFile, error);
    }

    bool ViewerContext::SaveAs(std::string &error) {
        const std::string filters = IO::DialogFilterList(true, false);
        const std::optional<std::string> path = Widgets::SaveFileDialog(filters.c_str(), "mol");
        if (!path)
            return true;
        return SaveFile(*path, error);
    }

    bool ViewerContext::SaveFile(const std::string &path, std::string &error) {
        if (!session.GetMolecule()) {
            error = "There is no molecule to save.";
            return false;
        }
        try {
            const IO::WriteOptions options{GetInfo(session.Settings().method).name, session.Settings().basis};
            IO::Write(std::filesystem::path(path), editor.StructureToSave(session), nullptr, options);
        } catch (const std::exception &e) {
            error = std::string("Could not save ") + boost::filesystem::path(path).filename().string() + ": " +
                    e.what();
            return false;
        }
        currentFile = path;
        std::erase(recentFiles, path);
        recentFiles.insert(recentFiles.begin(), path);
        if (recentFiles.size() > MAX_RECENT_FILES)
            recentFiles.resize(MAX_RECENT_FILES);
        error.clear();
        return true;
    }
}
