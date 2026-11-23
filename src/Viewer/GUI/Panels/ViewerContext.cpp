#include "Panels.h"
//
#include <algorithm>
#include <array>
#include <boost/filesystem.hpp>
#include <ImGui/imgui.h>
#include <ImGui/imgui_internal.h>
//
#include "Resources/AssetFolder.h"
#include "Viewer/GUI/Widgets.h"
#include "Viewer/Session/ForceFieldTool.h"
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
            if (fs::is_regular_file(it->path(), ec) && it->path().extension() == ".xyz")
                files.push_back(it->path().string());
        std::ranges::sort(files);
        return files;
    }

    void ViewerContext::SetMolecule(std::shared_ptr<const Molecule> molecule, const std::string &name) {
        if (session.IsRunning() || !molecule)
            return;
        const bool changed = molecule != session.GetMoleculePtr();
        session.SetMolecule(std::move(molecule), name);
        if (!changed)
            return;
        surface.Clear(renderer);
        renderer.SetMolecule(session.GetMoleculePtr());
        if (frameMolecule)
            frameMolecule();
    }

    void ViewerContext::UpdateGeometry(std::shared_ptr<const Molecule> molecule) {
        if (session.IsRunning() || !molecule || molecule == session.GetMoleculePtr())
            return;
        session.UpdateGeometry(molecule);
        //An orbital isosurface is of the geometry it was calculated on
        surface.Clear(renderer);
        renderer.SetMolecule(std::move(molecule));
    }

    void ViewerContext::RevertForceField() {
        const std::shared_ptr<const Molecule> original = forceField.OriginalGeometry();
        if (!original || session.IsRunning())
            return;
        forceField.Reset();
        UpdateGeometry(original);
    }

    bool ViewerContext::OpenXYZ(std::string &error) {
        const std::optional<std::string> path = Widgets::OpenFileDialog("xyz");
        if (!path)
            return true;
        return LoadXYZ(*path, error);
    }

    bool ViewerContext::LoadXYZ(const std::string &path, std::string &error) {
        if (session.IsRunning()) {
            error = "A molecule cannot be loaded while a calculation is running.";
            return false;
        }
        try {
            Molecule molecule = Molecule::LoadFromXYZ(path);
            if (molecule.GetNoAtoms() == 0)
                throw std::runtime_error("The file has no atoms");
            SetMolecule(std::make_shared<const Molecule>(std::move(molecule)),
                        boost::filesystem::path(path).stem().string());
        } catch (const std::exception &e) {
            error = std::string("Could not load ") + boost::filesystem::path(path).filename().string() + ": " +
                    e.what();
            std::erase(recentFiles, path);
            return false;
        }

        std::erase(recentFiles, path);
        recentFiles.insert(recentFiles.begin(), path);
        if (recentFiles.size() > MAX_RECENT_FILES)
            recentFiles.resize(MAX_RECENT_FILES);
        error.clear();
        return true;
    }
}
