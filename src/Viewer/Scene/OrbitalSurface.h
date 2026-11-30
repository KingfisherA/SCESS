#pragma once
//
#include <filesystem>
#include <memory>
#include <string>
#include <glm/vec3.hpp>
//
#include "Quantum/HF/SpinorGrid.h"
#include "Viewer/Isosurfaces/Isosurfaces.h"
#include "Viewer/Session/CalculationRecord.h"

namespace SCESS::Viewer {
    class SceneRenderer;
    //
    //
    struct IsosurfaceSettings {
        //|psi| of the surface
        float isovalue = 0.05f;
        //Grid points along each side of the sampling box
        int resolution = 50;
        //Size the box to the molecule plus a margin
        bool autoBox = true;
        //Half the side of the sampling box in bohr, when not automatic
        float boxHalfWidth = 6.0f;
        //What is plotted of a Dirac-Hartree-Fock spinor
        HF::SpinorComponent spinorComponent = HF::SpinorComponent::Magnitude;

        static constexpr int MIN_RESOLUTION = 10;
        //The field is allocated as resolution^3 floats
        static constexpr int MAX_RESOLUTION = 250;
    };
    //
    //
    //Generates the isosurface of a molecular orbital (both lobes) on worker threads and hands it to the renderer
    class OrbitalSurface {
    public:
        enum class State {
            Empty,
            Generating,
            Ready,
            //The orbital never reaches the isovalue inside the box
            NoSurface
        };

        ~OrbitalSurface();

        //Starts generating the surface of an orbital. centre and radius describe the molecule (for the box).
        void Show(std::shared_ptr<const OrbitalSet> orbitals, int spin, int orbital,
                  const glm::vec3 &centre, float radius);
        //Starts generating the surface of a density (or density difference) P over the basis set of basisSource:
        //positive and negative lobes at +-isovalue
        void ShowDensity(std::shared_ptr<const OrbitalSet> basisSource, std::shared_ptr<const Eigen::MatrixXd> P,
                         std::string label, const glm::vec3 &centre, float radius);
        //Writes what is shown (an orbital or a density; not a DHF spinor) on a cube grid around molecule.
        //Returns false with the reason in error.
        bool ExportCube(const std::filesystem::path &path, const Molecule &molecule, std::string &error) const;
        //Regenerates the current orbital after the settings changed. Only the surfaces are recalculated if the
        //grid is unchanged (e.g. a new isovalue).
        void Regenerate();
        void Cancel();
        //Removes the surface (and the selection)
        void Clear(SceneRenderer &renderer);

        //Call every frame: uploads a finished surface to the renderer. Returns true when one was uploaded.
        bool Update(SceneRenderer &renderer);

        [[nodiscard]] State GetState() const { return mState; }
        [[nodiscard]] bool IsGenerating() const { return mState == State::Generating; }
        [[nodiscard]] const std::shared_ptr<const OrbitalSet> &GetOrbitals() const { return mOrbitals; }
        [[nodiscard]] int GetSpin() const { return mSpin; }
        [[nodiscard]] int GetOrbital() const { return mOrbital; }
        [[nodiscard]] bool IsShowing(const OrbitalSet *orbitals, int spin, int orbital) const {
            return !mDensity && mOrbitals.get() == orbitals && mSpin == spin && mOrbital == orbital;
        }
        [[nodiscard]] bool IsShowingDensity(const Eigen::MatrixXd *P) const { return mDensity && mDensity.get() == P; }
        [[nodiscard]] bool IsDensity() const { return mDensity != nullptr; }
        [[nodiscard]] const std::string &DensityLabel() const { return mDensityLabel; }

        [[nodiscard]] IsosurfaceSettings &Settings() { return mSettings; }
        //Half the side of the box the current surface is sampled in
        [[nodiscard]] float GetBoxHalfWidth() const { return mHalfWidth; }
        [[nodiscard]] size_t GetTriangleCount() const { return mTriangleCount; }

    private:
        void StopWorkers();
        void StartField();
        void StartSurfaces();

        IsosurfaceSettings mSettings;

        std::shared_ptr<const OrbitalSet> mOrbitals;
        int mSpin = 0, mOrbital = -1;
        //Set when a density is shown (mOrbitals then only provides the basis set)
        std::shared_ptr<const Eigen::MatrixXd> mDensity;
        std::string mDensityLabel;
        glm::vec3 mMoleculeCentre{0.0f};
        float mMoleculeRadius = 1.0f;

        //The grid the field was evaluated on
        std::shared_ptr<ScalarField> mField;
        int mFieldResolution = 0;
        HF::SpinorComponent mFieldComponent = HF::SpinorComponent::Magnitude;
        float mHalfWidth = 0.0f;

        TriSurf mPositive, mNegative;
        State mState = State::Empty;
        size_t mTriangleCount = 0;
    };
    //
    //
}
