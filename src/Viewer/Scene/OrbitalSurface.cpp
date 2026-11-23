#include "OrbitalSurface.h"
//
#include <algorithm>
//
#include "Quantum/Basis/CGF.h"
#include "Quantum/HF/DHF.h"
#include "Viewer/Scene/SceneRenderer.h"

namespace SCESS::Viewer {
    namespace {
        //Space around the molecule in the automatic box, in bohr
        constexpr float AUTO_BOX_MARGIN = 4.0f;
    }

    OrbitalSurface::~OrbitalSurface() {
        StopWorkers();
    }

    void OrbitalSurface::StopWorkers() {
        mPositive.Stop();
        mNegative.Stop();
        if (mField)
            mField->Stop();
    }

    void OrbitalSurface::Show(std::shared_ptr<const OrbitalSet> orbitals, int spin, int orbital,
                              const glm::vec3 &centre, float radius) {
        if (!orbitals || spin < 0 || spin >= (int) orbitals->spins.size() || orbital < 0 ||
            orbital >= (int) orbitals->spins[spin].energies.size())
            return;

        StopWorkers();
        mOrbitals = std::move(orbitals);
        mSpin = spin;
        mOrbital = orbital;
        mMoleculeCentre = centre;
        mMoleculeRadius = radius;
        StartField();
    }

    void OrbitalSurface::Regenerate() {
        if (!mOrbitals || mOrbital < 0)
            return;
        mSettings.resolution = std::clamp(mSettings.resolution, IsosurfaceSettings::MIN_RESOLUTION,
                                          IsosurfaceSettings::MAX_RESOLUTION);
        const float halfWidth = mSettings.autoBox ? mMoleculeRadius + AUTO_BOX_MARGIN : mSettings.boxHalfWidth;

        StopWorkers();
        //A spinor's field depends on the component plotted
        const bool sameComponent = !mOrbitals->spinors || mFieldComponent == mSettings.spinorComponent;
        if (mField && mFieldResolution == mSettings.resolution && halfWidth == mHalfWidth && sameComponent)
            StartSurfaces();
        else
            StartField();
    }

    void OrbitalSurface::Cancel() {
        if (mState != State::Generating)
            return;
        StopWorkers();
        //The field may be incomplete
        mField.reset();
        mState = mTriangleCount != 0 ? State::Ready : State::Empty;
    }

    void OrbitalSurface::Clear(SceneRenderer &renderer) {
        StopWorkers();
        mField.reset();
        mOrbitals.reset();
        mSpin = 0;
        mOrbital = -1;
        mTriangleCount = 0;
        mState = State::Empty;
        renderer.ClearIsosurface();
    }

    void OrbitalSurface::StartField() {
        mSettings.resolution = std::clamp(mSettings.resolution, IsosurfaceSettings::MIN_RESOLUTION,
                                          IsosurfaceSettings::MAX_RESOLUTION);
        mHalfWidth = mSettings.autoBox ? mMoleculeRadius + AUTO_BOX_MARGIN : mSettings.boxHalfWidth;
        mFieldResolution = mSettings.resolution;

        //The sampling box is centred on the origin, so the orbital is sampled about the molecule's centre and the
        //surfaces moved back afterwards (see Update). The lambda keeps the orbitals (and their basis set, which
        //the wavefunction refers to) alive while the field is evaluated.
        std::function<float(float, float, float)> psi;
        if (mOrbitals->spinors) {
            mFieldComponent = mSettings.spinorComponent;
            psi = HF::SpinorEvaluator::Field(mOrbitals->spinors->evaluator,
                                             mOrbitals->spinors->coefficients.col(mOrbital), mFieldComponent,
                                             HF::SPEED_OF_LIGHT);
        } else {
            const OrbitalSpin &spin = mOrbitals->spins[mSpin];
            psi = GenerateMolecularWavefunction<float>(spin.coefficients.col(mOrbital), mOrbitals->basis);
        }
        mField = std::make_shared<ScalarField>();
        mField->Initilise((size_t) mFieldResolution,
                          [psi = std::move(psi), keepAlive = mOrbitals, c = mMoleculeCentre](
                      float x, float y, float z) mutable {
                              return psi(x + c.x, y + c.y, z + c.z);
                          }, mHalfWidth);
        mField->Evaluate(true);
        StartSurfaces();
    }

    void OrbitalSurface::StartSurfaces() {
        const float isovalue = std::max(std::abs(mSettings.isovalue), 1e-8f);
        mPositive.Initilise(mField, mHalfWidth, isovalue);
        mNegative.Initilise(mField, mHalfWidth, -isovalue);
        mPositive.Evaluate(true);
        mNegative.Evaluate(true);
        mState = State::Generating;
    }

    bool OrbitalSurface::Update(SceneRenderer &renderer) {
        if (mState != State::Generating || !mPositive.HasFinished() || !mNegative.HasFinished())
            return false;

        for (TriSurf *surface: {&mPositive, &mNegative})
            for (auto &triangle: surface->GetTriangles())
                for (uint8_t v = 0; v < 3; v++)
                    triangle[v] += mMoleculeCentre;

        mTriangleCount = mPositive.GetTriangles().size() + mNegative.GetTriangles().size();
        renderer.SetIsosurface(mPositive, mNegative);
        mState = mTriangleCount == 0 ? State::NoSurface : State::Ready;
        return true;
    }
}
