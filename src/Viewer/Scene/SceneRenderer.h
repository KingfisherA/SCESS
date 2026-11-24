#pragma once
//
#include <memory>
#include <vector>
#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>
//
#include "Dahlia/Graphics/GraphicsTypes.h"
#include "Dahlia/Utilities/Memory.h"
#include "Quantum/Molecule.h"
#include "Quantum/Structure/Structure.h"

namespace DH {
    class Buffer;
    class Camera3D;
    class CommandList;
    class GPUMesh;
    class GraphicsPipeline;
}

namespace SCESS::Viewer {
    class TriSurf;
    //
    //
    enum class MoleculeStyle : int {
        SpaceFill = 0,
        BallStick = 1
    };
    //
    //How the scene is drawn; edited by the molecule and orbital panels and the viewport toolbar
    struct SceneStyle {
        MoleculeStyle moleculeStyle = MoleculeStyle::BallStick;
        bool showMolecule = true;
        float moleculeOpacity = 1.0f;
        bool showAtomLabels = false;
        bool wireframe = false;
        glm::vec3 background{0.055f, 0.06f, 0.07f};

        bool showIsosurface = true;
        float isosurfaceOpacity = 0.85f;
        glm::vec3 positiveLobe{0.86f, 0.20f, 0.18f};
        glm::vec3 negativeLobe{0.18f, 0.42f, 0.90f};
    };
    //
    //
    //Draws the molecule (instanced atom spheres and two-tone bonds) and the two lobes of an orbital isosurface
    class SceneRenderer {
    public:
        //targetLayout: attachment formats of the framebuffer the scene is drawn into
        explicit SceneRenderer(const DH::RenderTargetLayout &targetLayout);
        ~SceneRenderer();

        void Init();
        void Destroy();

        //Records the scene's draws. Must be called inside a render pass targeting a framebuffer with the layout
        //given to the constructor.
        void Render(DH::CommandList &cmd, const DH::Camera3D &cam, const glm::mat4 &projectionMatrix);

        /**
         * The molecule drawn. With bonds (e.g. the molecule editor's, with their orders) those are drawn; without,
         * the bonds given before are kept if the molecule has the same atoms (a new geometry of it, e.g. during a
         * geometry optimisation), otherwise they are found from the distances.
         */
        void SetMolecule(std::shared_ptr<const Molecule> molecule,
                         const std::vector<Chem::StructBond> *bonds = nullptr);
        [[nodiscard]] const Molecule *GetMolecule() const { return mMolecule.get(); }
        [[nodiscard]] const std::vector<Chem::StructBond> &GetBonds() const { return mBonds; }

        //How strongly each atom is highlighted: 0 not, 1 under the mouse, 2 selected; and the bonds highlighted
        void SetHighlights(std::vector<uint8_t> atoms, std::vector<std::pair<size_t, size_t> > bonds);

        //Copies the triangles of both lobes for drawing
        void SetIsosurface(const TriSurf &positive, const TriSurf &negative);
        void ClearIsosurface();
        [[nodiscard]] bool HasIsosurface() const;

        [[nodiscard]] SceneStyle &Style() { return mStyle; }
        [[nodiscard]] const SceneStyle &Style() const { return mStyle; }
        //Call after changing the molecule style so the atom sizes are updated
        void OnMoleculeStyleChanged();

        //Drawn radius of an atom in bohr
        [[nodiscard]] float AtomRadius(size_t atom) const;
        //Centre of the molecule's bounding box and the radius of a sphere around it holding every atom, in bohr
        [[nodiscard]] glm::vec3 MoleculeCentre() const;
        [[nodiscard]] float MoleculeRadius() const;

    private:
        //A vertex buffer whose contents are replaced from the CPU. Uploads are queued and applied by Flush() at the
        //start of Render(), before any draws are recorded, so a frame's draws always match its buffer contents.
        struct DynamicVertexBuffer {
            sRef<DH::Buffer> buffer;
            std::vector<float> pending;
            bool dirty = false;
            uint32_t elementCount = 0;
            uint32_t floatsPerElement = 0;

            void Queue(const float *data, size_t floatCount);
            void Flush();
        };

        void CreatePipelines();
        void UploadMolecule();
        //A unit vector perpendicular to a bond, in the plane of a neighbouring atom (towards it), for drawing
        //multiple bonds; the view direction is used when the bond has no neighbours
        [[nodiscard]] glm::vec3 BondPlaneOffset(const Chem::StructBond &bond, const glm::vec3 &viewDirection) const;

        DH::RenderTargetLayout mTargetLayout;
        sRef<DH::GraphicsPipeline> mMoleculePipeline, mBondPipeline;
        //Polygon mode is pipeline state, so the wireframe isosurface needs its own pipeline
        sRef<DH::GraphicsPipeline> mIsosurfacePipeline, mIsosurfaceWirePipeline;
        sRef<DH::GPUMesh> mAtomMesh, mBondMesh;

        std::shared_ptr<const Molecule> mMolecule;
        std::vector<Chem::StructBond> mBonds;
        //Whether mBonds were given (rather than found from the distances)
        bool mExplicitBonds = false;
        std::vector<std::vector<size_t> > mNeighbours;
        std::vector<uint8_t> mAtomHighlights;
        std::vector<std::pair<size_t, size_t> > mBondHighlights;
        //Per atom instance data, see UploadMolecule()
        DynamicVertexBuffer mMoleculeBuffer;
        DynamicVertexBuffer mPositiveBuffer, mNegativeBuffer;

        SceneStyle mStyle;
    };
    //
    //
}
