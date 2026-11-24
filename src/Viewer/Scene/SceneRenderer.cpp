#include "SceneRenderer.h"
//
#include <algorithm>
#include <cfloat>
#include <optional>
#ifndef GLM_ENABLE_EXPERIMENTAL // Defined by the Dahlia target
#define GLM_ENABLE_EXPERIMENTAL
#endif
#include <glm/gtx/transform.hpp>
//
#include "Dahlia/Graphics/Buffer.h"
#include "Dahlia/Graphics/CommandList.h"
#include "Dahlia/Graphics/GPUMesh.h"
#include "Dahlia/Graphics/GraphicsPipeline.h"
#include "Dahlia/Graphics/ShaderModule.h"
#include "Dahlia/Maths/Geometry.h"
#include "Dahlia/Scene/Camera3D.h"
//
#include "Resources/ShaderSources.h"
#include "Viewer/GUI/AtomDraw.h"
#include "Viewer/Isosurfaces/Isosurfaces.h"
#include "Viewer/Scene/Elements.h"

namespace SCESS::Viewer {
    using namespace DH;

    //Push constant blocks; each matches the block declared in both stages of its shader (std140 layout)
    namespace {
        //Resources/Shaders/MoleculeDiffuse.*
        struct MoleculePushConstants {
            glm::mat4 pvMatrix;
            glm::vec4 lightPos;
            glm::vec4 params; //x = opacity
        };

        //Resources/Shaders/IsosurfaceDiffuse.*
        struct IsosurfacePushConstants {
            glm::mat4 pvMatrix;
            glm::vec4 lightPos;
            glm::vec4 colour; //a = opacity
        };

        //Resources/Shaders/BondDiffuse.*
        struct BondPushConstants {
            glm::mat4 mvpMatrix;
            glm::vec4 colour; //a = opacity
            glm::vec4 lightModel; //xyz = direction to the light in model space
        };

        //Floats per atom in the molecule instance buffer: (scale) (translation xyz) (colour rgb) (highlight)
        constexpr uint32_t MOLECULE_INSTANCE_FLOATS = 8;
        //Vertex buffer binding for the molecule instance data. GPUMesh::Draw binds the mesh's own attributes to
        //bindings 0-2, so this must lie outside that range.
        constexpr uint32_t MOLECULE_INSTANCE_BINDING = 3;

        //Fractions of the van der Waals radius drawn for each style
        constexpr float SPACE_FILL_SCALE = 0.6f;
        constexpr float BALL_STICK_SCALE = 0.22f;
        constexpr float BOND_RADIUS = 0.17f;
        //The highlight colour (Theme::Colour::Accent)
        constexpr glm::vec3 HIGHLIGHT{0.33f, 0.62f, 0.90f};

        glm::vec3 ToGLM(const Eigen::Vector3d &v) {
            return {(float) v.x(), (float) v.y(), (float) v.z()};
        }
    }

    void SceneRenderer::DynamicVertexBuffer::Queue(const float *data, size_t floatCount) {
        pending.assign(data, data + floatCount);
        dirty = true;
    }

    void SceneRenderer::DynamicVertexBuffer::Flush() {
        if (!dirty)
            return;
        dirty = false;

        const size_t bytes = pending.size() * sizeof(float);
        elementCount = (uint32_t) (pending.size() / floatsPerElement);
        if (bytes == 0)
            return;

        if (buffer == nullptr)
            buffer = Buffer::Create({bytes, BufferUsage::Vertex, BufferMemory::Dynamic}, pending.data());
        else if (buffer->GetSize() != bytes)
            buffer->Resize(bytes, pending.data());
        else
            buffer->Update(pending.data(), bytes);
    }

    SceneRenderer::SceneRenderer(const RenderTargetLayout &targetLayout) : mTargetLayout(targetLayout) {
        mMoleculeBuffer.floatsPerElement = MOLECULE_INSTANCE_FLOATS;
        //One vertex is three floats
        mPositiveBuffer.floatsPerElement = 3;
        mNegativeBuffer.floatsPerElement = 3;
    }

    SceneRenderer::~SceneRenderer() = default;

    void SceneRenderer::Init() {
        mAtomMesh = GPUMesh::Create(Geometry::CreateQuadsphere(1.0f, 30));
        //Unit length along z; each half bond is scaled to its length
        mBondMesh = GPUMesh::Create(Geometry::CreateCylinder(BOND_RADIUS, 1.0f, 24));
        CreatePipelines();
    }

    void SceneRenderer::Destroy() {
        mMoleculePipeline.reset();
        mBondPipeline.reset();
        mIsosurfacePipeline.reset();
        mIsosurfaceWirePipeline.reset();
        mAtomMesh.reset();
        mBondMesh.reset();
        mMoleculeBuffer.buffer.reset();
        mPositiveBuffer.buffer.reset();
        mNegativeBuffer.buffer.reset();
    }

    void SceneRenderer::CreatePipelines() {
        namespace Shaders = SCESS::Res::ShaderSources;

        //State shared by every pipeline: depth tested, no face culling (the isosurface winding is not consistent),
        //and alpha blending so the opacity sliders work
        GraphicsPipelineDesc base;
        base.topology = PrimitiveTopology::Triangles;
        base.raster.cullMode = CullMode::None;
        base.depth = {true, true, CompareOp::Less};
        base.blend = BlendPreset::Alpha;
        base.targetLayout = mTargetLayout;

        //Every shader only reads positions from the mesh (location 0)
        const VertexBinding positionBinding{GPUMesh::POSITION_LOCATION, 3 * sizeof(float), false};
        const VertexAttribute positionAttribute{GPUMesh::POSITION_LOCATION, GPUMesh::POSITION_LOCATION,
                                                Format::RGB32F, 0};

        //Atoms: an instanced sphere, one instance per atom
        {
            GraphicsPipelineDesc desc = base;
            desc.vertexShader = ShaderModule::Create(ShaderStage::Vertex, Shaders::GetMoleculeDiffuseVert());
            desc.fragmentShader = ShaderModule::Create(ShaderStage::Fragment, Shaders::GetMoleculeDiffuseFrag());
            desc.vertexBindings = {
                positionBinding,
                {MOLECULE_INSTANCE_BINDING, MOLECULE_INSTANCE_FLOATS * sizeof(float), true}
            };
            desc.vertexAttributes = {
                positionAttribute,
                // Atom Scale
                {1, MOLECULE_INSTANCE_BINDING, Format::R32F, 0},
                // Atom Translation
                {2, MOLECULE_INSTANCE_BINDING, Format::RGB32F, 1 * sizeof(float)},
                // Atom Colour
                {3, MOLECULE_INSTANCE_BINDING, Format::RGB32F, 4 * sizeof(float)},
                // Highlight
                {4, MOLECULE_INSTANCE_BINDING, Format::R32F, 7 * sizeof(float)}
            };
            desc.pushConstantSize = sizeof(MoleculePushConstants);
            mMoleculePipeline = GraphicsPipeline::Create(desc);
        }

        //Bonds: a cylinder drawn once per half bond
        {
            GraphicsPipelineDesc desc = base;
            desc.vertexShader = ShaderModule::Create(ShaderStage::Vertex, Shaders::GetBondDiffuseVert());
            desc.fragmentShader = ShaderModule::Create(ShaderStage::Fragment, Shaders::GetBondDiffuseFrag());
            desc.vertexBindings = {positionBinding};
            desc.vertexAttributes = {positionAttribute};
            desc.pushConstantSize = sizeof(BondPushConstants);
            mBondPipeline = GraphicsPipeline::Create(desc);
        }

        //Isosurfaces: unindexed triangle lists, solid or wireframe
        {
            GraphicsPipelineDesc desc = base;
            desc.vertexShader = ShaderModule::Create(ShaderStage::Vertex, Shaders::GetIsosurfaceDiffuseVert());
            desc.fragmentShader = ShaderModule::Create(ShaderStage::Fragment, Shaders::GetIsosurfaceDiffuseFrag());
            desc.vertexBindings = {positionBinding};
            desc.vertexAttributes = {positionAttribute};
            desc.pushConstantSize = sizeof(IsosurfacePushConstants);
            mIsosurfacePipeline = GraphicsPipeline::Create(desc);

            desc.raster.polygonMode = PolygonMode::Lines;
            mIsosurfaceWirePipeline = GraphicsPipeline::Create(desc);
        }
    }

    void SceneRenderer::Render(CommandList &cmd, const Camera3D &cam, const glm::mat4 &projectionMatrix) {
        mMoleculeBuffer.Flush();
        mPositiveBuffer.Flush();
        mNegativeBuffer.Flush();

        const glm::mat4 pvMatrix = projectionMatrix * cam.GetViewMatrix();
        const glm::vec4 lightPos(cam.GetActualPosition(), 0.0f);
        const glm::vec3 lightDir = glm::length(glm::vec3(lightPos)) > 1e-6f
                                       ? glm::normalize(glm::vec3(lightPos))
                                       : glm::vec3(0.0f, 0.0f, 1.0f);

        const bool drawMolecule = mMolecule != nullptr && mStyle.showMolecule && mStyle.moleculeOpacity > 0.0f;

        if (drawMolecule && mMoleculeBuffer.elementCount != 0) {
            cmd.BindPipeline(*mMoleculePipeline);
            cmd.PushConstants(MoleculePushConstants{pvMatrix, lightPos, {mStyle.moleculeOpacity, 0.0f, 0.0f, 0.0f}});
            cmd.BindVertexBuffer(MOLECULE_INSTANCE_BINDING, *mMoleculeBuffer.buffer);
            mAtomMesh->Draw(cmd, mMoleculeBuffer.elementCount);
        }

        if (drawMolecule && mStyle.moleculeStyle == MoleculeStyle::BallStick && !mBonds.empty()) {
            cmd.BindPipeline(*mBondPipeline);
            //Each bond is two half cylinders coloured by the atom at their end, scaled in radius
            const auto drawHalf = [&](const glm::vec3 &from, const glm::vec3 &to, const glm::vec3 &colour,
                                      float radius) {
                const glm::vec3 dir = to - from;
                const float length = glm::length(dir);
                if (length < 1e-6f)
                    return;
                //CalculateBondRotMatrix is singular for a bond along -z; turn the cylinder over instead
                const glm::mat3 rotation = dir.z / length < -0.99999f
                                               ? glm::mat3(1.0f, 0.0f, 0.0f, 0.0f, -1.0f, 0.0f, 0.0f, 0.0f, -1.0f)
                                               : CalculateBondRotMatrix(dir / length, {0.0f, 0.0f, 1.0f});
                const glm::mat4 model = glm::translate(from + dir * 0.5f) * glm::mat4(rotation) *
                                        glm::scale(glm::vec3(radius, radius, length));
                const glm::vec3 lightModel = glm::transpose(rotation) * lightDir;
                cmd.PushConstants(BondPushConstants{
                    pvMatrix * model, glm::vec4(colour, mStyle.moleculeOpacity), glm::vec4(lightModel, 0.0f)
                });
                mBondMesh->Draw(cmd);
            };

            const glm::vec3 viewDirection = glm::normalize(cam.GetActualPosition() - cam.GetCentrePosition());
            for (const Chem::StructBond &bond: mBonds) {
                if (bond.a >= mMolecule->GetNoAtoms() || bond.b >= mMolecule->GetNoAtoms())
                    continue;
                const Atom &a1 = mMolecule->GetAtom(bond.a);
                const Atom &a2 = mMolecule->GetAtom(bond.b);
                const glm::vec3 p1 = ToGLM(a1.GetPos()), p2 = ToGLM(a2.GetPos());
                const bool highlighted = std::ranges::find(mBondHighlights, std::pair<size_t, size_t>(std::minmax(bond.a, bond.b))) !=
                                         mBondHighlights.end();
                const auto Colour = [&](const Atom &a) {
                    const glm::vec3 c = Elements::Get(a.GetAtomSymbol()).colour;
                    return highlighted ? glm::mix(c, HIGHLIGHT, 0.6f) : c;
                };
                const glm::vec3 c1 = Colour(a1), c2 = Colour(a2);
                //A cylinder offset sideways by `offset` (bohr), shortened to `fraction` of the bond about its middle
                const auto Cylinder = [&](float offset, float radius, float fraction = 1.0f) {
                    const glm::vec3 side = offset == 0.0f ? glm::vec3(0.0f)
                                                          : offset * BondPlaneOffset(bond, viewDirection);
                    const glm::vec3 mid = 0.5f * (p1 + p2) + side;
                    const glm::vec3 half = 0.5f * fraction * (p2 - p1);
                    drawHalf(mid - half, mid, c1, radius);
                    drawHalf(mid, mid + half, c2, radius);
                };
                switch (bond.order) {
                    case Chem::BondOrder::Single:
                        Cylinder(0.0f, 1.0f);
                        break;
                    case Chem::BondOrder::Double:
                        Cylinder(-0.14f, 0.55f);
                        Cylinder(0.14f, 0.55f);
                        break;
                    case Chem::BondOrder::Triple:
                        Cylinder(0.0f, 0.45f);
                        Cylinder(-0.2f, 0.45f);
                        Cylinder(0.2f, 0.45f);
                        break;
                    case Chem::BondOrder::Aromatic:
                        //A full bond and a thin, shorter one on the side of the ring
                        Cylinder(-0.05f, 0.8f);
                        Cylinder(0.2f, 0.35f, 0.6f);
                        break;
                }
            }
        }

        if (!mStyle.showIsosurface)
            return;
        const auto drawIsosurface = [&](const DynamicVertexBuffer &surface, const glm::vec3 &colour) {
            if (surface.elementCount == 0)
                return;
            cmd.PushConstants(IsosurfacePushConstants{pvMatrix, lightPos, glm::vec4(colour, mStyle.isosurfaceOpacity)});
            cmd.BindVertexBuffer(GPUMesh::POSITION_LOCATION, *surface.buffer);
            cmd.Draw(surface.elementCount);
        };

        cmd.BindPipeline(mStyle.wireframe ? *mIsosurfaceWirePipeline : *mIsosurfacePipeline);
        drawIsosurface(mPositiveBuffer, mStyle.positiveLobe);
        drawIsosurface(mNegativeBuffer, mStyle.negativeLobe);
    }

    void SceneRenderer::SetMolecule(std::shared_ptr<const Molecule> molecule,
                                    const std::vector<Chem::StructBond> *bonds) {
        const bool sameAtoms = mMolecule && molecule && mMolecule->GetNoAtoms() == molecule->GetNoAtoms() &&
                               std::ranges::equal(mMolecule->GetAtoms(), molecule->GetAtoms(), {},
                                                  &Atom::GetCharge, &Atom::GetCharge);
        mMolecule = std::move(molecule);
        if (bonds) {
            mBonds = *bonds;
            mExplicitBonds = true;
        } else if (!(mExplicitBonds && sameAtoms)) {
            mBonds.clear();
            mExplicitBonds = false;
            if (mMolecule)
                for (const BondPair &b: Elements::FindBonds(*mMolecule))
                    mBonds.push_back({b.atom1, b.atom2, Chem::BondOrder::Single});
        }
        const size_t n = mMolecule ? mMolecule->GetNoAtoms() : 0;
        mNeighbours.assign(n, {});
        for (const Chem::StructBond &b: mBonds)
            if (b.a < n && b.b < n) {
                mNeighbours[b.a].push_back(b.b);
                mNeighbours[b.b].push_back(b.a);
            }
        if (mAtomHighlights.size() != n)
            mAtomHighlights.assign(n, 0);
        ClearIsosurface();
        UploadMolecule();
    }

    void SceneRenderer::SetHighlights(std::vector<uint8_t> atoms, std::vector<std::pair<size_t, size_t> > bonds) {
        for (auto &[a, b]: bonds)
            std::tie(a, b) = std::minmax(a, b);
        if (mMolecule)
            atoms.resize(mMolecule->GetNoAtoms(), 0);
        mBondHighlights = std::move(bonds);
        if (atoms == mAtomHighlights)
            return;
        mAtomHighlights = std::move(atoms);
        UploadMolecule();
    }

    glm::vec3 SceneRenderer::BondPlaneOffset(const Chem::StructBond &bond, const glm::vec3 &viewDirection) const {
        const glm::vec3 p1 = ToGLM(mMolecule->GetAtom(bond.a).GetPos()), p2 = ToGLM(mMolecule->GetAtom(bond.b).GetPos());
        const glm::vec3 axis = glm::normalize(p2 - p1);
        //Towards a neighbour (an aromatic one for an aromatic bond, so the inner line is inside the ring)
        std::optional<glm::vec3> best;
        for (const size_t end: {bond.a, bond.b})
            for (const size_t n: mNeighbours[end]) {
                if (n == bond.a || n == bond.b)
                    continue;
                bool aromaticNeighbour = false;
                if (bond.order == Chem::BondOrder::Aromatic)
                    for (const Chem::StructBond &other: mBonds)
                        if (other.Joins(end, n) && other.order == Chem::BondOrder::Aromatic)
                            aromaticNeighbour = true;
                glm::vec3 v = ToGLM(mMolecule->GetAtom(n).GetPos()) - ToGLM(mMolecule->GetAtom(end).GetPos());
                v -= glm::dot(v, axis) * axis;
                if (glm::length(v) < 1e-4f)
                    continue;
                if (!best || aromaticNeighbour) {
                    best = glm::normalize(v);
                    if (aromaticNeighbour)
                        return *best;
                }
            }
        if (best)
            return *best;
        glm::vec3 side = glm::cross(axis, viewDirection);
        if (glm::length(side) < 1e-4f)
            side = glm::cross(axis, glm::vec3(0.0f, 1.0f, 0.0f));
        if (glm::length(side) < 1e-4f)
            side = glm::vec3(1.0f, 0.0f, 0.0f);
        return glm::normalize(side);
    }

    void SceneRenderer::OnMoleculeStyleChanged() {
        UploadMolecule();
    }

    float SceneRenderer::AtomRadius(size_t atom) const {
        if (!mMolecule || atom >= mMolecule->GetNoAtoms())
            return 0.0f;
        const float vdw = (float) Elements::Get(mMolecule->GetAtom(atom).GetAtomSymbol()).vdwRadius;
        return vdw * (mStyle.moleculeStyle == MoleculeStyle::SpaceFill ? SPACE_FILL_SCALE : BALL_STICK_SCALE);
    }

    void SceneRenderer::UploadMolecule() {
        if (!mMolecule) {
            mMoleculeBuffer.Queue(nullptr, 0);
            return;
        }

        std::vector<float> data(mMolecule->GetNoAtoms() * MOLECULE_INSTANCE_FLOATS);
        for (size_t i = 0; i < mMolecule->GetNoAtoms(); i++) {
            const Atom &a = mMolecule->GetAtom(i);
            const glm::vec3 colour = Elements::Get(a.GetAtomSymbol()).colour;
            float *atom = &data[i * MOLECULE_INSTANCE_FLOATS];
            atom[0] = AtomRadius(i);
            atom[1] = (float) a.GetPos().x();
            atom[2] = (float) a.GetPos().y();
            atom[3] = (float) a.GetPos().z();
            atom[4] = colour.x;
            atom[5] = colour.y;
            atom[6] = colour.z;
            atom[7] = i < mAtomHighlights.size() ? (float) mAtomHighlights[i] : 0.0f;
        }
        mMoleculeBuffer.Queue(data.data(), data.size());
    }

    void SceneRenderer::SetIsosurface(const TriSurf &positive, const TriSurf &negative) {
        const auto queue = [](DynamicVertexBuffer &buffer, const TriSurf &surface) {
            const auto &triangles = surface.GetTriangles();
            buffer.Queue(reinterpret_cast<const float *>(triangles.data()), triangles.size() * 3 * 3);
        };
        queue(mPositiveBuffer, positive);
        queue(mNegativeBuffer, negative);
    }

    void SceneRenderer::ClearIsosurface() {
        mPositiveBuffer.Queue(nullptr, 0);
        mNegativeBuffer.Queue(nullptr, 0);
    }

    bool SceneRenderer::HasIsosurface() const {
        //Pending uploads count as what will be drawn
        const auto has = [](const DynamicVertexBuffer &b) {
            return b.dirty ? !b.pending.empty() : b.elementCount != 0;
        };
        return has(mPositiveBuffer) || has(mNegativeBuffer);
    }

    glm::vec3 SceneRenderer::MoleculeCentre() const {
        if (!mMolecule || mMolecule->GetNoAtoms() == 0)
            return glm::vec3(0.0f);
        glm::vec3 lo(FLT_MAX), hi(-FLT_MAX);
        for (const Atom &a: mMolecule->GetAtoms()) {
            lo = glm::min(lo, ToGLM(a.GetPos()));
            hi = glm::max(hi, ToGLM(a.GetPos()));
        }
        return 0.5f * (lo + hi);
    }

    float SceneRenderer::MoleculeRadius() const {
        if (!mMolecule)
            return 1.0f;
        const glm::vec3 centre = MoleculeCentre();
        float radius = 0.0f;
        for (size_t i = 0; i < mMolecule->GetNoAtoms(); i++)
            radius = std::max(radius, glm::length(ToGLM(mMolecule->GetAtom(i).GetPos()) - centre) + AtomRadius(i));
        return std::max(radius, 1.0f);
    }
}
