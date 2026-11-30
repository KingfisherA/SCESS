#pragma once
#include <array>
#include <filesystem>
#include <string_view>
#include <Eigen/Core>


namespace SCESS {
    class Molecule;
}

//Gaussian cube files: a scalar field (density, orbital) on a regular grid around a molecule, read by VMD, Avogadro,
//Jmol, ChimeraX, IQmol, ...
namespace SCESS::IO {
    //
    //A regular grid with points origin + spacing (i, j, k), i < n[0], j < n[1], k < n[2] (bohr)
    struct CubeGrid {
        Eigen::Vector3d origin = Eigen::Vector3d::Zero();
        double spacing = 0.2;
        std::array<int, 3> n = {0, 0, 0};
        //
        [[nodiscard]] Eigen::Index Size() const { return (Eigen::Index) n[0] * n[1] * n[2]; }
        [[nodiscard]] double VoxelVolume() const { return spacing * spacing * spacing; }
    };
    //
    //The box enclosing every nucleus with padding (bohr) on each side, at spacing (bohr)
    CubeGrid MakeCubeGrid(const Molecule &mol, double spacing = 0.2, double padding = 4.0);
    //
    //The 3 x Size() grid points in cube order: x outermost, z fastest
    Eigen::Matrix3Xd CubePoints(const CubeGrid &grid);
    //
    //Writes values (Size(), in cube order) as a cube file, with two comment lines. Units are bohr.
    void WriteCube(const std::filesystem::path &path, const Molecule &mol, const CubeGrid &grid,
                   const Eigen::VectorXd &values, std::string_view comment1, std::string_view comment2);
    //
    //
}
