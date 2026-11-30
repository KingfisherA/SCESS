#include "Cube.h"
//
#include <cmath>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <fmt/format.h>
//
#include "Quantum/Molecule.h"


//
//
namespace SCESS::IO {
    //
    using namespace Eigen;
    //
    //
    CubeGrid MakeCubeGrid(const Molecule &mol, const double spacing, const double padding) {
        if (spacing <= 0.0)
            throw std::invalid_argument("The cube grid spacing must be positive");
        Vector3d lo = Vector3d::Constant(std::numeric_limits<double>::infinity());
        Vector3d hi = -lo;
        for (const Atom &atom: mol.GetAtoms()) {
            lo = lo.cwiseMin(atom.GetPos());
            hi = hi.cwiseMax(atom.GetPos());
        }
        if (mol.GetAtoms().empty())
            lo = hi = Vector3d::Zero();
        CubeGrid grid;
        grid.spacing = spacing;
        grid.origin = lo - Vector3d::Constant(padding);
        for (int x = 0; x < 3; x++)
            grid.n[(size_t) x] = (int) std::ceil((hi(x) - lo(x) + 2.0 * padding) / spacing) + 1;
        return grid;
    }
    //
    Matrix3Xd CubePoints(const CubeGrid &grid) {
        Matrix3Xd points(3, grid.Size());
        Index p = 0;
        for (int i = 0; i < grid.n[0]; i++)
            for (int j = 0; j < grid.n[1]; j++)
                for (int k = 0; k < grid.n[2]; k++)
                    points.col(p++) = grid.origin + grid.spacing * Vector3d(i, j, k);
        return points;
    }
    //
    void WriteCube(const std::filesystem::path &path, const Molecule &mol, const CubeGrid &grid,
                   const VectorXd &values, const std::string_view comment1, const std::string_view comment2) {
        if (values.size() != grid.Size())
            throw std::invalid_argument("The number of cube values does not match the grid");
        if (path.has_parent_path())
            std::filesystem::create_directories(path.parent_path());
        std::ofstream out(path);
        if (!out)
            throw std::runtime_error(fmt::format("Could not write the cube file {}", path.string()));

        out << comment1 << '\n' << comment2 << '\n';
        out << fmt::format("{:5d}{:12.6f}{:12.6f}{:12.6f}\n", mol.GetAtoms().size(), grid.origin.x(),
                           grid.origin.y(), grid.origin.z());
        for (int x = 0; x < 3; x++) {
            Vector3d axis = Vector3d::Zero();
            axis(x) = grid.spacing;
            out << fmt::format("{:5d}{:12.6f}{:12.6f}{:12.6f}\n", grid.n[(size_t) x], axis.x(), axis.y(), axis.z());
        }
        for (const Atom &atom: mol.GetAtoms())
            out << fmt::format("{:5d}{:12.6f}{:12.6f}{:12.6f}{:12.6f}\n", atom.GetCharge(), (double) atom.GetCharge(),
                               atom.GetPos().x(), atom.GetPos().y(), atom.GetPos().z());

        //Rows of z values, six per line
        std::string buffer;
        Index p = 0;
        for (int i = 0; i < grid.n[0]; i++)
            for (int j = 0; j < grid.n[1]; j++) {
                buffer.clear();
                for (int k = 0; k < grid.n[2]; k++) {
                    buffer += fmt::format(" {:12.5E}", values(p++));
                    if (k % 6 == 5 || k == grid.n[2] - 1)
                        buffer += '\n';
                }
                out << buffer;
            }
    }
    //
    //
}
