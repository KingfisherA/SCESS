#pragma once
#include <map>
#include <string>
#include <vector>
//
#include "Quantum/Structure/Structure.h"

//Z-matrices (internal coordinates): each atom placed by a distance to an earlier atom, an angle to a second and a
//dihedral to a third, as Gaussian, ORCA (gzmt) and Q-Chem write them
namespace SCESS::IO::ZMatrix {
    //
    //
    struct Row {
        //The element, or -1 for a dummy atom (X), which positions others and is then dropped
        int Z = 0;
        std::string label;
        //0-based indices of the reference atoms (-1 where there is none)
        int bondAtom = -1, angleAtom = -1, dihedralAtom = -1;
        //Angstrom and degrees
        double distance = 0.0, angle = 0.0, dihedral = 0.0;
        //A row given in Cartesian coordinates instead (angstrom)
        bool cartesian = false;
        double x = 0.0, y = 0.0, z = 0.0;
    };
    //
    /**
     * Parses Z-matrix lines ("C", "O 1 1.2", "H 1 r 2 a", "H 1 r 2 a 3 d"; atoms by index or label; values numbers
     * or variables, optionally negated) with the variables given as "name value" or "name = value". Lines of a
     * symbol and three numbers are Cartesian atoms.
     * @throws std::runtime_error for a malformed line, an unknown reference or variable
     */
    std::vector<Row> Parse(const std::vector<std::string> &lines, const std::vector<std::string> &variableLines);
    //
    //The Cartesian coordinates (bohr) of the rows, without the dummy atoms: the first atom at the origin, the second
    //along z and the third in the xz plane, as Gaussian places them
    Chem::Structure ToStructure(const std::vector<Row> &rows);
    //
    //The Z-matrix of a structure, each atom referring to bonded (or else the closest) earlier atoms
    std::vector<Row> FromStructure(const Chem::Structure &structure);
    //
    //Writes the rows with variables ("C\nO 1 r2\n...\n\nr2 = 1.20000000\n...") or with the numbers inline
    std::string Format(const std::vector<Row> &rows, bool variables);
    //
    //
}
