#pragma once
//
#include <string>
#include <string_view>
#include <vector>
#include <glm/vec3.hpp>

namespace SCESS {
    class Molecule;
    struct BondPair;
}

//Element data for drawing and describing molecules: names and masses from Assets/Data/Periodic Table Data.json,
//covalent radii for finding bonds, and Jmol (CPK) colours and van der Waals radii for drawing
namespace SCESS::Viewer::Elements {
    //
    //
    struct Element {
        std::string symbol;
        std::string name;
        int atomicNumber = 0;
        //In g/mol (0 if unknown)
        double atomicWeight = 0.0;
        //In bohr
        double covalentRadius = 1.4;
        //In bohr
        double vdwRadius = 3.8;
        glm::vec3 colour{1.0f, 0.08f, 0.58f};
    };
    //
    //Data of the element with the given symbol; elements which are not known get placeholder values
    const Element &Get(std::string_view symbol);
    //
    //Pairs of atoms closer than 1.15 times the sum of their covalent radii
    std::vector<BondPair> FindBonds(const Molecule &molecule);
    //
    //Hill system formula, e.g. "CH4", "H2O"
    std::string Formula(const Molecule &molecule);
    //
    //In g/mol
    double MolecularWeight(const Molecule &molecule);
    //
    //
}
