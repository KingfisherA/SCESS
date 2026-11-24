#pragma once
#include <vector>
#include <Eigen/Core>
//
#include "Structure.h"

//Building 3D structures from their bonds: where new bonds of an atom go (from VSEPR: its bonds, the hydrogens it
//still needs and its lone pairs), how long they are, and filling the valences with hydrogens. The molecule editor,
//the fragment library and the SMILES reader all place atoms this way.
namespace SCESS::Chem {
    //
    //
    //A typical bond length in bohr: the sum of the covalent radii, shortened for multiple bonds
    double IdealBondLength(int Za, int Zb, BondOrder order = BondOrder::Single);
    //
    /**
     * The number of electron domains (bonds, including the hydrogens still to be added, and lone pairs) around an
     * atom that is to take `count` more bonds of total multiplicity `newValence`
     */
    int StericNumber(const Structure &structure, size_t atom, size_t count = 0, double newValence = -1.0);
    //
    /**
     * Unit vectors from an atom to `count` new bonds, as far as VSEPR puts them from its bonds and from each other.
     * A trigonal or tetrahedral atom with one bond puts the new ones anti (zigzag) and staggered to the bonds of
     * its neighbour.
     * @param newValence The total multiplicity of the new bonds (count when negative)
     */
    std::vector<Eigen::Vector3d> IdealDirections(const Structure &structure, size_t atom, size_t count,
                                                 double newValence = -1.0);
    //
    //The hydrogens an atom needs to reach the next of its usual valences (0 for hydrogen itself and the metals)
    int ImplicitHydrogenCount(const Structure &structure, size_t atom);
    //
    //Fills the valences of the atoms (every atom when empty) with hydrogens; returns the new atoms
    std::vector<size_t> AddHydrogens(Structure &structure, const std::vector<size_t> &atoms = {});
    //
    /**
     * Removes the terminal hydrogens bonded to the atoms (every terminal hydrogen when empty)
     * @return The new index of each old atom, or SIZE_MAX for the removed ones
     */
    std::vector<size_t> RemoveHydrogens(Structure &structure, const std::vector<size_t> &atoms = {});
    //
    //Removes and adds hydrogens so the atoms have their usual valences; returns the old to new index map
    std::vector<size_t> AdjustHydrogens(Structure &structure, const std::vector<size_t> &atoms);
    //
    /**
     * Adds an atom bonded to another in the best free direction at a typical bond length
     * @param replaceHydrogen If the atom has a terminal hydrogen, turn it into the new atom (so no hydrogen is
     * left over and every index is kept)
     * @return The index of the new atom
     */
    size_t AddBondedAtom(Structure &structure, size_t atom, int Z, BondOrder order = BondOrder::Single,
                         bool replaceHydrogen = true);
    //
    //A terminal hydrogen bonded to the atom, if it has one
    std::optional<size_t> TerminalHydrogen(const Structure &structure, size_t atom);
    //
    //
}
