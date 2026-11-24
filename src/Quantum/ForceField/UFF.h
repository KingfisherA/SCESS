#pragma once
#include <string>
#include <vector>
#include <Eigen/Core>
//
#include "Quantum/Molecule.h"

//The Universal Force Field (UFF) of Rappe, Casewit, Colwell, Goddard and Skiff (J. Am. Chem. Soc. 114, 10024
//(1992)): a molecular mechanics force field with parameters for every element of the periodic table, so any molecule
//SCESS can calculate can be relaxed in milliseconds before a quantum chemical geometry optimisation.
//
//The energy is the sum of
//  - bond stretches        1/2 k (r - r0)^2, r0 from the atomic radii with the Pauling bond order and the
//                          O'Keefe-Breese electronegativity corrections
//  - angle bends           K (C0 + C1 cos t + C2 cos 2t), or K (1 + cos t) for a linear centre and
//                          K/n^2 (1 - cos nt) for trigonal (n = 3) and square planar / octahedral (n = 4) centres
//  - torsions              V/2 (1 - cos(n phi0) cos(n phi)) about bonds between sp2 and sp3 main group atoms
//  - inversions            K (C0 + C1 cos w + C2 cos 2w) keeping sp2 C, N and O planar and group 15 atoms pyramidal
//  - van der Waals         Lennard-Jones 12-6 between every pair of atoms more than two bonds apart
//without electrostatics (as is usual for UFF, e.g. in RDKit and Avogadro). The functional forms, the atom typing
//(including the resonant "_R" types of conjugated atoms) and the special cases follow RDKit's implementation so its
//energies are reproduced, see Scripts/verification/uff_check.py.
//
//The bonds, bond orders and atom types are perceived from the geometry once, when the force field is built; the
//energy may then be evaluated at any geometry of the same atoms.
namespace SCESS::ForceField {
    //
    //
    constexpr double KCAL_PER_MOL_PER_HARTREE = 627.509474;
    //
    struct Bond {
        size_t atom1 = 0, atom2 = 0;
        //1, 2 or 3, or 1.5 for an aromatic bond
        double order = 1.0;
    };
    //
    //The connectivity of a molecule and its UFF atom types
    struct Topology {
        std::vector<Bond> bonds;
        //The atoms bonded to each atom
        std::vector<std::vector<size_t> > neighbours;
        //UFF atom type of each atom, e.g. "C_3", "C_R", "N_2", "S_3+2"
        std::vector<std::string> types;
        std::vector<bool> aromatic;

        [[nodiscard]] double BondOrder(size_t a, size_t b) const;
    };
    //
    /**
     * Perceives the bonds (atoms closer than the sum of their covalent radii plus 0.4 angstrom), assigns bond orders
     * from the valences (a Kekule structure, then 1.5 for the bonds of aromatic 5 and 6 membered rings) and types the
     * atoms from their bonding, the way RDKit does for the same molecule.
     */
    Topology PerceiveTopology(const Molecule &molecule);
    //
    //The three stages of PerceiveTopology, so a topology can be built from bonds given another way (e.g. drawn in
    //the molecule editor or read from a file with its bonds)
    //
    //The bonds from the distances, each of order 1 (sorted, atom1 < atom2)
    std::vector<Bond> PerceiveBonds(const Molecule &molecule);
    //Sets the orders of the bonds to a Kekule structure from the valences (any orders given are ignored)
    void AssignBondOrders(const Molecule &molecule, std::vector<Bond> &bonds);
    /**
     * The neighbours, aromaticity, conjugation and UFF atom types of the molecule with these bonds. The atoms of
     * bonds of order 1.5 are aromatic, as are those of 5 and 6 membered rings with an aromatic Kekule structure.
     * @throws std::invalid_argument for an element UFF has no type for, or a bond that is impossible, repeated or
     * of an order other than 1, 1.5, 2 or 3
     */
    Topology BuildTopology(const Molecule &molecule, std::vector<Bond> bonds);
    //
    //The parts of the UFF energy, in hartrees
    struct UFFEnergy {
        double bond = 0.0, angle = 0.0, torsion = 0.0, inversion = 0.0, vdw = 0.0;

        [[nodiscard]] double Total() const { return bond + angle + torsion + inversion + vdw; }
    };
    //
    //
    class UFF {
    public:
        //Perceives the topology of the molecule; throws std::invalid_argument for an element UFF has no type for
        explicit UFF(const Molecule &molecule);
        UFF(const Molecule &molecule, Topology topology);

        /**
         * The energy of a geometry of the molecule
         * @param x Cartesian coordinates (3 per atom, in the molecule's order) in bohr
         * @param gradient If given, set to dE/dx in hartree / bohr
         * @return The energy in hartrees
         */
        double Energy(const Eigen::VectorXd &x, Eigen::VectorXd *gradient = nullptr,
                      UFFEnergy *components = nullptr) const;

        [[nodiscard]] const Topology &GetTopology() const { return mTopology; }
        [[nodiscard]] size_t GetNoAtoms() const { return mTopology.types.size(); }

        struct TermCounts {
            size_t bonds = 0, angles = 0, torsions = 0, inversions = 0, vdw = 0;
        };
        [[nodiscard]] TermCounts GetTermCounts() const;

        //The coordinates of a molecule as a vector (bohr), as Energy() takes them
        static Eigen::VectorXd Coordinates(const Molecule &molecule);
        //The molecule with the coordinates x (bohr)
        static Molecule WithCoordinates(const Molecule &molecule, const Eigen::VectorXd &x);

    private:
        void Build();

        struct BondTerm {
            size_t i, j;
            //Angstrom and kcal / mol / angstrom^2
            double r0, k;
        };
        struct AngleTerm {
            //j is the central atom
            size_t i, j, k;
            double K;
            //0 for the general form, 1 linear, 3 trigonal, 4 square planar or octahedral
            int order;
            double C0, C1, C2;
        };
        struct TorsionTerm {
            size_t i, j, k, l;
            double V;
            int n;
            //cos(n phi0)
            double cosTerm;
        };
        struct InversionTerm {
            //j is the central atom and l the atom out of the plane of i, j and k
            size_t i, j, k, l;
            double K, C0, C1, C2;
        };
        struct VdWTerm {
            size_t i, j;
            //Angstrom and kcal / mol
            double x, D;
        };

        Topology mTopology;
        std::vector<int> mElements;
        std::vector<BondTerm> mBonds;
        std::vector<AngleTerm> mAngles;
        std::vector<TorsionTerm> mTorsions;
        std::vector<InversionTerm> mInversions;
        std::vector<VdWTerm> mVdW;
    };
    //
    //
}
