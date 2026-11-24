#pragma once
#include <cstdint>
#include <optional>
#include <string>
#include <vector>
#include <Eigen/Core>
#include <Eigen/Geometry>
//
#include "Quantum/Molecule.h"
#include "Quantum/ForceField/UFF.h"

//A molecule as a chemist draws it: atoms with formal charges joined by bonds of given orders. Molecule (what the
//quantum chemistry methods take) has only the nuclei, so the molecule editor and the file formats with bonds work
//with a Structure and convert it.
namespace SCESS::Chem {
    //
    //
    enum class BondOrder : uint8_t {
        Single = 1,
        Double = 2,
        Triple = 3,
        Aromatic = 4
    };
    //
    //1, 2, 3 or 1.5 for an aromatic bond
    double Multiplicity(BondOrder order);
    //The nearest order to a multiplicity (1.5 is aromatic)
    BondOrder OrderFromMultiplicity(double multiplicity);
    //
    struct StructAtom {
        int Z = 6;
        //Bohr
        Eigen::Vector3d position = Eigen::Vector3d::Zero();
        int formalCharge = 0;
    };
    //
    struct StructBond {
        size_t a = 0, b = 0;
        BondOrder order = BondOrder::Single;

        [[nodiscard]] bool Joins(size_t x, size_t y) const { return (a == x && b == y) || (a == y && b == x); }
        [[nodiscard]] size_t Other(size_t x) const { return x == a ? b : a; }
    };
    //
    //
    class Structure {
    public:
        Structure() = default;

        // -- Atoms --
        [[nodiscard]] size_t NoAtoms() const { return mAtoms.size(); }
        [[nodiscard]] bool Empty() const { return mAtoms.empty(); }
        [[nodiscard]] const std::vector<StructAtom> &Atoms() const { return mAtoms; }
        [[nodiscard]] const StructAtom &Atom(size_t i) const { return mAtoms.at(i); }
        //The index of the new atom
        size_t AddAtom(const StructAtom &atom);
        size_t AddAtom(int Z, const Eigen::Vector3d &position, int formalCharge = 0);
        /**
         * Removes atoms and their bonds
         * @return The new index of each old atom, or SIZE_MAX for the removed ones
         */
        std::vector<size_t> RemoveAtoms(const std::vector<size_t> &atoms);
        void SetElement(size_t atom, int Z);
        void SetPosition(size_t atom, const Eigen::Vector3d &position);
        void SetFormalCharge(size_t atom, int charge);

        // -- Bonds --
        [[nodiscard]] const std::vector<StructBond> &Bonds() const { return mBonds; }
        //The index of the bond between two atoms, if they are bonded
        [[nodiscard]] std::optional<size_t> FindBond(size_t a, size_t b) const;
        //Adds the bond, or changes the order of an existing one; throws for a bond of an atom to itself
        void SetBond(size_t a, size_t b, BondOrder order = BondOrder::Single);
        //Whether there was a bond to remove
        bool RemoveBond(size_t a, size_t b);
        void ClearBonds() { mBonds.clear(); }
        [[nodiscard]] std::vector<size_t> Neighbours(size_t atom) const;
        //The sum of the bond multiplicities (aromatic bonds count 1.5)
        [[nodiscard]] double Valence(size_t atom) const;
        //Replaces the bonds by those perceived from the distances, with orders from the valences
        void PerceiveBonds();
        //Keeps the connectivity and assigns the bond orders from the valences (a Kekule structure)
        void PerceiveBondOrders();
        //Replaces the aromatic bonds by alternating single and double bonds (for formats without aromatic bonds);
        //false, leaving them aromatic, if there is no such structure
        bool Kekulize();
        [[nodiscard]] bool HasAromaticBonds() const;

        // -- Charge and spin of the whole molecule --
        //The net charge; when formal charges are changed through SetFormalCharge it follows their sum
        [[nodiscard]] int NetCharge() const { return mNetCharge; }
        void SetNetCharge(int charge) { mNetCharge = charge; }
        //2S + 1, or 0 for the lowest
        [[nodiscard]] int Multiplicity() const { return mMultiplicity; }
        void SetMultiplicity(int multiplicity) { mMultiplicity = multiplicity; }
        [[nodiscard]] int FormalChargeSum() const;
        //
        [[nodiscard]] const std::string &Title() const { return mTitle; }
        void SetTitle(std::string title) { mTitle = std::move(title); }

        // -- Geometry --
        //Distances in bohr and angles in radians
        [[nodiscard]] double Distance(size_t a, size_t b) const;
        [[nodiscard]] double Angle(size_t a, size_t b, size_t c) const;
        [[nodiscard]] double Dihedral(size_t a, size_t b, size_t c, size_t d) const;
        //Set a distance, angle or dihedral by moving the atoms on the side of the last atom (those reached from it
        //without passing the one before), or only the last atom when both sides are joined, e.g. in a ring
        void SetDistance(size_t a, size_t b, double distance);
        void SetAngle(size_t a, size_t b, size_t c, double angle);
        void SetDihedral(size_t a, size_t b, size_t c, size_t d, double angle);
        //The atoms reached from `from` without crossing the bond to `exclude`; if `exclude` is among them (a ring),
        //just `from`
        [[nodiscard]] std::vector<size_t> Side(size_t exclude, size_t from) const;
        void Translate(const std::vector<size_t> &atoms, const Eigen::Vector3d &displacement);
        //Rotates the atoms about an axis through a point by an angle (radians)
        void Rotate(const std::vector<size_t> &atoms, const Eigen::Vector3d &point, const Eigen::Vector3d &axis,
                    double angle);
        [[nodiscard]] Eigen::Vector3d Centroid(const std::vector<size_t> &atoms) const;

        // -- Conversion --
        //The nuclei with the net charge and multiplicity
        [[nodiscard]] Molecule ToMolecule() const;
        //A molecule's atoms with bonds perceived from the distances
        static Structure FromMolecule(const Molecule &molecule);
        //The bonds as the force field takes them
        [[nodiscard]] std::vector<ForceField::Bond> ForceFieldBonds() const;
        //The UFF topology of these bonds; throws std::invalid_argument for an element UFF has no type for
        [[nodiscard]] ForceField::Topology ToTopology() const;
        //Whether UFF has types for every element (H to Xe)
        [[nodiscard]] bool HasForceField() const;
        //The molecular formula in Hill order, e.g. "C2H6O"
        [[nodiscard]] std::string Formula() const;
        //With the positions of a Molecule of the same atoms (e.g. after a geometry optimisation)
        void SetPositions(const Molecule &molecule);

    private:
        std::vector<StructAtom> mAtoms;
        std::vector<StructBond> mBonds;
        int mNetCharge = 0;
        int mMultiplicity = 0;
        std::string mTitle;
    };
    //
    //
}
