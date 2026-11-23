#pragma once
#include<vector>
#include<unordered_set>
#include<unordered_map>
#include<libint2.hpp>

//
//
namespace SCESS {
    struct BondPair {
        size_t atom1 = 0;
        size_t atom2 = 0;
    };
    //
    inline bool operator==(const BondPair &a, const BondPair &b) {
        return (a.atom1 == b.atom1 && a.atom2 == b.atom2) ||
               (a.atom1 == b.atom2 && a.atom2 == b.atom1);
    }
}

//
//
template<>
struct std::hash<SCESS::BondPair> {
    std::size_t operator()(const SCESS::BondPair &k) const {
        std::hash<size_t> hashObj;
        return hashObj(k.atom1) + hashObj(k.atom2);
    }
};

//
//
namespace SCESS {
    //
    //
    constexpr double ANGSTROM_2_BOHR = 1.8897259886;
    //
    //
    class Atom {
    public:
        Atom() = default;
        Atom(const Atom &a) : mSymbol(a.mSymbol),
                              mCharge(a.mCharge), mPosition(a.mPosition) {
        }
        Atom(Atom &&a) noexcept : mSymbol(a.mSymbol), mCharge(a.mCharge), mPosition(std::move(a.mPosition)) {
        }
        Atom(std::string atomSymbol,
             const Eigen::Vector3d &pos);
        Atom(std::string atomSymbol, int charge, const Eigen::Vector3d &pos): mSymbol(atomSymbol), mCharge(charge),
                                                                              mPosition(pos) {
        }

        Atom &operator=(const Atom &a) {
            mSymbol = a.mSymbol;
            mCharge = a.mCharge;
            mPosition = a.mPosition;
            return *this;
        }

        void SetPos(const Eigen::Vector3d &pos) {
            mPosition = pos;
        }
        const Eigen::Vector3d &GetPos() const {
            return mPosition;
        }
        void SetAtomSymbol(std::string s);
        const std::string &GetAtomSymbol() const {
            return mSymbol;
        }
        void SetCharge(int charge) {
            mCharge = charge;
        }
        int GetCharge() const {
            return mCharge;
        }

    private:
        Eigen::Vector3d mPosition;
        std::string mSymbol;
        int mCharge = 0;
    };
    //
    //
    class Molecule {
    public:
        Molecule() = default;
        Molecule(const Molecule &m) : mAtoms(m.mAtoms), mBonds(m.mBonds),
                                      mNoElectrons(m.mNoElectrons) {
        }
        Molecule(Molecule &&m) noexcept : mAtoms(std::move(m.mAtoms)), mBonds(std::move(m.mBonds)),
                                          mNoElectrons(m.mNoElectrons) {
        }
        explicit Molecule(const std::vector<Atom> &atomsIn): mAtoms(atomsIn) {
            for (const Atom &a: mAtoms)
                mNoElectrons += a.GetCharge();
        }
        explicit Molecule(std::vector<Atom> &&atomsIn) : mAtoms(std::move(atomsIn)) {
            for (const Atom &a: mAtoms)
                mNoElectrons += a.GetCharge();
        }

        Molecule& operator=(const Molecule& m) {
            mAtoms = m.mAtoms;
            mBonds = m.mBonds;
            mNoElectrons = m.mNoElectrons;
            return *this;
        }

        Molecule& operator=(Molecule&& m) noexcept {
            mAtoms = std::move(m.mAtoms);
            mBonds = std::move(m.mBonds);
            mNoElectrons = m.mNoElectrons;

            return *this;
        }

        void AddAtom(const Atom &a);
        const Atom &GetAtom(size_t index) const {
            return mAtoms[index];
        }
        Atom &GetAtom(size_t index) {
            return mAtoms[index];
        }
        const std::vector<Atom> &GetAtoms() const {
            return mAtoms;
        }
        std::vector<Atom> &GetAtoms() {
            return mAtoms;
        }
        const size_t GetNoAtoms() const {
            return mAtoms.size();
        }
        std::vector<libint2::Atom> GetAtomsLibInt() const;
        //
        //The squared distance between atoms where a bond is considered in bohr radii
        void ConstructBonding(double tolerance2 = 0.5);
        //
        std::unordered_set<BondPair> &GetBonds() {
            return mBonds;
        }
        const std::unordered_set<BondPair> &GetBonds() const {
            return mBonds;
        }
        size_t GetNoElectrons() const {
            return mNoElectrons;
        }

        double CalculateVnn() const;

        static Molecule LoadFromXYZ(const std::string &filePath);
        static Molecule GenerateWaterMolecule();
        static Molecule GenerateHydrogenMolecule();
        static Molecule GenerateLithiumHydrideMolecule();
        static Molecule GenerateCOMolecule();
        static Molecule GenerateMethaneMolecule();
        static Molecule GenerateEtheneMolecule();
        static Molecule GenerateAmmoniaMolecule();
        static Molecule GenerateCarbeneMolecule();
        //A single atom at the origin
        static Molecule GenerateAtom(const std::string &symbol);
        //Heavier atoms and a heavy metal hydride, to exercise Dirac-Hartree-Fock (relativistic core electrons)
        static Molecule GenerateHeliumAtom() { return GenerateAtom("He"); }
        static Molecule GenerateNeonAtom() { return GenerateAtom("Ne"); }
        static Molecule GenerateArgonAtom() { return GenerateAtom("Ar"); }
        static Molecule GenerateKryptonAtom() { return GenerateAtom("Kr"); }
        static Molecule GenerateXenonAtom() { return GenerateAtom("Xe"); }
        static Molecule GenerateSilverAtom() { return GenerateAtom("Ag"); }
        static Molecule GenerateSilverHydrideMolecule();

    private:
        std::vector<Atom> mAtoms;
        std::unordered_set<BondPair> mBonds;
        size_t mNoElectrons = 0;
    };
    //
    //
}
