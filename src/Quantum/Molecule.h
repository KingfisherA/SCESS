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
        //Every member is copyable, so the defaults keep the charge and multiplicity of copies (geometry
        //optimisation and finite-difference gradients displace copies)
        Molecule(const Molecule &m) = default;
        Molecule(Molecule &&m) noexcept = default;
        explicit Molecule(const std::vector<Atom> &atomsIn): mAtoms(atomsIn) {
            for (const Atom &a: mAtoms)
                mNuclearCharge += a.GetCharge();
        }
        explicit Molecule(std::vector<Atom> &&atomsIn) : mAtoms(std::move(atomsIn)) {
            for (const Atom &a: mAtoms)
                mNuclearCharge += a.GetCharge();
        }

        Molecule &operator=(const Molecule &m) = default;
        Molecule &operator=(Molecule &&m) noexcept = default;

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
        //The number of electrons: the sum of the nuclear charges less the net charge
        size_t GetNoElectrons() const {
            const long n = (long) mNuclearCharge - mNetCharge;
            return n > 0 ? (size_t) n : 0;
        }
        //
        //Net molecular charge (positive for a cation). Throws if it would leave fewer than zero electrons.
        void SetNetCharge(int charge);
        int GetNetCharge() const {
            return mNetCharge;
        }
        //
        //Spin multiplicity 2S + 1; 0 (the default) is the lowest multiplicity: 1 for an even number of electrons
        //and 2 for an odd number
        void SetMultiplicity(int multiplicity);
        //The multiplicity in use (the lowest when none was set)
        int GetMultiplicity() const {
            return mMultiplicity > 0 ? mMultiplicity : (GetNoElectrons() % 2 ? 2 : 1);
        }
        //Whether a multiplicity was set explicitly
        bool HasMultiplicity() const {
            return mMultiplicity > 0;
        }
        //The high-spin (M_s = S) electron counts of the multiplicity
        size_t GetNoAlphaElectrons() const {
            return (GetNoElectrons() + GetMultiplicity() - 1) / 2;
        }
        size_t GetNoBetaElectrons() const {
            return GetNoElectrons() - GetNoAlphaElectrons();
        }
        //Throws std::invalid_argument unless the charge and multiplicity are consistent (2S + 1 has the parity
        //of N + 1 and 1 <= 2S + 1 <= N + 1)
        void ValidateSpin() const;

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
        //Sum of the nuclear charges
        size_t mNuclearCharge = 0;
        int mNetCharge = 0;
        //0 = the lowest multiplicity
        int mMultiplicity = 0;
    };
    //
    //
}
