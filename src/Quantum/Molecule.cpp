#include <Quantum/Q_PCH.h>
#include <fstream>
#include <map>
#include <sstream>
//
#include "Quantum/Molecule.h"
#include "Quantum/IO/MoleculeIO.h"
#include "Quantum/Structure/PeriodicTable.h"
#include "Quantum/Basis/BasisSet.h"
#include "Quantum/Basis/CGF.h"
#include "Resources/AssetFolder.h"
//

//
//
namespace SCESS
{
    //
    //
    //
    //The atomic number of a symbol (any case); throws std::out_of_range for one that is not an element
    static int AtomicNumber(const std::string &symbol)
    {
        const int Z = Chem::SymbolToZ(symbol);
        if (Z == 0)
            throw std::out_of_range("\"" + symbol + "\" is not an element");
        return Z;
    }
    //
    //
    Atom::Atom(std::string atomSymbol, const Eigen::Vector3d &pos) : mPosition(pos),
                                                                     mCharge(AtomicNumber(atomSymbol))
    {
        mSymbol = Chem::ZToSymbol(mCharge);
    }
    //
    void Atom::SetAtomSymbol(std::string s)
    {
        mCharge = AtomicNumber(s);
        mSymbol = Chem::ZToSymbol(mCharge);
    }
    //
    //
    void Molecule::AddAtom(const Atom &a)
    {
        mNuclearCharge += a.GetCharge();
        mAtoms.emplace_back(a);
    }
    //
    void Molecule::SetNetCharge(int charge)
    {
        if ((long) mNuclearCharge - charge < 0)
            throw std::invalid_argument("A net charge of " + std::to_string(charge) + " leaves fewer than zero electrons "
                                        "(the nuclear charges sum to " + std::to_string(mNuclearCharge) + ")");
        mNetCharge = charge;
    }
    //
    void Molecule::SetMultiplicity(int multiplicity)
    {
        if (multiplicity < 0)
            throw std::invalid_argument("The multiplicity must be positive (or 0 for the lowest)");
        mMultiplicity = multiplicity;
    }
    //
    void Molecule::ValidateSpin() const
    {
        const size_t n = GetNoElectrons();
        const int m = GetMultiplicity();
        if (m < 1 || (size_t) m > n + 1)
            throw std::invalid_argument("A multiplicity of " + std::to_string(m) + " is impossible with " +
                                        std::to_string(n) + " electrons (it must be between 1 and " +
                                        std::to_string(n + 1) + ")");
        if ((n + m - 1) % 2 != 0)
            throw std::invalid_argument("A multiplicity of " + std::to_string(m) + " is impossible with " +
                                        std::to_string(n) + " electrons (" +
                                        (n % 2 ? "odd electron counts need an even multiplicity" :
                                                 "even electron counts need an odd multiplicity") + ")");
    }
    //
    std::vector<libint2::Atom> Molecule::GetAtomsLibInt() const
    {
        std::vector<libint2::Atom> atoms(mAtoms.size());

        for (uint32_t i = 0; i < mAtoms.size(); i++)
        {
            const SCESS::Atom &atm = mAtoms[i];
            atoms[i] = {
                atm.GetCharge(),
                atm.GetPos().x(), atm.GetPos().y(), atm.GetPos().z()};
        }

        return atoms;
    }
    //
    void Molecule::ConstructBonding(double tolerance2)
    {
        std::map<double, std::vector<BondPair>> distanceMap;

        for (size_t i = 0; i < mAtoms.size(); i++)
        {
            for (size_t j = 0; j < mAtoms.size(); j++)
            {
                if (i == j)
                    continue;
                double distance2 = (mAtoms[i].GetPos() - mAtoms[j].GetPos()).squaredNorm();

                auto it = distanceMap.find(distance2);
                if (it != distanceMap.end())
                {
                    (*it).second.push_back({i, j});
                    continue;
                }
                distanceMap[distance2] = {{i, j}};
            }
        }

        if (distanceMap.size() == 0)
            return;

        for (auto &it : distanceMap)
        {
            if (it.first > distanceMap.begin()->first + tolerance2)
                continue;

            for (const BondPair &p : it.second)
            {
                mBonds.insert(p);
            }
        }
    }
    //
    double Molecule::CalculateVnn() const
    {
        double Vnn = 0.0;
        for (size_t i = 0; i < mAtoms.size(); i++)
        {
            for (size_t j = i + 1; j < mAtoms.size(); j++)
            {
                double r = (mAtoms[i].GetPos() - mAtoms[j].GetPos()).norm();
                if (r > 0.0)
                    Vnn += mAtoms[i].GetCharge() * mAtoms[j].GetCharge() / r;
            }
        }
        return Vnn;
    }
    //
    Molecule Molecule::LoadFromXYZ(const std::string &filePath)
    {
        //The first frame, with an extended XYZ charge and multiplicity
        return IO::Read(filePath, IO::FindFormat("xyz")).structures.front().ToMolecule();
    }
    //
    Molecule Molecule::GenerateWaterMolecule()
    {
        Atom H1("H", Eigen::Vector3d(0.7569520, -0.586349, 0.0) * ANGSTROM_2_BOHR);
        Atom H2("H", Eigen::Vector3d(-0.7569520, -0.586349, 0.0) * ANGSTROM_2_BOHR);
        Atom O("O", Eigen::Vector3d(0.0, 0.0, 0.0));

        Molecule water({H1, O, H2});

        water.ConstructBonding();

        return water;
    }
    //
    Molecule Molecule::GenerateHydrogenMolecule()
    {
        constexpr double hydrogenBondLength = 0.7122300374 * ANGSTROM_2_BOHR;

        Atom H1("H", {0.0, 0.0, 0.0});
        Atom H2("H", {hydrogenBondLength, 0.0, 0.0});

        Molecule hydrogenMol({H1, H2});
        hydrogenMol.ConstructBonding(hydrogenBondLength * hydrogenBondLength + 0.1f);

        return hydrogenMol;
    }
    //
    Molecule Molecule::GenerateLithiumHydrideMolecule()
    {
        constexpr double LiHBondLength = 1.60 * ANGSTROM_2_BOHR;

        Atom H("H", {0.0, 0.0, 0.0});
        Atom Li("Li", {LiHBondLength, 0.0, 0.0});

        Molecule LiHMolecule({H, Li});
        LiHMolecule.ConstructBonding(LiHBondLength * LiHBondLength);

        return LiHMolecule;
    }
    //
    Molecule Molecule::GenerateCOMolecule()
    {
        constexpr double COBondLength = 1.128 * ANGSTROM_2_BOHR;

        Atom C("C", {0.0, 0.0, 0.0});
        Atom O("O", {COBondLength, 0.0, 0.0});

        Molecule COMolecule({C, O});
        COMolecule.ConstructBonding(COBondLength * COBondLength + 0.1f);

        return COMolecule;
    }
    //
    Molecule Molecule::GenerateMethaneMolecule()
    {
        Atom H1("H", {-1.183771681898, -1.183771681898, 1.183771681898});
        Atom H2("H", {-1.183771681898, 1.183771681898, -1.183771681898});
        Atom H3("H", {1.183771681898, 1.183771681898, 1.183771681898});
        Atom H4("H", {1.183771681898, -1.183771681898, -1.183771681898});
        Atom C("C", {0, 0, 0});

        Molecule methane({H1, H2, H3, H4, C});
        methane.ConstructBonding(5.0f);

        return methane;
    }
    //
    Molecule Molecule::GenerateAtom(const std::string &symbol)
    {
        return Molecule({Atom(symbol, Eigen::Vector3d::Zero())});
    }
    //
    Molecule Molecule::GenerateSilverHydrideMolecule()
    {
        //Experimental equilibrium bond length (NIST CCCBDB), 1.618 angstrom
        Molecule agh({Atom("Ag", Eigen::Vector3d::Zero()),
                      Atom("H", Eigen::Vector3d(0.0, 0.0, 1.618) * ANGSTROM_2_BOHR)});
        agh.ConstructBonding();
        return agh;
    }
    //
    Molecule Molecule::GenerateEtheneMolecule()
    {
        Atom C1(
            "C", Eigen::Vector3d{-0.66754171391078, -0.57999587657014, -0.98766494519065} * ANGSTROM_2_BOHR);
        Atom C2(
            "C", Eigen::Vector3d{-0.00280161842801, -0.00243411244334, -0.00414503592554} * ANGSTROM_2_BOHR);
        Atom H1(
            "H", Eigen::Vector3d{-0.15803343371248, -1.06435755385651, -1.81247599918377} * ANGSTROM_2_BOHR);
        Atom H2(
            "H", Eigen::Vector3d{-1.75092796040950, -0.59425022738565, -1.01193846765821} * ANGSTROM_2_BOHR);
        Atom H3(
            "H", Eigen::Vector3d{1.08058463979347, 0.01182021009784, 0.02012843810545} * ANGSTROM_2_BOHR);
        Atom H4(
            "H", Eigen::Vector3d{-0.51230991333269, 0.48192756015780, 0.82066600985273} * ANGSTROM_2_BOHR);

        Molecule ethene({C1, C2, H1, H2, H3, H4});
        ethene.ConstructBonding(7.0f);

        return ethene;
    }
    //
    Molecule Molecule::GenerateAmmoniaMolecule()
    {
        Eigen::Vector3d NPos{-6.6842683864, 1.9896777361, -0.0017590331};
        NPos *= ANGSTROM_2_BOHR;
        Atom N("N", {0, 0, 0});
        Atom H1("H", Eigen::Vector3d{-5.6844990792, 1.9942938061, 0.0072441956} * ANGSTROM_2_BOHR - NPos);
        Atom H2("H", Eigen::Vector3d{-7.0127564806, 2.9323453345, 0.0540465122} * ANGSTROM_2_BOHR - NPos);
        Atom H3("H", Eigen::Vector3d{-7.0127560539, 1.4847331233, 0.7962183253} * ANGSTROM_2_BOHR - NPos);

        Molecule NH3({N, H1, H2, H3});
        NH3.ConstructBonding(4.0f);

        return NH3;
    }
    //
    //
}
