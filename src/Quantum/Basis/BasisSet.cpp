#include <Quantum/Q_PCH.h>
#include <boost/algorithm/string/case_conv.hpp>
#include <boost/algorithm/string/replace.hpp>
//
#include "Resources/AssetFolder.h"
//
#include "Quantum/Molecule.h"
#include "Quantum/Basis/BasisSet.h"
#include "Quantum/HF/HF.h"
#include "Quantum/Integrals/Integrals.h"
#include "Quantum/Integrals/IntegralsCint.h"
#include "Utilities/Utilities.h"

//
//
namespace SCESS
{
    //
    //
    namespace
    {
        //Display order of the basis set families (folders of Assets/Basis); any other family is listed after these
        const std::vector<std::string> FAMILY_ORDER = {"Pople", "Dunning", "Karlsruhe", "F12", BasisLibrary::CABS_FAMILY};
        //Family of basis sets placed directly in Assets/Basis
        constexpr const char *OTHER_FAMILY = "Other";

        size_t FamilyRank(const std::string &family)
        {
            const auto it = std::ranges::find(FAMILY_ORDER, family);
            return (size_t) std::distance(FAMILY_ORDER.begin(), it);
        }

        //Lower case with the 6-31G* style polarisation shorthand written as the 6-31G(d) style used by the file names
        std::string CanonicalName(const std::string &name)
        {
            std::string canonical = boost::algorithm::to_lower_copy(name);
            boost::algorithm::replace_all(canonical, "**", "(d,p)");
            boost::algorithm::replace_all(canonical, "*", "(d)");
            return canonical;
        }

        std::vector<BasisSetInfo> ScanBasisSets()
        {
            namespace fs = std::filesystem;
            std::vector<BasisSetInfo> basisSets;
            const fs::path basisPath = Res::AssetsFolder::Get().GetResourcePath("Basis").string();

            std::error_code ec;
            for (fs::recursive_directory_iterator itr(basisPath, ec), end; !ec && itr != end; itr.increment(ec))
            {
                if (!itr->is_regular_file() || itr->path().extension() != ".json")
                    continue;

                const fs::path parent = itr->path().parent_path();
                basisSets.push_back({itr->path().stem().string(),
                                     fs::equivalent(parent, basisPath) ? OTHER_FAMILY : parent.filename().string(),
                                     itr->path()});
            }

            std::ranges::sort(basisSets, [](const BasisSetInfo &a, const BasisSetInfo &b)
            {
                const size_t rankA = FamilyRank(a.family), rankB = FamilyRank(b.family);
                if (rankA != rankB)
                    return rankA < rankB;
                if (a.family != b.family)
                    return a.family < b.family;
                return CanonicalName(a.name) < CanonicalName(b.name);
            });

            return basisSets;
        }
    }
    //
    const std::vector<BasisSetInfo> &BasisLibrary::List()
    {
        //The assets folder must have been initialised before the first call
        static const std::vector<BasisSetInfo> basisSets = ScanBasisSets();
        return basisSets;
    }
    //
    std::vector<std::string> BasisLibrary::ListFamilies()
    {
        std::vector<std::string> families;
        for (const BasisSetInfo &info : List())
            if (std::ranges::find(families, info.family) == families.end())
                families.push_back(info.family);
        return families;
    }
    //
    const BasisSetInfo *BasisLibrary::Find(const std::string &name)
    {
        const std::string canonical = CanonicalName(name);
        for (const BasisSetInfo &info : List())
            if (CanonicalName(info.name) == canonical)
                return &info;
        return nullptr;
    }
    //
    const BasisSetInfo &BasisLibrary::Get(const std::string &name)
    {
        const BasisSetInfo *info = Find(name);
        if (!info)
            throw std::runtime_error("Cannot locate the basis set " + name + " in Assets/Basis");
        return *info;
    }
    //
    std::string BasisLibrary::DefaultCABS(const std::string &obsName)
    {
        const BasisSetInfo *obs = Find(obsName);
        if (!obs)
            return "";

        //cc-pVXZ-F12 -> cc-pVXZ-F12-OptRI; cc-pVXZ and aug-cc-pVXZ -> aug-cc-pVXZ-OptRI
        std::string candidate;
        const std::string lower = boost::algorithm::to_lower_copy(obs->name);
        if (lower.starts_with("cc-pv") && lower.ends_with("-f12"))
            candidate = obs->name + "-OptRI";
        else if (lower.starts_with("aug-cc-pv") && lower.size() == std::string("aug-cc-pvxz").size())
            candidate = obs->name + "-OptRI";
        else if (lower.starts_with("cc-pv") && lower.size() == std::string("cc-pvxz").size())
            candidate = "aug-" + obs->name + "-OptRI";

        const BasisSetInfo *cabs = candidate.empty() ? nullptr : Find(candidate);
        return cabs ? cabs->name : "";
    }
    //
    nlohmann::json BasisLibrary::LoadJSON(const std::string &name)
    {
        const BasisSetInfo &info = Get(name);
        std::ifstream jsonFile(info.path);
        if (!jsonFile)
            throw std::runtime_error("Cannot open the basis set file " + info.path.string());
        return nlohmann::json::parse(jsonFile);
    }
    //
    std::vector<Shell> BasisLibrary::LoadShells(const std::string &name, const std::vector<Atom> &atoms)
    {
        const nlohmann::json basisSet = LoadJSON(name);
        const nlohmann::json &elements = basisSet.at("elements");
        const int maxL = Integrals::Cint::MaxAngularMomentum();

        std::vector<Shell> shells;
        for (size_t atomIdx = 0; atomIdx < atoms.size(); atomIdx++)
        {
            const Atom &atom = atoms[atomIdx];
            const std::string Z = std::to_string(atom.GetCharge());
            if (!elements.contains(Z) || !elements.at(Z).contains("electron_shells"))
                throw std::runtime_error("The basis set " + name + " has no functions for the element Z = " + Z);

            for (const nlohmann::json &shell : elements.at(Z).at("electron_shells"))
            {
                const nlohmann::json &angMomenta = shell.at("angular_momentum");
                const nlohmann::json &exponents = shell.at("exponents");
                const nlohmann::json &coefficients = shell.at("coefficients");
                const bool pure = shell.value("function_type", "gto") != "gto_cartesian";

                //As in BasisSet::LoadAndAddBasisSet, every coefficient array is a separate contracted shell
                if (angMomenta.size() > 1 && angMomenta.size() != coefficients.size())
                    throw std::runtime_error("Basis set shell has mismatched angular momenta and coefficient sets");

                for (size_t j = 0; j < coefficients.size(); j++)
                {
                    const int l = angMomenta[angMomenta.size() > 1 ? j : 0].get<int>();
                    if (l > maxL)
                        throw std::runtime_error("The basis set " + name + " has functions of angular momentum " +
                                                 std::to_string(l) + " but the integrals support at most " +
                                                 std::to_string(maxL));

                    Shell s;
                    s.l = l;
                    s.pure = pure;
                    s.centre = atom.GetPos();
                    s.atom = atomIdx;
                    for (size_t k = 0; k < coefficients[j].size(); k++)
                    {
                        const double coefficient = std::stod(coefficients[j][k].get<std::string>());
                        if (coefficient == 0.0)
                            continue;
                        s.exponents.push_back(std::stod(exponents[k].get<std::string>()));
                        s.coefficients.push_back(coefficient);
                    }
                    shells.push_back(std::move(s));
                }
            }
        }

        return shells;
    }
    //
    //
    BasisSet::BasisSet(const std::string &basisSetName, const Molecule &mol)
    {
        LoadAndAddBasisSet(basisSetName, mol);
    }
    //
    std::vector<std::string> BasisSet::ListBasisSets()
    {
        std::vector<std::string> names;
        for (const BasisSetInfo &info : BasisLibrary::List())
            names.push_back(info.name);
        return names;
    }
    //
    void BasisSet::LoadAndAddBasisSet(const std::string &basisSetName, const Molecule &mol)
    {
        const nlohmann::json basisSet = BasisLibrary::LoadJSON(basisSetName);
        //The shells only describe the basis set if every function so far came from a named basis set
        const bool trackShells = mBasisFuncs.empty() || HasShells();

        std::vector<Eigen::Vector3i> angularMomenta;
        auto GenerateAngularMomenta = [&angularMomenta](uint32_t angMom)
        {
            angularMomenta.clear();
            angularMomenta.reserve((angMom + 1) * (angMom + 2) / 2);

            for (uint32_t x = 0; x <= angMom; x++)
                for (uint32_t y = 0; y <= angMom; y++)
                    for (uint32_t z = 0; z <= angMom; z++)
                    {
                        if (x + y + z == angMom)
                            angularMomenta.emplace_back(x, y, z);
                    }
        };

        for (const Atom &a : mol.GetAtoms())
        {
            const std::string Z = std::to_string(a.GetCharge());
            if (!basisSet.at("elements").contains(Z) || !basisSet.at("elements").at(Z).contains("electron_shells"))
                throw std::runtime_error("The basis set " + basisSetName + " has no functions for the element Z = " + Z);
            const nlohmann::json &shells = basisSet.at("elements").at(Z).at("electron_shells");
            for (size_t i = 0; i < shells.size(); i++)
            {
                const nlohmann::json &shell = shells[i];
                const nlohmann::json &angMomenta = shell["angular_momentum"];
                const nlohmann::json &exponents = shell["exponents"];
                const nlohmann::json &coefficients = shell["coefficients"];

                // Every coefficient array is a separate contracted function. For Pople SP-type shells
                // (several angular momenta) the j-th array belongs to the j-th angular momentum; for
                // general contractions (one angular momentum) every array shares that angular momentum.
                if (angMomenta.size() > 1 && angMomenta.size() != coefficients.size())
                    throw std::runtime_error("Basis set shell has mismatched angular momenta and coefficient sets");

                for (size_t j = 0; j < coefficients.size(); j++)
                {
                    int angularMomentum = angMomenta[angMomenta.size() > 1 ? j : 0].get<int>();
                    GenerateAngularMomenta((uint32_t)angularMomentum);

                    const nlohmann::json &coeffCollection = coefficients[j];
                    for (const Eigen::Vector3i &angMom : angularMomenta)
                    {
                        CGF cgf(a.GetPos());
                        for (size_t k = 0; k < coeffCollection.size(); k++)
                        {
                            double coefficient = std::stod(coeffCollection[k].get<std::string>());
                            if (coefficient == 0.0)
                                continue;
                            double exponent = std::stod(exponents[k].get<std::string>());
                            cgf.Add(angMom, PGF(exponent, coefficient));
                        }
                        mBasisFuncs.push_back(cgf);
                    }
                }
            }
        }

        if (trackShells)
        {
            const std::vector<Shell> shells = BasisLibrary::LoadShells(basisSetName, mol.GetAtoms());
            mShells.insert(mShells.end(), shells.begin(), shells.end());
            BuildCartesianToSpherical();
        }
    }
    //
    void BasisSet::AddCGF(const CGF &cgf)
    {
        //Hand-built functions have no shells so the basis set becomes CGF-only
        mShells.clear();
        mCartesianToSpherical.resize(0, 0);
        mBasisFuncs.push_back(cgf);
    }
    //
    void BasisSet::BuildCartesianToSpherical()
    {
        //(2n - 1)!!, with (-1)!! = 1
        auto DoubleFactorial = [](int n) {
            double result = 1.0;
            for (int k = 2 * n - 1; k > 1; k -= 2)
                result *= k;
            return result;
        };

        size_t nFunctions = 0;
        for (const Shell &shell : mShells)
            nFunctions += shell.size();
        mCartesianToSpherical = Eigen::MatrixXd::Zero((Eigen::Index) mBasisFuncs.size(), (Eigen::Index) nFunctions);

        Eigen::Index cgf0 = 0, f0 = 0;
        for (const Shell &shell : mShells)
        {
            const int l = shell.l;
            const Eigen::Index nCart = (l + 1) * (l + 2) / 2, nFunc = (Eigen::Index) shell.size();
            //The shell's functions in libcint's Cartesian functions of the same contraction, phi_s = sum_c B(c, s) g_c
            const Eigen::MatrixXd B = shell.pure ? Integrals::Cint::CartesianToSolidHarmonic(l)
                                                 : Eigen::MatrixXd(Eigen::MatrixXd::Identity(nCart, nCart));

            //CGF order of the Cartesian components, as in LoadAndAddBasisSet
            auto CGFIndex = [l](int a, int b) {
                Eigen::Index idx = 0;
                for (int x = 0; x <= l; x++)
                    for (int y = 0; y <= l - x; y++)
                    {
                        if (x == a && y == b)
                            return idx;
                        idx++;
                    }
                throw std::logic_error("Invalid Cartesian component");
            };

            //libcint's Cartesian functions share one contraction, x^a y^b z^c R(r), whereas every CGF component has
            //normalised primitives (and the contraction of the file). The CGF x^a y^b z^c is
            //sqrt((2l-1)!! / ((2a-1)!!(2b-1)!!(2c-1)!!)) times the CGF x^l with its powers replaced, and both have
            //the same radial dependence, so
            //  g_abc = R sqrt((2a-1)!!(2b-1)!!(2c-1)!! / (2l-1)!!) phi_abc(CGF),  R = |g_x^l| / |phi_x^l(CGF)|
            const Eigen::Index leading = cgf0 + CGFIndex(l, 0);
            const double R = std::sqrt(Integrals::Cint::CartesianLeadingNorm2(shell) /
                                       Integrals::OverlapCGF(mBasisFuncs[leading], mBasisFuncs[leading]));
            //libcint's Cartesian order: x descending, then y descending
            Eigen::Index c = 0;
            for (int a = l; a >= 0; a--)
                for (int b = l - a; b >= 0; b--, c++)
                {
                    const int cz = l - a - b;
                    const double scale = R * std::sqrt(DoubleFactorial(a) * DoubleFactorial(b) * DoubleFactorial(cz) /
                                                       DoubleFactorial(l));
                    mCartesianToSpherical.row(cgf0 + CGFIndex(a, b)).segment(f0, nFunc) = scale * B.row(c);
                }

            cgf0 += nCart;
            f0 += nFunc;
        }
    }
    //
    size_t BasisSet::GetNoPrimitives() const
    {
        size_t numPrimitives = 0;

        for (const CGF &cgf : mBasisFuncs)
            numPrimitives += cgf.Size();

        return numPrimitives;
    }
    //
    void F12BasisSet::AddBasisSets(const std::string &hfBasisSetName, const std::string &cabsBasisSetName,
                                   const std::vector<Atom> &atoms)
    {
        mShells.clear();
        mHFShellsStartIdx = 0;
        mShells = BasisLibrary::LoadShells(hfBasisSetName, atoms);

        mCABSShellsSetStartIdx = mShells.size();

        const std::vector<Shell> cabsShells = BasisLibrary::LoadShells(cabsBasisSetName, atoms);
        mShells.insert(mShells.end(), cabsShells.begin(), cabsShells.end());

        mNumOfFuncs = 0;
        mMaxL = 0;
        mNumPrimitives = 0;
        for (auto &&shell : mShells)
        {
            mNumOfFuncs += shell.size();
            mNumPrimitives = std::max(shell.nprim(), mNumPrimitives);
            mMaxL = std::max(shell.l, mMaxL);
        }
    }
    //
    std::vector<size_t> F12BasisSet::ShellToBasisIdx() const
    {
        std::vector<size_t> result(mShells.size(), 0);

        size_t counter = 0;
        for (size_t i = 0; i < mShells.size(); i++)
        {
            result[i] = counter;
            counter += mShells[i].size();
        }

        return result;
    }
    //
    //
}
