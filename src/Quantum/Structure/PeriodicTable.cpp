#include "PeriodicTable.h"
//
#include <array>
#include <cctype>
#include <stdexcept>
#include <unordered_map>
#include <vector>

//
//
namespace SCESS::Chem {
    //
    //
    namespace {
        const std::array<std::string, MAX_ATOMIC_NUMBER + 1> SYMBOLS = {
            "",
            "H", "He",
            "Li", "Be", "B", "C", "N", "O", "F", "Ne",
            "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar",
            "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr",
            "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe",
            "Cs", "Ba",
            "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu",
            "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn",
            "Fr", "Ra",
            "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr",
            "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og",
        };
        //
        //Cordero et al. to curium, in angstrom
        constexpr double RADII[] = {
            0.0, 0.31, 0.28,
            1.28, 0.96, 0.84, 0.76, 0.71, 0.66, 0.57, 0.58,
            1.66, 1.41, 1.21, 1.11, 1.07, 1.05, 1.02, 1.06,
            2.03, 1.76, 1.70, 1.60, 1.53, 1.39, 1.39, 1.32, 1.26, 1.24, 1.32, 1.22, 1.22, 1.20, 1.19, 1.20, 1.20, 1.16,
            2.20, 1.95, 1.90, 1.75, 1.64, 1.54, 1.47, 1.46, 1.42, 1.39, 1.45, 1.44, 1.42, 1.39, 1.39, 1.38, 1.39, 1.40,
            2.44, 2.15,
            2.07, 2.04, 2.03, 2.01, 1.99, 1.98, 1.98, 1.96, 1.94, 1.92, 1.92, 1.89, 1.90, 1.87, 1.87,
            1.75, 1.70, 1.62, 1.51, 1.44, 1.41, 1.36, 1.36, 1.32, 1.45, 1.46, 1.48, 1.40, 1.50, 1.50,
            2.60, 2.21,
            2.15, 2.06, 2.00, 1.96, 1.90, 1.87, 1.80, 1.69,
        };
        constexpr double DEFAULT_RADIUS = 1.6;
        //
        bool InRange(int Z) {
            return Z >= 1 && Z <= MAX_ATOMIC_NUMBER;
        }
        //
        const std::vector<int> &Valences(int Z) {
            static const std::vector<int> NONE;
            static const std::unordered_map<int, std::vector<int> > TABLE = [] {
                std::unordered_map<int, std::vector<int> > t;
                t[1] = {1};
                for (const int Z: {3, 11, 19, 37, 55, 87})
                    t[Z] = {1};
                for (const int Z: {4, 12, 20, 38, 56, 88})
                    t[Z] = {2};
                for (const int Z: {2, 10, 18, 36, 54, 86})
                    t[Z] = {0};
                t[5] = {3};
                t[6] = {4};
                t[7] = {3, 5};
                t[8] = {2};
                t[9] = {1};
                t[13] = {3};
                t[14] = {4};
                t[15] = {3, 5};
                t[16] = {2, 4, 6};
                t[17] = {1, 3, 5, 7};
                t[31] = {3};
                t[32] = {4};
                t[33] = {3, 5};
                t[34] = {2, 4, 6};
                t[35] = {1, 3, 5, 7};
                t[49] = {3};
                t[50] = {2, 4};
                t[51] = {3, 5};
                t[52] = {2, 4, 6};
                t[53] = {1, 3, 5, 7};
                t[81] = {1, 3};
                t[82] = {2, 4};
                t[83] = {3, 5};
                t[84] = {2, 4, 6};
                t[85] = {1, 3, 5, 7};
                return t;
            }();
            const auto it = TABLE.find(Z);
            return it == TABLE.end() ? NONE : it->second;
        }
    }
    //
    //
    int SymbolToZ(std::string_view symbol) {
        static const std::unordered_map<std::string, int> LOOKUP = [] {
            std::unordered_map<std::string, int> map;
            for (int Z = 1; Z <= MAX_ATOMIC_NUMBER; Z++) {
                std::string key = SYMBOLS[Z];
                for (char &c: key)
                    c = (char) std::tolower((unsigned char) c);
                map[key] = Z;
            }
            return map;
        }();
        std::string key(symbol);
        for (char &c: key)
            c = (char) std::tolower((unsigned char) c);
        const auto it = LOOKUP.find(key);
        return it == LOOKUP.end() ? 0 : it->second;
    }
    //
    const std::string &ZToSymbol(int Z) {
        if (!InRange(Z))
            throw std::out_of_range("There is no element with atomic number " + std::to_string(Z));
        return SYMBOLS[Z];
    }
    //
    double CovalentRadius(int Z) {
        if (Z >= 1 && Z < (int) std::size(RADII))
            return RADII[Z];
        return DEFAULT_RADIUS;
    }
    //
    std::span<const int> DefaultValences(int Z) {
        return Valences(Z);
    }
    //
    int Period(int Z) {
        constexpr int ENDS[] = {2, 10, 18, 36, 54, 86, 118};
        for (int p = 0; p < 7; p++)
            if (Z <= ENDS[p])
                return p + 1;
        return 0;
    }
    //
    int Group(int Z) {
        if (Z == 1)
            return 1;
        if (Z == 2)
            return 18;
        if (Z <= 18) {
            const int p = Z <= 10 ? Z - 2 : Z - 10;
            return p <= 2 ? p : p + 10;
        }
        if (Z <= 54)
            return Z <= 36 ? Z - 18 : Z - 36;
        //Periods 6 and 7: the lanthanides (57-71) and actinides (89-103) are in group 3
        const int start = Z <= 86 ? 55 : 87;
        const int offset = Z - start;
        if (offset < 2)
            return offset + 1;
        if (offset <= 16)
            return 3;
        return offset - 13;
    }
    //
    std::span<const int> ChargedValences(int Z, int formalCharge) {
        if (formalCharge == 0 || !InRange(Z))
            return Valences(Z);
        const int g = Group(Z), iso = Z - formalCharge;
        //Only within the p block of the same period, e.g. N+ -> C, O- -> F, B- -> C
        if (g >= 13 && g <= 17 && InRange(iso) && Period(iso) == Period(Z)) {
            //A halogen anion is like a noble gas (no bonds); a boron cation, like beryllium, keeps boron's valence
            if (Group(iso) >= 13)
                return Valences(iso);
        }
        return Valences(Z);
    }
    //
    //
}
