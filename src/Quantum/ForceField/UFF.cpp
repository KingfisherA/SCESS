#include <Quantum/Q_PCH.h>
//
#include "UFF.h"
//
#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>
#include <unordered_map>

//
//
namespace SCESS::ForceField {
    //
    //
    using namespace Eigen;
    //
    //
    namespace {
        //The UFF parameters of an atom type (Rappe et al., table 1): the bond radius r1 (angstrom), the natural angle
        //theta0 (degrees), the van der Waals distance x1 (angstrom) and well depth D1 (kcal / mol), the effective
        //charge Z1, the sp3 and sp2 torsional barriers V1 and U1 (kcal / mol) and the GMP electronegativity Xi
        struct AtomParams {
            const char *label;
            double r1, theta0, x1, D1, Z1, V1, U1, Xi;
        };
        //
        constexpr AtomParams PARAMETERS[] = {
            {"H_", 0.354, 180.0, 2.886, 0.044, 0.712, 0.0, 0.0, 4.528},
            {"He4+4", 0.849, 90.0, 2.362, 0.056, 0.098, 0.0, 0.0, 9.66},
            {"Li", 1.336, 180.0, 2.451, 0.025, 1.026, 0.0, 2.0, 3.006},
            {"Be3+2", 1.074, 109.47, 2.745, 0.085, 1.565, 0.0, 2.0, 4.877},
            {"B_3", 0.838, 109.47, 4.083, 0.18, 1.755, 0.0, 2.0, 5.11},
            {"B_2", 0.828, 120.0, 4.083, 0.18, 1.755, 0.0, 2.0, 5.11},
            {"C_3", 0.757, 109.47, 3.851, 0.105, 1.912, 2.119, 2.0, 5.343},
            {"C_R", 0.729, 120.0, 3.851, 0.105, 1.912, 0.0, 2.0, 5.343},
            {"C_2", 0.732, 120.0, 3.851, 0.105, 1.912, 0.0, 2.0, 5.343},
            {"C_1", 0.706, 180.0, 3.851, 0.105, 1.912, 0.0, 2.0, 5.343},
            {"N_3", 0.7, 106.7, 3.66, 0.069, 2.544, 0.45, 2.0, 6.899},
            {"N_R", 0.699, 120.0, 3.66, 0.069, 2.544, 0.0, 2.0, 6.899},
            {"N_2", 0.685, 111.2, 3.66, 0.069, 2.544, 0.0, 2.0, 6.899},
            {"N_1", 0.656, 180.0, 3.66, 0.069, 2.544, 0.0, 2.0, 6.899},
            {"O_3", 0.658, 104.51, 3.5, 0.06, 2.3, 0.018, 2.0, 8.741},
            {"O_R", 0.68, 110.0, 3.5, 0.06, 2.3, 0.0, 2.0, 8.741},
            {"O_2", 0.634, 120.0, 3.5, 0.06, 2.3, 0.0, 2.0, 8.741},
            {"O_1", 0.639, 180.0, 3.5, 0.06, 2.3, 0.0, 2.0, 8.741},
            {"F_", 0.668, 180.0, 3.364, 0.05, 1.735, 0.0, 2.0, 10.874},
            {"Ne4+4", 0.92, 90.0, 3.243, 0.042, 0.194, 0.0, 2.0, 11.04},
            {"Na", 1.539, 180.0, 2.983, 0.03, 1.081, 0.0, 1.25, 2.843},
            {"Mg3+2", 1.421, 109.47, 3.021, 0.111, 1.787, 0.0, 1.25, 3.951},
            {"Al3", 1.244, 109.47, 4.499, 0.505, 1.792, 0.0, 1.25, 4.06},
            {"Si3", 1.117, 109.47, 4.295, 0.402, 2.323, 1.225, 1.25, 4.168},
            {"P_3+3", 1.101, 93.8, 4.147, 0.305, 2.863, 2.4, 1.25, 5.463},
            {"P_3+5", 1.056, 109.47, 4.147, 0.305, 2.863, 2.4, 1.25, 5.463},
            {"S_3+2", 1.064, 92.1, 4.035, 0.274, 2.703, 0.484, 1.25, 6.928},
            {"S_3+4", 1.049, 103.2, 4.035, 0.274, 2.703, 0.484, 1.25, 6.928},
            {"S_3+6", 1.027, 109.47, 4.035, 0.274, 2.703, 0.484, 1.25, 6.928},
            {"S_R", 1.077, 92.2, 4.035, 0.274, 2.703, 0.0, 1.25, 6.928},
            {"S_2", 0.854, 120.0, 4.035, 0.274, 2.703, 0.0, 1.25, 6.928},
            {"Cl", 1.044, 180.0, 3.947, 0.227, 2.348, 0.0, 1.25, 8.564},
            {"Ar4+4", 1.032, 90.0, 3.868, 0.185, 0.3, 0.0, 1.25, 9.465},
            {"K_", 1.953, 180.0, 3.812, 0.035, 1.165, 0.0, 0.7, 2.421},
            {"Ca6+2", 1.761, 90.0, 3.399, 0.238, 2.141, 0.0, 0.7, 3.231},
            {"Sc3+3", 1.513, 109.47, 3.295, 0.019, 2.592, 0.0, 0.7, 3.395},
            {"Ti3+4", 1.412, 109.47, 3.175, 0.017, 2.659, 0.0, 0.7, 3.47},
            {"Ti6+4", 1.412, 90.0, 3.175, 0.017, 2.659, 0.0, 0.7, 3.47},
            {"V_3+5", 1.402, 109.47, 3.144, 0.016, 2.679, 0.0, 0.7, 3.65},
            {"Cr6+3", 1.345, 90.0, 3.023, 0.015, 2.463, 0.0, 0.7, 3.415},
            {"Mn6+2", 1.382, 90.0, 2.961, 0.013, 2.43, 0.0, 0.7, 3.325},
            {"Fe3+2", 1.27, 109.47, 2.912, 0.013, 2.43, 0.0, 0.7, 3.76},
            {"Fe6+2", 1.335, 90.0, 2.912, 0.013, 2.43, 0.0, 0.7, 3.76},
            {"Co6+3", 1.241, 90.0, 2.872, 0.014, 2.43, 0.0, 0.7, 4.105},
            {"Ni4+2", 1.164, 90.0, 2.834, 0.015, 2.43, 0.0, 0.7, 4.465},
            {"Cu3+1", 1.302, 109.47, 3.495, 0.005, 1.756, 0.0, 0.7, 4.2},
            {"Zn3+2", 1.193, 109.47, 2.763, 0.124, 1.308, 0.0, 0.7, 5.106},
            {"Ga3+3", 1.26, 109.47, 4.383, 0.415, 1.821, 0.0, 0.7, 3.641},
            {"Ge3", 1.197, 109.47, 4.28, 0.379, 2.789, 0.701, 0.7, 4.051},
            {"As3+3", 1.211, 92.1, 4.23, 0.309, 2.864, 1.5, 0.7, 5.188},
            {"Se3+2", 1.19, 90.6, 4.205, 0.291, 2.764, 0.335, 0.7, 6.428},
            {"Br", 1.192, 180.0, 4.189, 0.251, 2.519, 0.0, 0.7, 7.79},
            {"Kr4+4", 1.147, 90.0, 4.141, 0.22, 0.452, 0.0, 0.7, 8.505},
            {"Rb", 2.26, 180.0, 4.114, 0.04, 1.592, 0.0, 0.2, 2.331},
            {"Sr6+2", 2.052, 90.0, 3.641, 0.235, 2.449, 0.0, 0.2, 3.024},
            {"Y_3+3", 1.698, 109.47, 3.345, 0.072, 3.257, 0.0, 0.2, 3.83},
            {"Zr3+4", 1.564, 109.47, 3.124, 0.069, 3.667, 0.0, 0.2, 3.4},
            {"Nb3+5", 1.473, 109.47, 3.165, 0.059, 3.618, 0.0, 0.2, 3.55},
            {"Mo6+6", 1.467, 90.0, 3.052, 0.056, 3.4, 0.0, 0.2, 3.465},
            {"Mo3+6", 1.484, 109.47, 3.052, 0.056, 3.4, 0.0, 0.2, 3.465},
            {"Tc6+5", 1.322, 90.0, 2.998, 0.048, 3.4, 0.0, 0.2, 3.29},
            {"Ru6+2", 1.478, 90.0, 2.963, 0.056, 3.4, 0.0, 0.2, 3.575},
            {"Rh6+3", 1.332, 90.0, 2.929, 0.053, 3.5, 0.0, 0.2, 3.975},
            {"Pd4+2", 1.338, 90.0, 2.899, 0.048, 3.21, 0.0, 0.2, 4.32},
            {"Ag1+1", 1.386, 180.0, 3.148, 0.036, 1.956, 0.0, 0.2, 4.436},
            {"Cd3+2", 1.403, 109.47, 2.848, 0.228, 1.65, 0.0, 0.2, 5.034},
            {"In3+3", 1.459, 109.47, 4.463, 0.599, 2.07, 0.0, 0.2, 3.506},
            {"Sn3", 1.398, 109.47, 4.392, 0.567, 2.961, 0.199, 0.2, 3.987},
            {"Sb3+3", 1.407, 91.6, 4.42, 0.449, 2.704, 1.1, 0.2, 4.899},
            {"Te3+2", 1.386, 90.25, 4.47, 0.398, 2.882, 0.3, 0.2, 5.816},
            {"I_", 1.382, 180.0, 4.5, 0.339, 2.65, 0.0, 0.2, 6.822},
            {"Xe4+4", 1.267, 90.0, 4.404, 0.332, 0.556, 0.0, 0.2, 7.595},
        };
        //
        const AtomParams &Params(const std::string &label) {
            for (const AtomParams &p: PARAMETERS)
                if (label == p.label)
                    return p;
            throw std::logic_error("No UFF parameters for the atom type " + label);
        }
        //
        //Covalent radii (Cordero et al., Dalton Trans. 2832 (2008)) in angstrom, for finding the bonds, by atomic
        //number up to xenon
        constexpr double COVALENT_RADII[] = {
            0.0, 0.31, 0.28,
            1.28, 0.96, 0.84, 0.76, 0.71, 0.66, 0.57, 0.58,
            1.66, 1.41, 1.21, 1.11, 1.07, 1.05, 1.02, 1.06,
            2.03, 1.76, 1.70, 1.60, 1.53, 1.39, 1.39, 1.32, 1.26, 1.24, 1.32, 1.22, 1.22, 1.20, 1.19, 1.20, 1.20, 1.16,
            2.20, 1.95, 1.90, 1.75, 1.64, 1.54, 1.47, 1.46, 1.42, 1.39, 1.45, 1.44, 1.42, 1.39, 1.39, 1.38, 1.39, 1.40,
        };
        constexpr int MAX_ELEMENT = (int) std::size(COVALENT_RADII) - 1;
        //Atoms are bonded when closer than the sum of their covalent radii plus this, in angstrom
        constexpr double BOND_TOLERANCE = 0.4;
        //
        //Group of the periodic table (1-18) of an element up to xenon
        int Group(int Z) {
            if (Z == 1)
                return 1;
            if (Z == 2)
                return 18;
            if (Z <= 18) {
                const int p = Z <= 10 ? Z - 2 : Z - 10;
                return p <= 2 ? p : p + 10;
            }
            return Z <= 36 ? Z - 18 : Z - 36;
        }
        //
        bool IsMainGroup(int Z) {
            const int g = Group(Z);
            return g <= 2 || g >= 13;
        }
        //
        bool IsGroup16(int Z) {
            return Z == 8 || Z == 16 || Z == 34 || Z == 52;
        }
        //
        //The coordination geometry of an atom type, from its third character
        enum class Hybrid {
            None,
            Linear,
            Trigonal,
            Tetrahedral,
            SquarePlanar,
            Octahedral
        };
        //
        Hybrid TypeHybrid(const std::string &label) {
            if (label.size() < 3)
                return Hybrid::None;
            switch (label[2]) {
                case '1': return Hybrid::Linear;
                case '2':
                case 'R': return Hybrid::Trigonal;
                case '3': return Hybrid::Tetrahedral;
                case '4': return Hybrid::SquarePlanar;
                case '6': return Hybrid::Octahedral;
                default: return Hybrid::None;
            }
        }
        //
        uint64_t BondKey(size_t a, size_t b) {
            if (a > b)
                std::swap(a, b);
            return ((uint64_t) a << 32) | (uint64_t) b;
        }
        //
        //The natural bond length (angstrom) between two atom types (Rappe et al., equations 2-4)
        double RestLength(double order, const AtomParams &a, const AtomParams &b) {
            //Pauling's bond order correction, lambda = 0.1332
            const double rBO = -0.1332 * (a.r1 + b.r1) * std::log(order);
            //O'Keefe and Breese's electronegativity correction
            const double dX = std::sqrt(a.Xi) - std::sqrt(b.Xi);
            const double rEN = a.r1 * b.r1 * dX * dX / (a.Xi * a.r1 + b.Xi * b.r1);
            return a.r1 + b.r1 + rBO - rEN;
        }
        //
        //664.12 = 2 x 332.06, the conversion of e^2 / angstrom to kcal / mol
        constexpr double G2 = 664.12;
        //
        //The torsional barrier about a bond between two sp2 atoms (Rappe et al., equation 17)
        double SP2Barrier(double order, const AtomParams &a, const AtomParams &b) {
            return 5.0 * std::sqrt(a.U1 * b.U1) * (1.0 + 4.18 * std::log(order));
        }
        //
        //The 5 and 6 membered rings, each as its atoms in order around the ring
        std::vector<std::vector<size_t> > SmallRings(const std::vector<std::vector<size_t> > &neighbours) {
            std::vector<std::vector<size_t> > rings;
            std::set<std::vector<size_t> > seen;
            std::vector<size_t> path;
            //Paths from the ring's lowest atom through higher atoms only, so each ring is found from one start
            std::function<void(size_t)> Extend = [&](size_t atom) {
                const size_t start = path.front();
                for (const size_t next: neighbours[atom]) {
                    if (next == start && path.size() >= 5) {
                        std::vector<size_t> key = path;
                        std::ranges::sort(key);
                        if (seen.insert(key).second)
                            rings.push_back(path);
                        continue;
                    }
                    if (next <= start || path.size() >= 6 || std::ranges::find(path, next) != path.end())
                        continue;
                    path.push_back(next);
                    Extend(next);
                    path.pop_back();
                }
            };
            for (size_t a = 0; a < neighbours.size(); a++) {
                if (neighbours[a].size() < 2)
                    continue;
                path = {a};
                Extend(a);
            }
            return rings;
        }
    }
    //
    //
    double Topology::BondOrder(size_t a, size_t b) const {
        for (const Bond &bond: bonds)
            if ((bond.atom1 == a && bond.atom2 == b) || (bond.atom1 == b && bond.atom2 == a))
                return bond.order;
        return 0.0;
    }
    //
    namespace {
        //The atomic numbers of a molecule, checked to have UFF types
        std::vector<int> CheckedElements(const Molecule &molecule) {
            const size_t n = molecule.GetNoAtoms();
            std::vector<int> Z(n);
            for (size_t a = 0; a < n; a++) {
                Z[a] = molecule.GetAtom(a).GetCharge();
                if (Z[a] < 1 || Z[a] > MAX_ELEMENT)
                    throw std::invalid_argument("UFF has no atom types for " + molecule.GetAtom(a).GetAtomSymbol());
            }
            return Z;
        }
        //
        //The bonds with atom1 < atom2, sorted, and the sorted neighbours of each atom; throws for a bond to an atom
        //that is not in the molecule, of an atom to itself or given twice
        std::vector<std::vector<size_t> > Normalise(std::vector<Bond> &bonds, size_t n) {
            for (Bond &bond: bonds) {
                if (bond.atom1 > bond.atom2)
                    std::swap(bond.atom1, bond.atom2);
                if (bond.atom2 >= n || bond.atom1 == bond.atom2)
                    throw std::invalid_argument("A bond between atoms " + std::to_string(bond.atom1 + 1) + " and " +
                                                std::to_string(bond.atom2 + 1) + " is not possible in a molecule of " +
                                                std::to_string(n) + " atoms");
            }
            std::ranges::sort(bonds, [](const Bond &x, const Bond &y) {
                return std::tie(x.atom1, x.atom2) < std::tie(y.atom1, y.atom2);
            });
            std::vector<std::vector<size_t> > neighbours(n);
            for (size_t i = 0; i < bonds.size(); i++) {
                if (i > 0 && bonds[i].atom1 == bonds[i - 1].atom1 && bonds[i].atom2 == bonds[i - 1].atom2)
                    throw std::invalid_argument("The bond between atoms " + std::to_string(bonds[i].atom1 + 1) +
                                                " and " + std::to_string(bonds[i].atom2 + 1) + " is given twice");
                neighbours[bonds[i].atom1].push_back(bonds[i].atom2);
                neighbours[bonds[i].atom2].push_back(bonds[i].atom1);
            }
            for (std::vector<size_t> &list: neighbours)
                std::ranges::sort(list);
            return neighbours;
        }
        //
        std::unordered_map<uint64_t, size_t> IndexBonds(const std::vector<Bond> &bonds) {
            std::unordered_map<uint64_t, size_t> index;
            for (size_t i = 0; i < bonds.size(); i++)
                index[BondKey(bonds[i].atom1, bonds[i].atom2)] = i;
            return index;
        }
    }
    //
    Topology PerceiveTopology(const Molecule &molecule) {
        std::vector<Bond> bonds = PerceiveBonds(molecule);
        AssignBondOrders(molecule, bonds);
        return BuildTopology(molecule, std::move(bonds));
    }
    //
    std::vector<Bond> PerceiveBonds(const Molecule &molecule) {
        const size_t n = molecule.GetNoAtoms();
        const std::vector<int> Z = CheckedElements(molecule);
        std::vector<Vector3d> r(n);
        for (size_t a = 0; a < n; a++)
            r[a] = molecule.GetAtom(a).GetPos() / ANGSTROM_2_BOHR;

        // -- Bonds from the distances --
        //Each candidate with its distance relative to the sum of the covalent radii
        struct Candidate {
            size_t a, b;
            double relative;
        };
        std::vector<Candidate> candidates;
        for (size_t a = 0; a < n; a++)
            for (size_t b = a + 1; b < n; b++) {
                const double sum = COVALENT_RADII[Z[a]] + COVALENT_RADII[Z[b]];
                const double d = (r[a] - r[b]).norm();
                if (d < sum + BOND_TOLERANCE)
                    candidates.push_back({a, b, d / sum});
            }
        //Closest first, so a hydrogen (which takes one bond) keeps its closest partner
        std::ranges::sort(candidates, {}, &Candidate::relative);
        std::vector<Bond> bonds;
        std::vector<size_t> count(n, 0);
        for (const Candidate &c: candidates) {
            if ((Z[c.a] == 1 && count[c.a] > 0) || (Z[c.b] == 1 && count[c.b] > 0))
                continue;
            count[c.a]++;
            count[c.b]++;
            bonds.push_back({std::min(c.a, c.b), std::max(c.a, c.b), 1.0});
        }
        Normalise(bonds, n);
        return bonds;
    }
    //
    void AssignBondOrders(const Molecule &molecule, std::vector<Bond> &bonds) {
        const size_t n = molecule.GetNoAtoms();
        const std::vector<int> Z = CheckedElements(molecule);
        const std::vector<std::vector<size_t> > nb = Normalise(bonds, n);
        for (Bond &bond: bonds)
            bond.order = 1.0;
        auto CN = [&](size_t a) { return nb[a].size(); };
        const std::unordered_map<uint64_t, size_t> bondIndex = IndexBonds(bonds);
        auto BondOf = [&](size_t a, size_t b) -> Bond & { return bonds[bondIndex.at(BondKey(a, b))]; };

        // -- Bond orders: a Kekule structure from the valences --
        //The most bonds (counting multiplicity) of each atom; atoms other than H and the p block take single bonds
        std::vector<int> free(n, 0), expansion(n, 0);
        for (size_t a = 0; a < n; a++) {
            const int cn = (int) CN(a), g = Group(Z[a]);
            int valence = cn;
            if (Z[a] == 1)
                valence = 1;
            else if (Z[a] == 5)
                valence = 3;
            else if (g == 14)
                valence = 4;
            else if (g == 15)
                valence = Z[a] == 7 ? (cn >= 4 ? 4 : 3) : (cn <= 3 ? 3 : 5);
            else if (g == 16)
                valence = Z[a] == 8 ? 2 : (cn <= 2 ? 2 : cn == 3 ? 4 : 6);
            else if (g == 17)
                valence = 1;
            free[a] = std::max(0, valence - cn);
            //Charge separated structures: N may take a fourth bond (nitro groups, isocyanides), a terminal O a third
            //(carbon monoxide) and S, Se, Te, P, As and Sb two more (sulfur dioxide)
            if (Z[a] == 7)
                expansion[a] = 4 - std::max(valence, cn);
            else if (Z[a] == 8 && cn == 1)
                expansion[a] = 1;
            else if ((g == 16 || g == 15) && Z[a] > 10)
                expansion[a] = std::max(0, (g == 16 ? 6 : 5) - std::max(valence, cn));
        }

        auto Unsaturated = [&](size_t a) {
            size_t count = 0;
            for (const size_t b: nb[a])
                if (free[b] > 0)
                    count++;
            return count;
        };
        //Adds multiple bonds until no two bonded atoms both have valence to spare: the atom with the fewest options
        //first, so the forced choices (e.g. around a ring) are made before they can be spoilt
        auto Match = [&] {
            for (;;) {
                size_t best = n, bestCount = SIZE_MAX;
                for (size_t a = 0; a < n; a++) {
                    if (free[a] <= 0)
                        continue;
                    const size_t count = Unsaturated(a);
                    if (count > 0 && count < bestCount) {
                        best = a;
                        bestCount = count;
                    }
                }
                if (best == n)
                    return;
                size_t partner = n, partnerCount = SIZE_MAX;
                for (const size_t b: nb[best])
                    if (free[b] > 0 && Unsaturated(b) < partnerCount) {
                        partner = b;
                        partnerCount = Unsaturated(b);
                    }
                BondOf(best, partner).order += 1.0;
                free[best]--;
                free[partner]--;
            }
        };
        Match();
        for (bool expanded = true; expanded;) {
            expanded = false;
            for (size_t a = 0; a < n && !expanded; a++) {
                if (free[a] <= 0 || Z[a] == 1)
                    continue;
                for (const size_t b: nb[a])
                    if (free[b] == 0 && expansion[b] > 0) {
                        const int step = Z[b] > 10 ? 2 : 1;
                        free[b] += std::min(step, expansion[b]);
                        expansion[b] -= std::min(step, expansion[b]);
                        expanded = true;
                        break;
                    }
            }
            if (expanded)
                Match();
        }
    }
    //
    Topology BuildTopology(const Molecule &molecule, std::vector<Bond> bonds) {
        const size_t n = molecule.GetNoAtoms();
        const std::vector<int> Z = CheckedElements(molecule);
        for (const Bond &bond: bonds)
            if (bond.order != 1.0 && bond.order != 1.5 && bond.order != 2.0 && bond.order != 3.0)
                throw std::invalid_argument("A bond order of " + std::to_string(bond.order) +
                                            " is not 1, 1.5 (aromatic), 2 or 3");
        Topology topology;
        topology.neighbours = Normalise(bonds, n);
        topology.bonds = std::move(bonds);
        const auto &nb = topology.neighbours;
        auto CN = [&](size_t a) { return nb[a].size(); };
        const std::unordered_map<uint64_t, size_t> bondIndex = IndexBonds(topology.bonds);
        auto BondOf = [&](size_t a, size_t b) -> Bond & { return topology.bonds[bondIndex.at(BondKey(a, b))]; };

        // -- Aromatic 5 and 6 membered rings --
        //Atoms with a bond given as aromatic are aromatic, as are the atoms of the Kekule rings below
        topology.aromatic.assign(n, false);
        for (const Bond &bond: topology.bonds)
            if (bond.order == 1.5)
                topology.aromatic[bond.atom1] = topology.aromatic[bond.atom2] = true;
        const std::vector<std::vector<size_t> > rings = SmallRings(nb);
        std::vector<bool> inRing(n, false);
        for (const auto &ring: rings)
            for (const size_t a: ring)
                inRing[a] = true;
        auto HasDouble = [&](size_t a, bool toRingCN) {
            for (const size_t b: nb[a])
                if (BondOf(a, b).order == 2.0 && (!toRingCN || (inRing[b] && (Z[b] == 6 || Z[b] == 7))))
                    return true;
            return false;
        };
        auto HasMultiple = [&](size_t a) {
            for (const size_t b: nb[a])
                if (BondOf(a, b).order > 1.0)
                    return true;
            return false;
        };
        std::vector<std::vector<size_t> > aromaticRings;
        for (const auto &ring: rings) {
            int pi = 0, donors = 0;
            for (const size_t a: ring) {
                const size_t cn = CN(a);
                if ((Z[a] == 6 && cn == 3 && HasDouble(a, true)) || (Z[a] == 7 && cn == 2 && HasDouble(a, true)))
                    pi++;
                else if ((Z[a] == 7 && cn == 3 && !HasMultiple(a)) || (IsGroup16(Z[a]) && cn == 2 && !HasMultiple(a)))
                    donors++;
            }
            const bool aromatic = ring.size() == 6 ? pi == 6 : pi == 4 && donors == 1;
            if (aromatic)
                aromaticRings.push_back(ring);
        }
        for (const auto &ring: aromaticRings)
            for (size_t i = 0; i < ring.size(); i++) {
                topology.aromatic[ring[i]] = true;
                BondOf(ring[i], ring[(i + 1) % ring.size()]).order = 1.5;
            }

        // -- Conjugation, as RDKit marks it --
        //A bond is conjugated if it is a multiple (or aromatic) bond, or a bond next to one, at an atom of 2 or 3
        //bonds whose other neighbour (a non-hydrogen atom of at most 3 bonds) is a conjugation candidate. As in
        //RDKit's isAtomConjugCand, a candidate is not a group 15 or 16 atom below the first row (unless it is a
        //group 16 atom with one bond) and has pi electrons to offer (RDKit's countAtomElec): it is not univalent,
        //has at most 3 bonds and has a free valence or a lone pair. So halogens, BH2 and SiH3 do not conjugate.
        auto ConjugationCandidate = [&](size_t a) {
            const int g = Group(Z[a]), cn = (int) CN(a);
            if (!(Z[a] <= 10 || (g != 15 && g != 16) || (g == 16 && cn < 2)))
                return false;
            //RDKit's default valences (none for the transition metals) and outer shell electrons
            const int dv = g >= 3 && g <= 12 ? -1 : g <= 2 ? g : g == 13 ? 3 : g == 14 ? 4 : g == 18 ? 0 : 18 - g;
            const int outer = g <= 2 ? g : g - 10;
            if (dv <= 1 || cn > 3)
                return false;
            return (dv - cn) + std::max(outer - dv, 0) > 0;
        };
        std::vector<bool> conjugatedBond(topology.bonds.size(), false);
        for (size_t x = 0; x < n; x++) {
            if (!ConjugationCandidate(x) || CN(x) < 2 || CN(x) > 3)
                continue;
            for (const size_t y1: nb[x]) {
                if (BondOf(x, y1).order < 1.5)
                    continue;
                for (const size_t y2: nb[x]) {
                    if (y2 == y1 || Z[y2] == 1 || CN(y2) > 3 || !ConjugationCandidate(y2))
                        continue;
                    conjugatedBond[bondIndex.at(BondKey(x, y1))] = true;
                    conjugatedBond[bondIndex.at(BondKey(x, y2))] = true;
                }
            }
        }
        std::vector<bool> conjugated(n, false);
        for (size_t i = 0; i < topology.bonds.size(); i++)
            if (conjugatedBond[i])
                conjugated[topology.bonds[i].atom1] = conjugated[topology.bonds[i].atom2] = true;

        // -- Atom types --
        topology.types.resize(n);
        for (size_t a = 0; a < n; a++) {
            const size_t cn = CN(a);
            int doubles = 0, triples = 0;
            double valence = 0.0;
            for (const size_t b: nb[a]) {
                const double order = BondOf(a, b).order;
                valence += order;
                doubles += order == 2.0;
                triples += order == 3.0;
            }
            const bool aromatic = topology.aromatic[a], conj = conjugated[a];
            const bool linear = triples > 0 || doubles >= 2;
            std::string type;
            switch (Z[a]) {
                case 1: type = "H_"; break;
                case 5: type = cn >= 4 ? "B_3" : "B_2"; break;
                case 6:
                    if (aromatic)
                        type = "C_R";
                    else if (linear || cn == 1)
                        type = "C_1";
                    else if (doubles == 1 || cn == 3)
                        type = conj ? "C_R" : "C_2";
                    else
                        type = "C_3";
                    break;
                case 7:
                    if (aromatic)
                        type = "N_R";
                    else if (linear)
                        type = "N_1";
                    else if (doubles == 1)
                        type = conj ? "N_R" : "N_2";
                    //A lone pair next to a pi system makes the nitrogen sp2, e.g. in amides and anilines
                    else
                        type = conj && cn <= 3 ? "N_R" : "N_3";
                    break;
                case 8:
                    if (aromatic)
                        type = "O_R";
                    else if (triples > 0)
                        type = "O_1";
                    else if (doubles == 1)
                        type = conj ? "O_R" : "O_2";
                    else
                        type = conj && cn <= 2 ? "O_R" : "O_3";
                    break;
                case 9: type = "F_"; break;
                case 15: type = valence <= 3.5 ? "P_3+3" : "P_3+5"; break;
                case 16:
                    //sp2 when the bonds and lone pairs number 3, e.g. thiones and SO2, otherwise sp3 typed by the
                    //valence, e.g. S_3+4 for sulfoxides and S_3+6 for sulfones
                    if (aromatic)
                        type = "S_R";
                    else if (doubles > 0 && (double) cn + std::max(0.0, (6.0 - valence) / 2.0) <= 3.0)
                        type = conj ? "S_R" : "S_2";
                    else
                        type = valence <= 2.5 ? "S_3+2" : valence <= 4.5 ? "S_3+4" : "S_3+6";
                    break;
                case 17: type = "Cl"; break;
                case 22: type = cn >= 5 ? "Ti6+4" : "Ti3+4"; break;
                case 26: type = cn >= 5 ? "Fe6+2" : "Fe3+2"; break;
                case 42: type = cn >= 5 ? "Mo6+6" : "Mo3+6"; break;
                default: {
                    //Every other element has one type
                    static const std::unordered_map<int, const char *> SINGLE = {
                        {2, "He4+4"}, {3, "Li"}, {4, "Be3+2"}, {10, "Ne4+4"}, {11, "Na"}, {12, "Mg3+2"},
                        {13, "Al3"}, {14, "Si3"}, {18, "Ar4+4"}, {19, "K_"}, {20, "Ca6+2"}, {21, "Sc3+3"},
                        {23, "V_3+5"}, {24, "Cr6+3"}, {25, "Mn6+2"}, {27, "Co6+3"}, {28, "Ni4+2"}, {29, "Cu3+1"},
                        {30, "Zn3+2"}, {31, "Ga3+3"}, {32, "Ge3"}, {33, "As3+3"}, {34, "Se3+2"}, {35, "Br"},
                        {36, "Kr4+4"}, {37, "Rb"}, {38, "Sr6+2"}, {39, "Y_3+3"}, {40, "Zr3+4"}, {41, "Nb3+5"},
                        {43, "Tc6+5"}, {44, "Ru6+2"}, {45, "Rh6+3"}, {46, "Pd4+2"}, {47, "Ag1+1"}, {48, "Cd3+2"},
                        {49, "In3+3"}, {50, "Sn3"}, {51, "Sb3+3"}, {52, "Te3+2"}, {53, "I_"}, {54, "Xe4+4"},
                    };
                    type = SINGLE.at(Z[a]);
                    break;
                }
            }
            topology.types[a] = type;
        }
        return topology;
    }
    //
    //
    UFF::UFF(const Molecule &molecule) : UFF(molecule, PerceiveTopology(molecule)) {
    }
    //
    UFF::UFF(const Molecule &molecule, Topology topology) : mTopology(std::move(topology)) {
        if (mTopology.types.size() != molecule.GetNoAtoms())
            throw std::invalid_argument("The UFF topology is of a different molecule");
        for (const Atom &atom: molecule.GetAtoms())
            mElements.push_back(atom.GetCharge());
        Build();
    }
    //
    void UFF::Build() {
        const size_t n = GetNoAtoms();
        const auto &nb = mTopology.neighbours;
        std::vector<const AtomParams *> params(n);
        std::vector<Hybrid> hybrid(n);
        for (size_t a = 0; a < n; a++) {
            params[a] = &Params(mTopology.types[a]);
            hybrid[a] = TypeHybrid(mTopology.types[a]);
        }
        std::unordered_map<uint64_t, double> orders;
        for (const Bond &bond: mTopology.bonds)
            orders[BondKey(bond.atom1, bond.atom2)] = bond.order;
        auto Order = [&](size_t a, size_t b) { return orders.at(BondKey(a, b)); };

        // -- Bond stretches (equations 1a, 2 and 6) --
        for (const Bond &bond: mTopology.bonds) {
            const AtomParams &a = *params[bond.atom1], &b = *params[bond.atom2];
            const double r0 = RestLength(bond.order, a, b);
            mBonds.push_back({bond.atom1, bond.atom2, r0, G2 * a.Z1 * b.Z1 / (r0 * r0 * r0)});
        }

        // -- Angle bends (equations 10, 11 and 13) --
        for (size_t j = 0; j < n; j++) {
            const AtomParams &centre = *params[j];
            const double theta0 = centre.theta0 * std::numbers::pi / 180.0;
            const double cos0 = std::cos(theta0);
            int order = 0;
            if (hybrid[j] == Hybrid::Linear || centre.theta0 > 179.0)
                order = 1;
            else if (hybrid[j] == Hybrid::Trigonal)
                order = 3;
            else if (hybrid[j] == Hybrid::SquarePlanar || hybrid[j] == Hybrid::Octahedral || nb[j].size() >= 6)
                order = 4;
            double C0 = 0.0, C1 = 0.0, C2 = 0.0;
            if (order == 0) {
                const double sin0 = std::sin(theta0);
                C2 = 1.0 / (4.0 * std::max(sin0 * sin0, 1e-8));
                C1 = -4.0 * C2 * cos0;
                C0 = C2 * (2.0 * cos0 * cos0 + 1.0);
            }
            for (size_t p = 0; p < nb[j].size(); p++)
                for (size_t q = p + 1; q < nb[j].size(); q++) {
                    const size_t i = nb[j][p], k = nb[j][q];
                    const double rij = RestLength(Order(i, j), *params[i], centre);
                    const double rjk = RestLength(Order(j, k), centre, *params[k]);
                    const double rik = std::sqrt(rij * rij + rjk * rjk - 2.0 * rij * rjk * cos0);
                    const double K = G2 / (rij * rjk) * params[i]->Z1 * params[k]->Z1 / std::pow(rik, 5) * rij *
                                     rjk * (3.0 * rij * rjk * (1.0 - cos0 * cos0) - rik * rik * cos0);
                    mAngles.push_back({i, j, k, K, order, C0, C1, C2});
                }
        }

        // -- Torsions (equations 16 and 17) about the bonds between sp2 and sp3 main group atoms --
        auto IsSP2 = [&](size_t a) { return IsMainGroup(mElements[a]) && hybrid[a] == Hybrid::Trigonal; };
        auto IsSP3 = [&](size_t a) { return IsMainGroup(mElements[a]) && hybrid[a] == Hybrid::Tetrahedral; };
        for (const Bond &bond: mTopology.bonds) {
            const size_t j = bond.atom1, k = bond.atom2;
            if (!(IsSP2(j) || IsSP3(j)) || !(IsSP2(k) || IsSP3(k)) || nb[j].size() < 2 || nb[k].size() < 2)
                continue;
            const double scale = 1.0 / (double) ((nb[j].size() - 1) * (nb[k].size() - 1));
            const AtomParams &pj = *params[j], &pk = *params[k];
            const bool g16j = IsGroup16(mElements[j]), g16k = IsGroup16(mElements[k]);
            for (const size_t i: nb[j]) {
                if (i == k)
                    continue;
                for (const size_t l: nb[k]) {
                    if (l == j || l == i)
                        continue;
                    double V;
                    int period;
                    double cosTerm;
                    if (IsSP3(j) && IsSP3(k)) {
                        V = std::sqrt(pj.V1 * pk.V1);
                        period = 3;
                        cosTerm = -1.0;
                        //Single bonds between two group 16 atoms prefer a perpendicular torsion (e.g. H2O2)
                        if (bond.order == 1.0 && g16j && g16k) {
                            const double Vj = mElements[j] == 8 ? 2.0 : 6.8, Vk = mElements[k] == 8 ? 2.0 : 6.8;
                            V = std::sqrt(Vj * Vk);
                            period = 2;
                            cosTerm = -1.0;
                        }
                    } else if (IsSP2(j) && IsSP2(k)) {
                        V = SP2Barrier(bond.order, pj, pk);
                        period = 2;
                        cosTerm = 1.0;
                    } else {
                        V = 1.0;
                        period = 6;
                        cosTerm = 1.0;
                        if (bond.order == 1.0) {
                            //An sp3 group 16 atom next to an sp2 atom of another group
                            if ((IsSP3(j) && g16j && !g16k) || (IsSP3(k) && g16k && !g16j)) {
                                V = SP2Barrier(bond.order, pj, pk);
                                period = 2;
                                cosTerm = -1.0;
                            }
                            //The sp2 atom is bonded to another sp2 atom here, e.g. propene
                            else if ((IsSP2(j) && IsSP2(i)) || (IsSP2(k) && IsSP2(l))) {
                                V = 2.0;
                                period = 3;
                                cosTerm = -1.0;
                            }
                        }
                    }
                    if (V != 0.0)
                        mTorsions.push_back({i, j, k, l, V * scale, period, cosTerm});
                }
            }
        }

        // -- Inversions (equations 18 and 19) of sp2 C, N and O and of P, As and Sb with 3 bonds --
        for (size_t j = 0; j < n; j++) {
            if (nb[j].size() != 3)
                continue;
            const int Zj = mElements[j];
            double K, C0, C1, C2;
            if ((Zj == 6 || Zj == 7 || Zj == 8) && hybrid[j] == Hybrid::Trigonal) {
                C0 = 1.0;
                C1 = -1.0;
                C2 = 0.0;
                bool boundToSP2O = false;
                if (Zj == 6)
                    for (const size_t b: nb[j])
                        boundToSP2O |= mElements[b] == 8 && hybrid[b] == Hybrid::Trigonal;
                K = boundToSP2O ? 50.0 : 6.0;
            } else if (Zj == 15 || Zj == 33 || Zj == 51) {
                const double w0 = (Zj == 15 ? 84.4339 : Zj == 33 ? 86.9735 : 87.7047) * std::numbers::pi / 180.0;
                C2 = 1.0;
                C1 = -4.0 * std::cos(w0);
                C0 = -(C1 * std::cos(w0) + C2 * std::cos(2.0 * w0));
                K = 22.0 / (C0 + C1 + C2);
            } else
                continue;
            K /= 3.0;
            const size_t a = nb[j][0], b = nb[j][1], c = nb[j][2];
            mInversions.push_back({a, j, b, c, K, C0, C1, C2});
            mInversions.push_back({a, j, c, b, K, C0, C1, C2});
            mInversions.push_back({b, j, c, a, K, C0, C1, C2});
        }

        // -- van der Waals (equation 20) between atoms more than two bonds apart --
        std::vector<std::vector<bool> > excluded(n, std::vector<bool>(n, false));
        for (size_t a = 0; a < n; a++) {
            excluded[a][a] = true;
            for (const size_t b: nb[a]) {
                excluded[a][b] = true;
                for (const size_t c: nb[b])
                    excluded[a][c] = true;
            }
        }
        for (size_t a = 0; a < n; a++)
            for (size_t b = a + 1; b < n; b++)
                if (!excluded[a][b])
                    mVdW.push_back({
                        a, b, std::sqrt(params[a]->x1 * params[b]->x1), std::sqrt(params[a]->D1 * params[b]->D1)
                    });
    }
    //
    UFF::TermCounts UFF::GetTermCounts() const {
        return {mBonds.size(), mAngles.size(), mTorsions.size(), mInversions.size(), mVdW.size()};
    }
    //
    VectorXd UFF::Coordinates(const Molecule &molecule) {
        VectorXd x(3 * (Index) molecule.GetNoAtoms());
        for (size_t a = 0; a < molecule.GetNoAtoms(); a++)
            x.segment<3>(3 * (Index) a) = molecule.GetAtom(a).GetPos();
        return x;
    }
    //
    Molecule UFF::WithCoordinates(const Molecule &molecule, const VectorXd &x) {
        Molecule result = molecule;
        for (size_t a = 0; a < result.GetNoAtoms(); a++)
            result.GetAtom(a).SetPos(x.segment<3>(3 * (Index) a));
        return result;
    }
    //
    double UFF::Energy(const VectorXd &x, VectorXd *gradient, UFFEnergy *components) const {
        const auto n = (Index) GetNoAtoms();
        if (x.size() != 3 * n)
            throw std::invalid_argument("UFF::Energy needs 3 coordinates per atom");

        //Evaluated in UFF's own units, angstrom and kcal / mol
        std::vector<Vector3d> r(n);
        for (Index a = 0; a < n; a++)
            r[a] = x.segment<3>(3 * a) / ANGSTROM_2_BOHR;
        std::vector<Vector3d> g;
        if (gradient)
            g.assign(n, Vector3d::Zero());
        UFFEnergy e;

        for (const BondTerm &t: mBonds) {
            const Vector3d d = r[t.i] - r[t.j];
            const double length = d.norm();
            const double dr = length - t.r0;
            e.bond += 0.5 * t.k * dr * dr;
            if (gradient && length > 1e-12) {
                const Vector3d f = t.k * dr / length * d;
                g[t.i] += f;
                g[t.j] -= f;
            }
        }

        for (const AngleTerm &t: mAngles) {
            const Vector3d a = r[t.i] - r[t.j], b = r[t.k] - r[t.j];
            const double la = a.norm(), lb = b.norm();
            if (la < 1e-12 || lb < 1e-12)
                continue;
            const double c = a.dot(b) / (la * lb);
            double E, dEdc;
            switch (t.order) {
                case 1:
                    E = t.K * (1.0 + c);
                    dEdc = t.K;
                    break;
                case 3:
                    //cos 3t = 4c^3 - 3c
                    E = t.K / 9.0 * (1.0 - (4.0 * c * c * c - 3.0 * c));
                    dEdc = -t.K / 9.0 * (12.0 * c * c - 3.0);
                    break;
                case 4:
                    //cos 4t = 8c^4 - 8c^2 + 1
                    E = t.K / 16.0 * (1.0 - (8.0 * c * c * c * c - 8.0 * c * c + 1.0));
                    dEdc = -t.K / 16.0 * (32.0 * c * c * c - 16.0 * c);
                    break;
                default:
                    E = t.K * (t.C0 + t.C1 * c + t.C2 * (2.0 * c * c - 1.0));
                    dEdc = t.K * (t.C1 + 4.0 * t.C2 * c);
                    break;
            }
            e.angle += E;
            if (gradient) {
                const Vector3d dca = (b / (la * lb) - c * a / (la * la)) * dEdc;
                const Vector3d dcb = (a / (la * lb) - c * b / (lb * lb)) * dEdc;
                g[t.i] += dca;
                g[t.k] += dcb;
                g[t.j] -= dca + dcb;
            }
        }

        for (const TorsionTerm &t: mTorsions) {
            const Vector3d b1 = r[t.j] - r[t.i], b2 = r[t.k] - r[t.j], b3 = r[t.l] - r[t.k];
            const Vector3d n1 = b1.cross(b2), n2 = b2.cross(b3);
            const double l1 = n1.norm(), l2 = n2.norm();
            //The torsion is undefined when three of the atoms are collinear
            if (l1 < 1e-10 || l2 < 1e-10)
                continue;
            const double c = n1.dot(n2) / (l1 * l2);
            //cos(n phi) and its derivative by cos(phi), from the Chebyshev polynomials
            double Tn, dTn;
            const double c2 = c * c;
            switch (t.n) {
                case 2:
                    Tn = 2.0 * c2 - 1.0;
                    dTn = 4.0 * c;
                    break;
                case 3:
                    Tn = (4.0 * c2 - 3.0) * c;
                    dTn = 12.0 * c2 - 3.0;
                    break;
                default:
                    Tn = ((32.0 * c2 - 48.0) * c2 + 18.0) * c2 - 1.0;
                    dTn = ((192.0 * c2 - 192.0) * c2 + 36.0) * c;
                    break;
            }
            e.torsion += 0.5 * t.V * (1.0 - t.cosTerm * Tn);
            if (gradient) {
                const double dEdc = -0.5 * t.V * t.cosTerm * dTn;
                const Vector3d g1 = (n2 / (l1 * l2) - c * n1 / (l1 * l1)) * dEdc;
                const Vector3d g2 = (n1 / (l1 * l2) - c * n2 / (l2 * l2)) * dEdc;
                const Vector3d db1 = b2.cross(g1);
                const Vector3d db2 = g1.cross(b1) + b3.cross(g2);
                const Vector3d db3 = g2.cross(b2);
                g[t.i] -= db1;
                g[t.j] += db1 - db2;
                g[t.k] += db2 - db3;
                g[t.l] += db3;
            }
        }

        for (const InversionTerm &t: mInversions) {
            const Vector3d a = r[t.i] - r[t.j], b = r[t.k] - r[t.j], d = r[t.l] - r[t.j];
            const Vector3d N = a.cross(b);
            const double lN = N.norm(), ld = d.norm();
            if (lN < 1e-10 || ld < 1e-12)
                continue;
            //s is the sine of the angle w of j-l out of the plane i-j-k, and w its cosine
            const double s = std::clamp(N.dot(d) / (lN * ld), -1.0, 1.0);
            const double w = std::sqrt(std::max(0.0, 1.0 - s * s));
            e.inversion += t.K * (t.C0 + t.C1 * w + t.C2 * (2.0 * w * w - 1.0));
            if (gradient && w > 1e-8) {
                const double dEds = t.K * (t.C1 + 4.0 * t.C2 * w) * (-s / w);
                const Vector3d dsd = (N / (lN * ld) - s * d / (ld * ld)) * dEds;
                const Vector3d gN = (d / (lN * ld) - s * N / (lN * lN)) * dEds;
                const Vector3d dsa = b.cross(gN), dsb = gN.cross(a);
                g[t.i] += dsa;
                g[t.k] += dsb;
                g[t.l] += dsd;
                g[t.j] -= dsa + dsb + dsd;
            }
        }

        for (const VdWTerm &t: mVdW) {
            const Vector3d d = r[t.i] - r[t.j];
            const double r2 = d.squaredNorm();
            if (r2 < 1e-20)
                continue;
            const double q2 = t.x * t.x / r2, q6 = q2 * q2 * q2, q12 = q6 * q6;
            e.vdw += t.D * (q12 - 2.0 * q6);
            if (gradient) {
                //dE/dr / r
                const Vector3d f = 12.0 * t.D * (q6 - q12) / r2 * d;
                g[t.i] += f;
                g[t.j] -= f;
            }
        }

        if (gradient) {
            gradient->resize(3 * n);
            constexpr double SCALE = 1.0 / (KCAL_PER_MOL_PER_HARTREE * ANGSTROM_2_BOHR);
            for (Index a = 0; a < n; a++)
                gradient->segment<3>(3 * a) = g[a] * SCALE;
        }
        e.bond /= KCAL_PER_MOL_PER_HARTREE;
        e.angle /= KCAL_PER_MOL_PER_HARTREE;
        e.torsion /= KCAL_PER_MOL_PER_HARTREE;
        e.inversion /= KCAL_PER_MOL_PER_HARTREE;
        e.vdw /= KCAL_PER_MOL_PER_HARTREE;
        if (components)
            *components = e;
        return e.Total();
    }
    //
    //
}
