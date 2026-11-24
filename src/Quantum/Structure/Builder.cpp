#include "Builder.h"
//
#include <algorithm>
#include <cmath>
//
#include "PeriodicTable.h"

//
//
namespace SCESS::Chem {
    //
    //
    using Eigen::Vector3d;
    //
    //
    namespace {
        constexpr double PI = 3.14159265358979323846;
        //
        Vector3d AnyPerpendicular(const Vector3d &v) {
            const Vector3d trial = std::abs(v.x()) < 0.9 ? Vector3d::UnitX() : Vector3d::UnitY();
            return v.cross(trial).normalized();
        }
        //
        //The valence electrons of a main group atom, or -1 for the d and f blocks
        int OuterElectrons(int Z) {
            const int g = Group(Z);
            if (g <= 2)
                return g;
            if (g >= 13)
                return g - 10;
            return -1;
        }
        //
        //The smallest usual valence of at least v (v itself when there is none)
        int TargetValence(int Z, int formalCharge, int v) {
            for (const int valence: ChargedValences(Z, formalCharge))
                if (valence >= v)
                    return valence;
            return v;
        }
        //
        int RoundValence(double v) {
            //Aromatic bonds count 1.5; two make 3 and three (a ring fusion atom) 4.5, which counts as 4
            return (int) std::floor(v + 1e-6);
        }
        //
        //The ideal arrangement of n domains with no bonds yet, the first along x
        std::vector<Vector3d> Polyhedron(int n) {
            const double c = -1.0 / 3.0, s = std::sqrt(8.0 / 9.0);
            switch (n) {
                case 1: return {Vector3d::UnitX()};
                case 2: return {Vector3d::UnitX(), -Vector3d::UnitX()};
                case 3: return {Vector3d::UnitX(), {-0.5, std::sqrt(0.75), 0.0}, {-0.5, -std::sqrt(0.75), 0.0}};
                case 4: return {
                        Vector3d::UnitX(), {c, s, 0.0}, {c, s * std::cos(2 * PI / 3), s * std::sin(2 * PI / 3)},
                        {c, s * std::cos(4 * PI / 3), s * std::sin(4 * PI / 3)}
                    };
                case 5: return {
                        Vector3d::UnitX(), {-0.5, std::sqrt(0.75), 0.0}, {-0.5, -std::sqrt(0.75), 0.0},
                        Vector3d::UnitZ(), -Vector3d::UnitZ()
                    };
                case 6: return {
                        Vector3d::UnitX(), -Vector3d::UnitX(), Vector3d::UnitY(), -Vector3d::UnitY(),
                        Vector3d::UnitZ(), -Vector3d::UnitZ()
                    };
                default: return {};
            }
        }
        //
        //Directions as far as possible from the used ones and each other, from points spread over the sphere
        std::vector<Vector3d> Greedy(std::vector<Vector3d> used, size_t count) {
            constexpr int POINTS = 600;
            std::vector<Vector3d> sphere;
            sphere.reserve(POINTS);
            const double golden = PI * (3.0 - std::sqrt(5.0));
            for (int i = 0; i < POINTS; i++) {
                const double y = 1.0 - 2.0 * (i + 0.5) / POINTS, r = std::sqrt(1.0 - y * y);
                sphere.emplace_back(r * std::cos(golden * i), y, r * std::sin(golden * i));
            }
            std::vector<Vector3d> chosen;
            for (size_t k = 0; k < count; k++) {
                Vector3d best = sphere.front();
                double bestScore = -1e9;
                for (const Vector3d &p: sphere) {
                    double nearest = 1e9;
                    for (const Vector3d &u: used)
                        nearest = std::min(nearest, std::acos(std::clamp(p.dot(u), -1.0, 1.0)));
                    if (used.empty())
                        nearest = 0.0;
                    if (nearest > bestScore) {
                        bestScore = nearest;
                        best = p;
                    }
                }
                chosen.push_back(best);
                used.push_back(best);
            }
            return chosen;
        }
    }
    //
    //
    double IdealBondLength(int Za, int Zb, BondOrder order) {
        double factor = 1.0;
        switch (order) {
            case BondOrder::Single: factor = 1.0; break;
            case BondOrder::Aromatic: factor = 0.91; break;
            case BondOrder::Double: factor = 0.87; break;
            case BondOrder::Triple: factor = 0.78; break;
        }
        return (CovalentRadius(Za) + CovalentRadius(Zb)) * factor * ANGSTROM_2_BOHR;
    }
    //
    int StericNumber(const Structure &structure, size_t atom, size_t count, double newValence) {
        const StructAtom &a = structure.Atom(atom);
        if (newValence < 0.0)
            newValence = (double) count;
        const int k = (int) structure.Neighbours(atom).size();
        const int used = RoundValence(structure.Valence(atom) + newValence);
        const int target = TargetValence(a.Z, a.formalCharge, used);
        const int remaining = a.Z == 1 ? 0 : std::max(0, target - used);
        const int outer = OuterElectrons(a.Z);
        const int lonePairs = outer < 0 ? 0 : std::max(0, (outer - a.formalCharge - target) / 2);
        return k + (int) count + remaining + lonePairs;
    }
    //
    std::vector<Vector3d> IdealDirections(const Structure &structure, size_t atom, size_t count, double newValence) {
        if (count == 0)
            return {};
        const Vector3d centre = structure.Atom(atom).position;
        const std::vector<size_t> neighbours = structure.Neighbours(atom);
        std::vector<Vector3d> u;
        for (const size_t b: neighbours) {
            const Vector3d d = structure.Atom(b).position - centre;
            if (d.norm() > 1e-6)
                u.emplace_back(d.normalized());
        }
        const size_t k = u.size();
        const int D = std::max(StericNumber(structure, atom, count, newValence), (int) (k + count));

        //A direction perpendicular to the one bond, anti to a bond of the neighbour, so chains zigzag and stagger
        auto Reference = [&]() -> Vector3d {
            const size_t b = neighbours.front();
            for (const size_t c: structure.Neighbours(b)) {
                if (c == atom)
                    continue;
                Vector3d r = structure.Atom(c).position - structure.Atom(b).position;
                r -= r.dot(u[0]) * u[0];
                if (r.norm() > 1e-4)
                    return -r.normalized();
            }
            return AnyPerpendicular(u[0]);
        };

        std::vector<Vector3d> directions;
        if (k == 0) {
            directions = Polyhedron(D);
        } else if (k == 1) {
            const Vector3d p = Reference(), q = u[0].cross(p).normalized();
            switch (D) {
                case 2:
                    directions = {-u[0]};
                    break;
                case 3:
                    directions = {
                        -0.5 * u[0] + std::sqrt(0.75) * p,
                        -0.5 * u[0] - std::sqrt(0.75) * p
                    };
                    break;
                case 4: {
                    const double c = -1.0 / 3.0, s = std::sqrt(8.0 / 9.0);
                    for (int i = 0; i < 3; i++) {
                        const double phi = 2.0 * PI * i / 3.0;
                        directions.emplace_back(c * u[0] + s * (std::cos(phi) * p + std::sin(phi) * q));
                    }
                    break;
                }
                case 5:
                    directions = {
                        -u[0], p, -0.5 * p + std::sqrt(0.75) * q, -0.5 * p - std::sqrt(0.75) * q
                    };
                    break;
                case 6:
                    directions = {-u[0], p, -p, q, -q};
                    break;
                default:
                    break;
            }
        } else if (k == 2) {
            const Vector3d sum = u[0] + u[1], normal = u[0].cross(u[1]);
            if (sum.norm() > 1e-3 && normal.norm() > 1e-3) {
                const Vector3d m = -sum.normalized(), n = normal.normalized();
                if (D == 3)
                    directions = {m};
                else if (D == 4) {
                    const double half = 0.5 * std::acos(-1.0 / 3.0);
                    directions = {std::cos(half) * m + std::sin(half) * n, std::cos(half) * m - std::sin(half) * n};
                }
            }
        } else if (k == 3 && D == 4) {
            const Vector3d sum = u[0] + u[1] + u[2];
            if (sum.norm() > 0.1)
                directions = {-sum.normalized()};
            else {
                const Vector3d n = (u[1] - u[0]).cross(u[2] - u[0]);
                if (n.norm() > 1e-6)
                    directions = {n.normalized(), -n.normalized()};
            }
        }
        if (directions.size() < count) {
            std::vector<Vector3d> used = u;
            used.insert(used.end(), directions.begin(), directions.end());
            const std::vector<Vector3d> more = Greedy(used, count - directions.size());
            directions.insert(directions.end(), more.begin(), more.end());
        }
        directions.resize(count);
        for (Vector3d &d: directions)
            d.normalize();
        return directions;
    }
    //
    int ImplicitHydrogenCount(const Structure &structure, size_t atom) {
        const StructAtom &a = structure.Atom(atom);
        if (a.Z == 1)
            return 0;
        const int v = RoundValence(structure.Valence(atom));
        const std::span<const int> valences = ChargedValences(a.Z, a.formalCharge);
        if (valences.empty())
            return 0;
        //An aromatic atom takes only its lowest valence, as in SMILES: c has one hydrogen, but n, o and s none
        bool aromatic = false;
        for (const StructBond &bond: structure.Bonds())
            aromatic |= (bond.a == atom || bond.b == atom) && bond.order == BondOrder::Aromatic;
        if (aromatic)
            return std::max(0, valences.front() - v);
        for (const int valence: valences)
            if (valence >= v)
                return valence - v;
        return 0;
    }
    //
    std::vector<size_t> AddHydrogens(Structure &structure, const std::vector<size_t> &atoms) {
        std::vector<size_t> targets = atoms;
        if (targets.empty())
            for (size_t a = 0; a < structure.NoAtoms(); a++)
                targets.push_back(a);
        std::vector<size_t> added;
        for (const size_t atom: targets) {
            if (atom >= structure.NoAtoms())
                continue;
            const int n = ImplicitHydrogenCount(structure, atom);
            if (n <= 0)
                continue;
            const double length = IdealBondLength(structure.Atom(atom).Z, 1);
            const Vector3d centre = structure.Atom(atom).position;
            for (const Vector3d &d: IdealDirections(structure, atom, (size_t) n)) {
                const size_t h = structure.AddAtom(1, centre + length * d);
                structure.SetBond(atom, h);
                added.push_back(h);
            }
        }
        return added;
    }
    //
    std::vector<size_t> RemoveHydrogens(Structure &structure, const std::vector<size_t> &atoms) {
        std::vector<bool> chosen(structure.NoAtoms(), atoms.empty());
        for (const size_t a: atoms)
            if (a < chosen.size())
                chosen[a] = true;
        std::vector<size_t> remove;
        for (size_t h = 0; h < structure.NoAtoms(); h++) {
            if (structure.Atom(h).Z != 1 || structure.Atom(h).formalCharge != 0)
                continue;
            const std::vector<size_t> nb = structure.Neighbours(h);
            //Not H2, and not a hydrogen that is itself one of the atoms
            if (nb.size() == 1 && structure.Atom(nb[0]).Z != 1 && chosen[nb[0]] && (atoms.empty() || !chosen[h]))
                remove.push_back(h);
        }
        return structure.RemoveAtoms(remove);
    }
    //
    std::vector<size_t> AdjustHydrogens(Structure &structure, const std::vector<size_t> &atoms) {
        if (atoms.empty())
            return {};
        std::vector<size_t> map = RemoveHydrogens(structure, atoms);
        std::vector<size_t> kept;
        for (const size_t a: atoms)
            if (a < map.size() && map[a] != SIZE_MAX)
                kept.push_back(map[a]);
        AddHydrogens(structure, kept);
        return map;
    }
    //
    std::optional<size_t> TerminalHydrogen(const Structure &structure, size_t atom) {
        for (const size_t b: structure.Neighbours(atom))
            if (structure.Atom(b).Z == 1 && structure.Neighbours(b).size() == 1)
                return b;
        return std::nullopt;
    }
    //
    size_t AddBondedAtom(Structure &structure, size_t atom, int Z, BondOrder order, bool replaceHydrogen) {
        const Vector3d centre = structure.Atom(atom).position;
        const double length = IdealBondLength(structure.Atom(atom).Z, Z, order);
        if (replaceHydrogen && structure.Atom(atom).Z != 1)
            if (const std::optional<size_t> h = TerminalHydrogen(structure, atom)) {
                const Vector3d d = (structure.Atom(*h).position - centre).normalized();
                structure.SetElement(*h, Z);
                structure.SetPosition(*h, centre + length * d);
                structure.SetBond(atom, *h, order);
                return *h;
            }
        const Vector3d d = IdealDirections(structure, atom, 1, Multiplicity(order)).front();
        const size_t added = structure.AddAtom(Z, centre + length * d);
        structure.SetBond(atom, added, order);
        return added;
    }
    //
    //
}
