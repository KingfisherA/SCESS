#include "Structure.h"
//
#include <algorithm>
#include <cmath>
#include <map>
#include <functional>
#include <queue>
#include <span>
#include <stdexcept>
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
    double Multiplicity(BondOrder order) {
        switch (order) {
            case BondOrder::Single: return 1.0;
            case BondOrder::Double: return 2.0;
            case BondOrder::Triple: return 3.0;
            case BondOrder::Aromatic: return 1.5;
        }
        return 1.0;
    }
    //
    BondOrder OrderFromMultiplicity(double multiplicity) {
        if (std::abs(multiplicity - 1.5) < 0.25)
            return BondOrder::Aromatic;
        if (multiplicity >= 2.5)
            return BondOrder::Triple;
        if (multiplicity >= 1.75)
            return BondOrder::Double;
        return BondOrder::Single;
    }
    //
    //
    size_t Structure::AddAtom(const StructAtom &atom) {
        ZToSymbol(atom.Z);
        mAtoms.push_back(atom);
        mNetCharge += atom.formalCharge;
        return mAtoms.size() - 1;
    }
    //
    size_t Structure::AddAtom(int Z, const Vector3d &position, int formalCharge) {
        return AddAtom(StructAtom{Z, position, formalCharge});
    }
    //
    std::vector<size_t> Structure::RemoveAtoms(const std::vector<size_t> &atoms) {
        std::vector<bool> removed(mAtoms.size(), false);
        for (const size_t a: atoms)
            if (a < mAtoms.size())
                removed[a] = true;
        std::vector<size_t> map(mAtoms.size(), SIZE_MAX);
        std::vector<StructAtom> kept;
        for (size_t a = 0; a < mAtoms.size(); a++) {
            if (removed[a]) {
                mNetCharge -= mAtoms[a].formalCharge;
                continue;
            }
            map[a] = kept.size();
            kept.push_back(mAtoms[a]);
        }
        std::vector<StructBond> bonds;
        for (const StructBond &bond: mBonds)
            if (!removed[bond.a] && !removed[bond.b])
                bonds.push_back({map[bond.a], map[bond.b], bond.order});
        mAtoms = std::move(kept);
        mBonds = std::move(bonds);
        return map;
    }
    //
    void Structure::SetElement(size_t atom, int Z) {
        ZToSymbol(Z);
        mAtoms.at(atom).Z = Z;
    }
    //
    void Structure::SetPosition(size_t atom, const Vector3d &position) {
        mAtoms.at(atom).position = position;
    }
    //
    void Structure::SetFormalCharge(size_t atom, int charge) {
        StructAtom &a = mAtoms.at(atom);
        mNetCharge += charge - a.formalCharge;
        a.formalCharge = charge;
    }
    //
    int Structure::FormalChargeSum() const {
        int sum = 0;
        for (const StructAtom &a: mAtoms)
            sum += a.formalCharge;
        return sum;
    }
    //
    //
    std::optional<size_t> Structure::FindBond(size_t a, size_t b) const {
        for (size_t i = 0; i < mBonds.size(); i++)
            if (mBonds[i].Joins(a, b))
                return i;
        return std::nullopt;
    }
    //
    void Structure::SetBond(size_t a, size_t b, BondOrder order) {
        if (a == b)
            throw std::invalid_argument("An atom cannot be bonded to itself");
        if (a >= mAtoms.size() || b >= mAtoms.size())
            throw std::out_of_range("A bond to an atom that is not in the structure");
        if (const std::optional<size_t> i = FindBond(a, b))
            mBonds[*i].order = order;
        else
            mBonds.push_back({std::min(a, b), std::max(a, b), order});
    }
    //
    bool Structure::RemoveBond(size_t a, size_t b) {
        const std::optional<size_t> i = FindBond(a, b);
        if (!i)
            return false;
        mBonds.erase(mBonds.begin() + (std::ptrdiff_t) *i);
        return true;
    }
    //
    std::vector<size_t> Structure::Neighbours(size_t atom) const {
        std::vector<size_t> list;
        for (const StructBond &bond: mBonds)
            if (bond.a == atom || bond.b == atom)
                list.push_back(bond.Other(atom));
        return list;
    }
    //
    double Structure::Valence(size_t atom) const {
        double valence = 0.0;
        for (const StructBond &bond: mBonds)
            if (bond.a == atom || bond.b == atom)
                valence += Chem::Multiplicity(bond.order);
        return valence;
    }
    //
    void Structure::PerceiveBonds() {
        mBonds.clear();
        if (mAtoms.empty())
            return;
        if (HasForceField()) {
            //UFF's perception, with Kekule bond orders and aromatic rings
            const ForceField::Topology topology = ForceField::PerceiveTopology(ToMolecule());
            for (const ForceField::Bond &bond: topology.bonds)
                mBonds.push_back({bond.atom1, bond.atom2, OrderFromMultiplicity(bond.order)});
            return;
        }
        //Elements UFF has no types for: single bonds between atoms closer than their covalent radii plus 0.4
        //angstrom, closest first with one bond to each hydrogen
        struct Candidate {
            size_t a, b;
            double relative;
        };
        std::vector<Candidate> candidates;
        for (size_t a = 0; a < mAtoms.size(); a++)
            for (size_t b = a + 1; b < mAtoms.size(); b++) {
                const double sum = CovalentRadius(mAtoms[a].Z) + CovalentRadius(mAtoms[b].Z);
                const double d = (mAtoms[a].position - mAtoms[b].position).norm() / ANGSTROM_2_BOHR;
                if (d < sum + 0.4)
                    candidates.push_back({a, b, d / sum});
            }
        std::ranges::sort(candidates, {}, &Candidate::relative);
        std::vector<size_t> count(mAtoms.size(), 0);
        for (const Candidate &c: candidates) {
            if ((mAtoms[c.a].Z == 1 && count[c.a] > 0) || (mAtoms[c.b].Z == 1 && count[c.b] > 0))
                continue;
            count[c.a]++;
            count[c.b]++;
            mBonds.push_back({c.a, c.b, BondOrder::Single});
        }
    }
    //
    void Structure::PerceiveBondOrders() {
        if (!HasForceField() || mBonds.empty()) {
            for (StructBond &bond: mBonds)
                bond.order = BondOrder::Single;
            return;
        }
        const Molecule molecule = ToMolecule();
        std::vector<ForceField::Bond> bonds = ForceFieldBonds();
        ForceField::AssignBondOrders(molecule, bonds);
        const ForceField::Topology topology = ForceField::BuildTopology(molecule, std::move(bonds));
        mBonds.clear();
        for (const ForceField::Bond &bond: topology.bonds)
            mBonds.push_back({bond.atom1, bond.atom2, OrderFromMultiplicity(bond.order)});
    }
    //
    bool Structure::HasAromaticBonds() const {
        return std::ranges::any_of(mBonds, [](const StructBond &b) { return b.order == BondOrder::Aromatic; });
    }
    //
    bool Structure::Kekulize() {
        if (!HasAromaticBonds())
            return true;
        const size_t n = mAtoms.size();
        //The aromatic bonds of each atom, and which atoms need a double bond among them: those whose valence with
        //the aromatic bonds as single bonds is one short of their lowest usual valence
        std::vector<std::vector<size_t> > aromaticBonds(n);
        std::vector<int> base(n, 0);
        for (size_t i = 0; i < mBonds.size(); i++) {
            const StructBond &bond = mBonds[i];
            const int order = bond.order == BondOrder::Aromatic ? 1 : (int) Chem::Multiplicity(bond.order);
            base[bond.a] += order;
            base[bond.b] += order;
            if (bond.order == BondOrder::Aromatic) {
                aromaticBonds[bond.a].push_back(i);
                aromaticBonds[bond.b].push_back(i);
            }
        }
        std::vector<bool> needs(n, false);
        for (size_t a = 0; a < n; a++) {
            if (aromaticBonds[a].empty())
                continue;
            const std::span<const int> valences = ChargedValences(mAtoms[a].Z, mAtoms[a].formalCharge);
            needs[a] = !valences.empty() && valences.front() - base[a] >= 1;
        }
        //A perfect matching of the needy atoms through aromatic bonds, by augmenting paths
        std::vector<size_t> partner(n, SIZE_MAX), partnerBond(n, SIZE_MAX);
        std::vector<bool> visited;
        std::function<bool(size_t)> Augment = [&](size_t a) -> bool {
            for (const size_t i: aromaticBonds[a]) {
                const size_t b = mBonds[i].Other(a);
                if (!needs[b] || visited[b])
                    continue;
                visited[b] = true;
                if (partner[b] == SIZE_MAX || Augment(partner[b])) {
                    partner[a] = b;
                    partner[b] = a;
                    partnerBond[a] = partnerBond[b] = i;
                    return true;
                }
            }
            return false;
        };
        for (size_t a = 0; a < n; a++) {
            if (!needs[a] || partner[a] != SIZE_MAX)
                continue;
            visited.assign(n, false);
            visited[a] = true;
            if (!Augment(a))
                return false;
        }
        for (StructBond &bond: mBonds)
            if (bond.order == BondOrder::Aromatic)
                bond.order = BondOrder::Single;
        for (size_t a = 0; a < n; a++)
            if (partnerBond[a] != SIZE_MAX)
                mBonds[partnerBond[a]].order = BondOrder::Double;
        return true;
    }
    //
    //
    double Structure::Distance(size_t a, size_t b) const {
        return (Atom(a).position - Atom(b).position).norm();
    }
    //
    double Structure::Angle(size_t a, size_t b, size_t c) const {
        const Vector3d u = Atom(a).position - Atom(b).position, v = Atom(c).position - Atom(b).position;
        return std::atan2(u.cross(v).norm(), u.dot(v));
    }
    //
    double Structure::Dihedral(size_t a, size_t b, size_t c, size_t d) const {
        const Vector3d b1 = Atom(b).position - Atom(a).position;
        const Vector3d b2 = Atom(c).position - Atom(b).position;
        const Vector3d b3 = Atom(d).position - Atom(c).position;
        const Vector3d n1 = b1.cross(b2), n2 = b2.cross(b3);
        return std::atan2(b2.norm() * b1.dot(n2), n1.dot(n2));
    }
    //
    std::vector<size_t> Structure::Side(size_t exclude, size_t from) const {
        const size_t n = mAtoms.size();
        std::vector<std::vector<size_t> > nb(n);
        for (const StructBond &bond: mBonds) {
            nb[bond.a].push_back(bond.b);
            nb[bond.b].push_back(bond.a);
        }
        std::vector<bool> seen(n, false);
        std::vector<size_t> side;
        std::queue<size_t> queue;
        seen[from] = true;
        queue.push(from);
        while (!queue.empty()) {
            const size_t atom = queue.front();
            queue.pop();
            side.push_back(atom);
            for (const size_t next: nb[atom]) {
                if (atom == from && next == exclude)
                    continue;
                if (next == exclude)
                    return {from};
                if (!seen[next]) {
                    seen[next] = true;
                    queue.push(next);
                }
            }
        }
        return side;
    }
    //
    void Structure::SetDistance(size_t a, size_t b, double distance) {
        const Vector3d bond = Atom(b).position - Atom(a).position;
        const double current = bond.norm();
        const Vector3d direction = current > 1e-8 ? Vector3d(bond / current) : Vector3d::UnitX();
        Translate(Side(a, b), direction * (distance - current));
    }
    //
    namespace {
        Vector3d AnyPerpendicular(const Vector3d &v) {
            const Vector3d trial = std::abs(v.x()) < 0.9 ? Vector3d::UnitX() : Vector3d::UnitY();
            return v.cross(trial).normalized();
        }
    }
    //
    void Structure::SetAngle(size_t a, size_t b, size_t c, double angle) {
        const Vector3d u = Atom(a).position - Atom(b).position, v = Atom(c).position - Atom(b).position;
        Vector3d axis = u.cross(v);
        if (axis.norm() < 1e-8 * std::max(1.0, u.norm() * v.norm()))
            axis = AnyPerpendicular(u.norm() > 1e-8 ? u : v);
        Rotate(Side(b, c), Atom(b).position, axis.normalized(), angle - Angle(a, b, c));
    }
    //
    void Structure::SetDihedral(size_t a, size_t b, size_t c, size_t d, double angle) {
        const Vector3d axis = Atom(c).position - Atom(b).position;
        if (axis.norm() < 1e-8)
            return;
        std::vector<size_t> side = Side(b, c);
        if (side.size() == 1)
            side = {d};
        Rotate(side, Atom(c).position, axis.normalized(), angle - Dihedral(a, b, c, d));
    }
    //
    void Structure::Translate(const std::vector<size_t> &atoms, const Vector3d &displacement) {
        for (const size_t a: atoms)
            mAtoms.at(a).position += displacement;
    }
    //
    void Structure::Rotate(const std::vector<size_t> &atoms, const Vector3d &point, const Vector3d &axis,
                           double angle) {
        if (axis.norm() < 1e-12)
            return;
        const Eigen::Matrix3d R = Eigen::AngleAxisd(angle, axis.normalized()).toRotationMatrix();
        for (const size_t a: atoms) {
            Vector3d &p = mAtoms.at(a).position;
            p = point + R * (p - point);
        }
    }
    //
    Vector3d Structure::Centroid(const std::vector<size_t> &atoms) const {
        Vector3d sum = Vector3d::Zero();
        for (const size_t a: atoms)
            sum += Atom(a).position;
        return atoms.empty() ? sum : Vector3d(sum / (double) atoms.size());
    }
    //
    //
    Molecule Structure::ToMolecule() const {
        std::vector<SCESS::Atom> atoms;
        atoms.reserve(mAtoms.size());
        for (const StructAtom &a: mAtoms)
            atoms.emplace_back(ZToSymbol(a.Z), a.Z, a.position);
        Molecule molecule(std::move(atoms));
        molecule.SetNetCharge(mNetCharge);
        molecule.SetMultiplicity(mMultiplicity);
        return molecule;
    }
    //
    Structure Structure::FromMolecule(const Molecule &molecule) {
        Structure structure;
        for (const SCESS::Atom &atom: molecule.GetAtoms())
            structure.mAtoms.push_back({atom.GetCharge(), atom.GetPos(), 0});
        structure.mNetCharge = molecule.GetNetCharge();
        structure.mMultiplicity = molecule.HasMultiplicity() ? molecule.GetMultiplicity() : 0;
        structure.PerceiveBonds();
        return structure;
    }
    //
    std::vector<ForceField::Bond> Structure::ForceFieldBonds() const {
        std::vector<ForceField::Bond> bonds;
        bonds.reserve(mBonds.size());
        for (const StructBond &bond: mBonds)
            bonds.push_back({std::min(bond.a, bond.b), std::max(bond.a, bond.b), Chem::Multiplicity(bond.order)});
        return bonds;
    }
    //
    ForceField::Topology Structure::ToTopology() const {
        return ForceField::BuildTopology(ToMolecule(), ForceFieldBonds());
    }
    //
    bool Structure::HasForceField() const {
        return std::ranges::all_of(mAtoms, [](const StructAtom &a) { return a.Z >= 1 && a.Z <= 54; });
    }
    //
    std::string Structure::Formula() const {
        std::map<std::string, int> counts;
        for (const StructAtom &a: mAtoms)
            counts[ZToSymbol(a.Z)]++;
        std::string formula;
        auto Append = [&](const std::string &symbol) {
            const auto it = counts.find(symbol);
            if (it == counts.end())
                return;
            formula += symbol;
            if (it->second > 1)
                formula += std::to_string(it->second);
            counts.erase(it);
        };
        if (counts.contains("C")) {
            Append("C");
            Append("H");
        }
        while (!counts.empty())
            Append(counts.begin()->first);
        return formula;
    }
    //
    void Structure::SetPositions(const Molecule &molecule) {
        if (molecule.GetNoAtoms() != mAtoms.size())
            throw std::invalid_argument("The molecule has " + std::to_string(molecule.GetNoAtoms()) +
                                        " atoms, not the structure's " + std::to_string(mAtoms.size()));
        for (size_t a = 0; a < mAtoms.size(); a++)
            mAtoms[a].position = molecule.GetAtom(a).GetPos();
    }
    //
    //
}
