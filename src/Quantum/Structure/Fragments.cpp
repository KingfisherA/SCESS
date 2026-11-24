#include "Fragments.h"
//
#include <algorithm>
#include <cctype>
#include <cmath>
#include <stdexcept>
//
#include "Builder.h"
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
        //The fragment with `anchor` as the attachment and its first terminal hydrogen as the leaving atom
        Fragment Make(std::string name, Structure structure, size_t anchor) {
            const std::optional<size_t> h = TerminalHydrogen(structure, anchor);
            if (!h)
                throw std::logic_error("The fragment " + name + " has no hydrogen at its anchor");
            structure.SetTitle(name);
            return {std::move(name), std::move(structure), anchor, *h};
        }
        //
        //A chain grown from one atom: each (element, order) bonds to the atom before it
        Structure Chain(int first, std::initializer_list<std::pair<int, BondOrder> > rest, bool hydrogens = true) {
            Structure s;
            size_t last = s.AddAtom(first, Vector3d::Zero());
            for (const auto &[Z, order]: rest)
                last = AddBondedAtom(s, last, Z, order, false);
            if (hydrogens)
                AddHydrogens(s);
            return s;
        }
        //
        //A regular ring of the elements with these bonds (bond i joins atoms i and i + 1), puckered by +-pucker
        //bohr out of the plane, with hydrogens
        Structure Ring(const std::vector<int> &elements, const std::vector<BondOrder> &orders, double bondLength,
                       double pucker = 0.0) {
            Structure s;
            const size_t n = elements.size();
            //The radius giving the bond length with the pucker
            const double side = std::sqrt(std::max(0.0, bondLength * bondLength - 4.0 * pucker * pucker));
            const double radius = side / (2.0 * std::sin(PI / (double) n));
            for (size_t i = 0; i < n; i++) {
                const double t = 2.0 * PI * (double) i / (double) n;
                s.AddAtom(elements[i], {radius * std::cos(t), radius * std::sin(t), i % 2 ? -pucker : pucker});
            }
            for (size_t i = 0; i < n; i++)
                s.SetBond(i, (i + 1) % n, orders[i % orders.size()]);
            AddHydrogens(s);
            return s;
        }
        //
        std::vector<Fragment> Build() {
            using enum BondOrder;
            const double cc = 1.53 * ANGSTROM_2_BOHR, aromatic = 1.39 * ANGSTROM_2_BOHR;
            std::vector<Fragment> f;
            f.push_back(Make("Methyl", Chain(6, {}), 0));
            f.push_back(Make("Ethyl", Chain(6, {{6, Single}}), 0));
            f.push_back(Make("Vinyl", Chain(6, {{6, Double}}), 0));
            f.push_back(Make("Ethynyl", Chain(6, {{6, Triple}}), 0));
            f.push_back(Make("Phenyl", Ring({6, 6, 6, 6, 6, 6}, {Aromatic}, aromatic), 0));
            f.push_back(Make("4-Pyridyl", Ring({6, 6, 6, 7, 6, 6}, {Aromatic}, aromatic), 0));
            f.push_back(Make("Cyclohexyl", Ring({6, 6, 6, 6, 6, 6}, {Single}, cc, 0.25 * ANGSTROM_2_BOHR), 0));
            f.push_back(Make("Cyclopentyl", Ring({6, 6, 6, 6, 6}, {Single}, cc), 0));
            f.push_back(Make("Cyclopropyl", Ring({6, 6, 6}, {Single}, 1.51 * ANGSTROM_2_BOHR), 0));
            f.push_back(Make("Hydroxyl", Chain(8, {}), 0));
            f.push_back(Make("Amino", Chain(7, {}), 0));
            f.push_back(Make("Thiol", Chain(16, {}), 0));
            f.push_back(Make("Methoxy", Chain(8, {{6, Single}}), 0));
            {
                //Formyl: H-C(=O)-, anchored at the carbon
                Structure s = Chain(6, {{8, Double}});
                f.push_back(Make("Formyl", std::move(s), 0));
            }
            {
                Structure s;
                const size_t c = s.AddAtom(6, Vector3d::Zero());
                AddBondedAtom(s, c, 8, Double, false);
                AddBondedAtom(s, c, 8, Single, false);
                AddHydrogens(s);
                f.push_back(Make("Carboxyl", std::move(s), c));
            }
            {
                Structure s;
                const size_t c = s.AddAtom(6, Vector3d::Zero());
                AddBondedAtom(s, c, 8, Double, false);
                AddBondedAtom(s, c, 7, Single, false);
                AddHydrogens(s);
                f.push_back(Make("Amide", std::move(s), c));
            }
            {
                Structure s;
                const size_t c = s.AddAtom(6, Vector3d::Zero());
                AddBondedAtom(s, c, 8, Double, false);
                AddBondedAtom(s, c, 6, Single, false);
                AddHydrogens(s);
                f.push_back(Make("Acetyl", std::move(s), c));
            }
            {
                //Nitro: N+(=O)O-
                Structure s;
                const size_t n = s.AddAtom(7, Vector3d::Zero(), 1);
                AddBondedAtom(s, n, 8, Double, false);
                const size_t o = AddBondedAtom(s, n, 8, Single, false);
                s.SetFormalCharge(o, -1);
                AddHydrogens(s);
                f.push_back(Make("Nitro", std::move(s), n));
            }
            f.push_back(Make("Nitrile", Chain(6, {{7, Triple}}), 0));
            {
                Structure s = Chain(6, {}, false);
                for (int i = 0; i < 3; i++)
                    AddBondedAtom(s, 0, 9, Single, false);
                AddHydrogens(s);
                f.push_back(Make("Trifluoromethyl", std::move(s), 0));
            }
            for (const int Z: {9, 17, 35, 53}) {
                Structure s = Chain(Z, {});
                //Anchored at the halogen: its hydrogen is the bond to the parent
                f.push_back(Make(ZToSymbol(Z) == "F" ? "Fluoro" : ZToSymbol(Z) == "Cl" ? "Chloro" :
                                 ZToSymbol(Z) == "Br" ? "Bromo" : "Iodo", std::move(s), 0));
            }
            return f;
        }
        //
        bool EqualsIgnoreCase(std::string_view a, std::string_view b) {
            return a.size() == b.size() && std::equal(a.begin(), a.end(), b.begin(), [](char x, char y) {
                return std::tolower((unsigned char) x) == std::tolower((unsigned char) y);
            });
        }
        //
        //The rotation taking unit vector a to unit vector b
        Eigen::Matrix3d RotationBetween(const Vector3d &a, const Vector3d &b) {
            return Eigen::Quaterniond::FromTwoVectors(a, b).toRotationMatrix();
        }
    }
    //
    //
    std::span<const Fragment> FragmentLibrary() {
        static const std::vector<Fragment> LIBRARY = Build();
        return LIBRARY;
    }
    //
    const Fragment *FindFragment(std::string_view name) {
        for (const Fragment &f: FragmentLibrary())
            if (EqualsIgnoreCase(f.name, name))
                return &f;
        return nullptr;
    }
    //
    std::vector<size_t> AttachFragment(Structure &structure, size_t atom, const Fragment &fragment) {
        const Structure &frag = fragment.structure;
        const Vector3d centre = structure.Atom(atom).position;
        const int anchorZ = frag.Atom(fragment.anchor).Z;
        const double length = IdealBondLength(structure.Atom(atom).Z, anchorZ);

        //Where the anchor goes: in place of a terminal hydrogen, or in the best free direction
        std::optional<size_t> anchorIndex;
        Vector3d direction;
        if (const std::optional<size_t> h = TerminalHydrogen(structure, atom)) {
            direction = (structure.Atom(*h).position - centre).normalized();
            anchorIndex = *h;
        } else
            direction = IdealDirections(structure, atom, 1).front();
        const Vector3d anchorPosition = centre + length * direction;

        //The fragment's bond to its leaving hydrogen points back at the atom
        const Vector3d A = frag.Atom(fragment.anchor).position;
        const Vector3d stub = (frag.Atom(fragment.leaving).position - A).normalized();
        const Eigen::Matrix3d align = RotationBetween(stub, -direction);

        //The turn about the bond that keeps the fragment furthest from the other atoms
        std::vector<size_t> others;
        for (size_t a = 0; a < structure.NoAtoms(); a++)
            if (a != atom && (!anchorIndex || a != *anchorIndex))
                others.push_back(a);
        Eigen::Matrix3d best = align;
        double bestScore = -1e18;
        constexpr int TURNS = 24;
        for (int t = 0; t < TURNS; t++) {
            const Eigen::Matrix3d R = Eigen::AngleAxisd(2.0 * PI * t / TURNS, direction).toRotationMatrix() * align;
            double score = 0.0;
            for (size_t f = 0; f < frag.NoAtoms(); f++) {
                if (f == fragment.leaving || f == fragment.anchor)
                    continue;
                const Vector3d p = anchorPosition + R * (frag.Atom(f).position - A);
                for (const size_t o: others) {
                    const double d2 = (p - structure.Atom(o).position).squaredNorm();
                    score -= 1.0 / std::max(d2 * d2 * d2, 1e-6);
                }
            }
            if (score > bestScore) {
                bestScore = score;
                best = R;
            }
        }

        //Fragment atom -> structure atom
        std::vector<size_t> map(frag.NoAtoms(), SIZE_MAX);
        std::vector<size_t> added;
        for (size_t f = 0; f < frag.NoAtoms(); f++) {
            if (f == fragment.leaving)
                continue;
            const StructAtom &fa = frag.Atom(f);
            const Vector3d p = anchorPosition + best * (fa.position - A);
            if (f == fragment.anchor && anchorIndex) {
                structure.SetElement(*anchorIndex, fa.Z);
                structure.SetPosition(*anchorIndex, p);
                structure.SetFormalCharge(*anchorIndex, fa.formalCharge);
                map[f] = *anchorIndex;
            } else
                map[f] = structure.AddAtom(fa.Z, p, fa.formalCharge);
        }
        for (const StructBond &bond: frag.Bonds())
            if (bond.a != fragment.leaving && bond.b != fragment.leaving)
                structure.SetBond(map[bond.a], map[bond.b], bond.order);
        structure.SetBond(atom, map[fragment.anchor]);

        added.push_back(map[fragment.anchor]);
        for (size_t f = 0; f < frag.NoAtoms(); f++)
            if (f != fragment.leaving && f != fragment.anchor)
                added.push_back(map[f]);
        return added;
    }
    //
    std::vector<size_t> PlaceFragment(Structure &structure, const Fragment &fragment, const Vector3d &centre) {
        const Structure &frag = fragment.structure;
        std::vector<size_t> all(frag.NoAtoms());
        for (size_t f = 0; f < all.size(); f++)
            all[f] = f;
        const Vector3d shift = centre - frag.Centroid(all);
        std::vector<size_t> added;
        const size_t base = structure.NoAtoms();
        for (const StructAtom &a: frag.Atoms())
            added.push_back(structure.AddAtom(a.Z, a.position + shift, a.formalCharge));
        for (const StructBond &bond: frag.Bonds())
            structure.SetBond(base + bond.a, base + bond.b, bond.order);
        return added;
    }
    //
    //
}
