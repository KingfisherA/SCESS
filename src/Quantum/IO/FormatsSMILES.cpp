//SMILES strings (OpenSMILES): read into 3D structures, written from the bonds
#include <map>
#include <ostream>
#include <queue>
#include <random>
#include <set>
#include <fmt/format.h>
//
#include "Formats.h"
#include "Text.h"
#include "Quantum/ForceField/Minimiser.h"
#include "Quantum/Structure/Builder.h"

//
//
namespace SCESS::IO::FormatImpl {
    //
    //
    namespace {
        using Chem::BondOrder;
        //
        //The atoms SMILES writes without brackets, and which may be aromatic (lowercase)
        bool OrganicSubset(int Z) {
            return Z == 5 || Z == 6 || Z == 7 || Z == 8 || Z == 9 || Z == 15 || Z == 16 || Z == 17 || Z == 35 ||
                   Z == 53;
        }
        bool CanBeAromatic(int Z) {
            return Z == 5 || Z == 6 || Z == 7 || Z == 8 || Z == 15 || Z == 16 || Z == 33 || Z == 34;
        }
        //
        //The graph of a SMILES string, before it has coordinates
        struct Graph {
            Chem::Structure structure;
            std::vector<bool> aromatic, bracket;
            //For bracket atoms, the hydrogens written
            std::vector<int> hydrogens;
        };
        //
        class Parser {
        public:
            Parser(std::string_view text, std::vector<std::string> &warnings) : mText(text), mWarnings(warnings) {
            }

            Graph Parse() {
                std::vector<std::optional<size_t> > branchStack;
                std::optional<size_t> previous;
                std::optional<char> bond;
                struct Open {
                    size_t atom;
                    std::optional<char> bond;
                };
                std::map<int, Open> rings;
                while (mPos < mText.size()) {
                    const char c = mText[mPos];
                    if (c == '(') {
                        if (!previous)
                            Fail("A branch opens before any atom");
                        branchStack.push_back(previous);
                        mPos++;
                    } else if (c == ')') {
                        if (branchStack.empty())
                            Fail("A branch closes without opening");
                        previous = branchStack.back();
                        branchStack.pop_back();
                        mPos++;
                    } else if (c == '-' || c == '=' || c == '#' || c == '$' || c == ':' || c == '/' || c == '\\') {
                        if (c == '/' || c == '\\')
                            Stereo();
                        bond = c == '/' || c == '\\' ? '-' : c;
                        mPos++;
                    } else if (c == '.') {
                        previous.reset();
                        bond.reset();
                        mPos++;
                    } else if (std::isdigit((unsigned char) c) || c == '%') {
                        if (!previous)
                            Fail("A ring closure before any atom");
                        int number;
                        if (c == '%') {
                            if (mPos + 2 >= mText.size() + 0 || !std::isdigit((unsigned char) mText[mPos + 1]) ||
                                !std::isdigit((unsigned char) mText[mPos + 2]))
                                Fail("% must be followed by two digits");
                            number = (mText[mPos + 1] - '0') * 10 + (mText[mPos + 2] - '0');
                            mPos += 3;
                        } else {
                            number = c - '0';
                            mPos++;
                        }
                        const auto it = rings.find(number);
                        if (it == rings.end())
                            rings[number] = {*previous, bond};
                        else {
                            if (it->second.atom == *previous)
                                Fail("A ring closes on the atom that opened it");
                            if (bond && it->second.bond && *bond != *it->second.bond)
                                Fail("The two ends of a ring closure have different bonds");
                            Bond(it->second.atom, *previous, bond ? bond : it->second.bond);
                            rings.erase(it);
                        }
                        bond.reset();
                    } else if (c == ' ' || c == '\t') {
                        break;
                    } else {
                        const size_t atom = Atom();
                        if (previous)
                            Bond(*previous, atom, bond);
                        previous = atom;
                        bond.reset();
                    }
                }
                if (!branchStack.empty())
                    Fail("A branch is not closed");
                if (!rings.empty())
                    Fail("The ring bond " + std::to_string(rings.begin()->first) + " is not closed");
                if (mGraph.structure.Empty())
                    Fail("No atoms");
                return std::move(mGraph);
            }

        private:
            [[noreturn]] void Fail(const std::string &message) const {
                throw std::runtime_error(fmt::format("SMILES \"{}\": {} at character {}", mText, message, mPos + 1));
            }
            //
            void Stereo() {
                if (!mStereoWarned)
                    mWarnings.emplace_back("SMILES stereochemistry (/ \\ @) is not kept");
                mStereoWarned = true;
            }
            //
            size_t AddAtom(int Z, bool aromatic, bool bracket, int hydrogens, int charge) {
                const size_t index = mGraph.structure.AddAtom(Z, Eigen::Vector3d::Zero(), charge);
                mGraph.aromatic.push_back(aromatic);
                mGraph.bracket.push_back(bracket);
                mGraph.hydrogens.push_back(hydrogens);
                return index;
            }
            //
            size_t Atom() {
                const char c = mText[mPos];
                if (c == '[')
                    return BracketAtom();
                if (c == '*')
                    Fail("Wildcard atoms (*) are not supported");
                //Two letter organic subset atoms first
                if (mText.compare(mPos, 2, "Cl") == 0 || mText.compare(mPos, 2, "Br") == 0) {
                    const int Z = mText[mPos] == 'C' ? 17 : 35;
                    mPos += 2;
                    return AddAtom(Z, false, false, -1, 0);
                }
                const bool aromatic = std::islower((unsigned char) c);
                const int Z = Chem::SymbolToZ(std::string(1, (char) std::toupper((unsigned char) c)));
                if (Z == 0 || !OrganicSubset(Z) || (aromatic && !CanBeAromatic(Z)))
                    Fail(fmt::format("\"{}\" is not an atom outside brackets", c));
                mPos++;
                return AddAtom(Z, aromatic, false, -1, 0);
            }
            //
            //[isotope? symbol chirality? hcount? charge? class?]
            size_t BracketAtom() {
                const size_t close = mText.find(']', mPos);
                if (close == std::string_view::npos)
                    Fail("A bracket atom is not closed");
                std::string_view s = mText.substr(mPos + 1, close - mPos - 1);
                size_t i = 0;
                while (i < s.size() && std::isdigit((unsigned char) s[i]))
                    i++;
                //The symbol: two letters if they make an element (or an aromatic se, as)
                bool aromatic = false;
                int Z = 0;
                if (i < s.size()) {
                    if (s[i] == '*')
                        Fail("Wildcard atoms (*) are not supported");
                    std::string two(s.substr(i, 2));
                    if (two.size() == 2 && std::isalpha((unsigned char) two[1]) && std::islower((unsigned char) two[1])
                        && std::isupper((unsigned char) two[0]) && Chem::SymbolToZ(two)) {
                        Z = Chem::SymbolToZ(two);
                        i += 2;
                    } else if (two == "se" || two == "as") {
                        Z = two == "se" ? 34 : 33;
                        aromatic = true;
                        i += 2;
                    } else {
                        const char letter = s[i];
                        aromatic = std::islower((unsigned char) letter);
                        Z = Chem::SymbolToZ(std::string(1, letter));
                        if (aromatic && !CanBeAromatic(Z))
                            Z = 0;
                        i++;
                    }
                }
                if (Z == 0)
                    Fail(fmt::format("\"[{}]\" is not an atom", s));
                if (i < s.size() && s[i] == '@') {
                    Stereo();
                    while (i < s.size() && (s[i] == '@' || std::isalnum((unsigned char) s[i])) && s[i] != 'H')
                        i++;
                }
                int hydrogens = 0;
                if (i < s.size() && s[i] == 'H') {
                    i++;
                    hydrogens = 1;
                    if (i < s.size() && std::isdigit((unsigned char) s[i]))
                        hydrogens = s[i++] - '0';
                }
                int charge = 0;
                if (i < s.size() && (s[i] == '+' || s[i] == '-')) {
                    const char sign = s[i];
                    int magnitude = 0;
                    while (i < s.size() && s[i] == sign) {
                        magnitude++;
                        i++;
                    }
                    if (magnitude == 1 && i < s.size() && std::isdigit((unsigned char) s[i])) {
                        magnitude = 0;
                        while (i < s.size() && std::isdigit((unsigned char) s[i]))
                            magnitude = magnitude * 10 + (s[i++] - '0');
                    }
                    charge = sign == '+' ? magnitude : -magnitude;
                }
                if (i < s.size() && s[i] == ':') {
                    i++;
                    while (i < s.size() && std::isdigit((unsigned char) s[i]))
                        i++;
                }
                if (i != s.size())
                    Fail(fmt::format("\"[{}]\" is not a bracket atom", s));
                mPos = close + 1;
                return AddAtom(Z, aromatic, true, hydrogens, charge);
            }
            //
            void Bond(size_t a, size_t b, std::optional<char> symbol) {
                if (mGraph.structure.FindBond(a, b))
                    Fail("Two atoms are bonded twice");
                BondOrder order = BondOrder::Single;
                if (!symbol)
                    order = mGraph.aromatic[a] && mGraph.aromatic[b] ? BondOrder::Aromatic : BondOrder::Single;
                else if (*symbol == '=')
                    order = BondOrder::Double;
                else if (*symbol == '#')
                    order = BondOrder::Triple;
                else if (*symbol == ':')
                    order = BondOrder::Aromatic;
                else if (*symbol == '$')
                    Fail("Quadruple bonds are not supported");
                mGraph.structure.SetBond(a, b, order);
            }

            std::string_view mText;
            size_t mPos = 0;
            Graph mGraph;
            std::vector<std::string> &mWarnings;
            bool mStereoWarned = false;
        };
        //
        //Whether removing the bond would leave its atoms connected (it is in a ring)
        bool InRing(const Chem::Structure &s, size_t a, size_t b) {
            std::vector<bool> seen(s.NoAtoms(), false);
            std::queue<size_t> queue;
            queue.push(a);
            seen[a] = true;
            while (!queue.empty()) {
                const size_t x = queue.front();
                queue.pop();
                for (const size_t y: s.Neighbours(x)) {
                    if ((x == a && y == b) || seen[y])
                        continue;
                    if (y == b)
                        return true;
                    seen[y] = true;
                    queue.push(y);
                }
            }
            return false;
        }
        //
        /**
         * Coordinates for the graph: each atom's neighbours placed in its VSEPR directions, breadth first, with the
         * bonds of rings turned cis so the rings close and chains zigzag; then relaxed with UFF
         */
        Chem::Structure Embed(const Chem::Structure &graph, std::vector<std::string> &warnings) {
            const size_t n = graph.NoAtoms();
            Chem::Structure placed;
            std::vector<size_t> where(n, SIZE_MAX);
            std::vector<std::vector<size_t> > nb(n);
            for (size_t a = 0; a < n; a++)
                nb[a] = graph.Neighbours(a);
            auto Order = [&](size_t a, size_t b) { return graph.Bonds()[*graph.FindBond(a, b)].order; };

            double offset = 0.0;
            for (size_t root = 0; root < n; root++) {
                if (where[root] != SIZE_MAX)
                    continue;
                //A new component, beside the previous ones
                where[root] = placed.AddAtom(graph.Atom(root).Z, Eigen::Vector3d(offset, 0, 0),
                                             graph.Atom(root).formalCharge);
                std::queue<size_t> queue;
                queue.push(root);
                double extent = 0.0;
                while (!queue.empty()) {
                    const size_t atom = queue.front();
                    queue.pop();
                    std::vector<size_t> next;
                    double newValence = 0.0;
                    for (const size_t b: nb[atom]) {
                        if (where[b] == SIZE_MAX) {
                            next.push_back(b);
                            newValence += Chem::Multiplicity(Order(atom, b));
                        } else if (!placed.FindBond(where[atom], where[b]))
                            //A ring closing on an atom already placed
                            placed.SetBond(where[atom], where[b], Order(atom, b));
                    }
                    if (next.empty())
                        continue;
                    //Ring atoms first (heavy atoms before hydrogens), for the most cis directions
                    std::ranges::stable_sort(next, [&](size_t x, size_t y) {
                        const bool rx = InRing(graph, atom, x), ry = InRing(graph, atom, y);
                        if (rx != ry)
                            return rx;
                        return graph.Atom(x).Z > graph.Atom(y).Z;
                    });
                    std::vector<Eigen::Vector3d> directions =
                            Chem::IdealDirections(placed, where[atom], next.size(), newValence);
                    //The most cis direction to the parent's other bond for ring bonds, the most anti for the others
                    const std::vector<size_t> parents = placed.Neighbours(where[atom]);
                    std::optional<Eigen::Vector3d> reference;
                    if (parents.size() == 1)
                        for (const size_t c: placed.Neighbours(parents[0]))
                            if (c != where[atom]) {
                                const Eigen::Vector3d u = (placed.Atom(parents[0]).position -
                                                           placed.Atom(where[atom]).position).normalized();
                                Eigen::Vector3d r = placed.Atom(c).position - placed.Atom(parents[0]).position;
                                r -= r.dot(u) * u;
                                if (r.norm() > 1e-6)
                                    reference = r.normalized();
                                break;
                            }
                    std::vector<bool> used(directions.size(), false);
                    for (const size_t b: next) {
                        const bool ring = InRing(graph, atom, b);
                        size_t best = SIZE_MAX;
                        double bestScore = -1e9;
                        for (size_t d = 0; d < directions.size(); d++) {
                            if (used[d])
                                continue;
                            double score = reference ? directions[d].dot(*reference) : 0.0;
                            if (!ring)
                                score = -score;
                            if (best == SIZE_MAX || score > bestScore + 1e-9) {
                                best = d;
                                bestScore = score;
                            }
                        }
                        used[best] = true;
                        const BondOrder order = Order(atom, b);
                        const Eigen::Vector3d p = placed.Atom(where[atom]).position +
                                                  Chem::IdealBondLength(graph.Atom(atom).Z, graph.Atom(b).Z, order) *
                                                  directions[best];
                        where[b] = placed.AddAtom(graph.Atom(b).Z, p, graph.Atom(b).formalCharge);
                        placed.SetBond(where[atom], where[b], order);
                        extent = std::max(extent, p.x() - offset);
                        queue.push(b);
                    }
                }
                offset += extent + 4.0 * ANGSTROM_2_BOHR;
            }
            //Back in the order of the SMILES
            Chem::Structure s;
            for (size_t a = 0; a < n; a++)
                s.AddAtom(graph.Atom(a).Z, placed.Atom(where[a]).position, graph.Atom(a).formalCharge);
            for (const Chem::StructBond &b: graph.Bonds())
                s.SetBond(b.a, b.b, b.order);
            s.SetNetCharge(graph.NetCharge());

            if (!s.HasForceField()) {
                warnings.emplace_back("The geometry is not relaxed: UFF has no parameters for every element");
                return s;
            }
            //A small deterministic shake, so a flat start can pucker
            std::mt19937 random(12345);
            std::uniform_real_distribution<double> shake(-0.05, 0.05);
            for (size_t a = 0; a < n; a++)
                s.SetPosition(a, s.Atom(a).position + Eigen::Vector3d(shake(random), shake(random), shake(random)));
            ForceField::MinimiseSettings settings;
            settings.maxIterations = 5000;
            const ForceField::MinimiseResult relaxed =
                    ForceField::MinimiseUFF(s.ToMolecule(), s.ToTopology(), settings);
            s.SetPositions(relaxed.geometry);
            if (!relaxed.Converged())
                warnings.emplace_back("The UFF relaxation of the SMILES geometry did not converge");
            return s;
        }
        //
        //A SMILES string as a 3D structure with every hydrogen
        Chem::Structure FromSMILES(std::string_view text, std::vector<std::string> &warnings) {
            Graph graph = Parser(text, warnings).Parse();
            Chem::Structure &s = graph.structure;
            const size_t heavy = s.NoAtoms();
            for (size_t a = 0; a < heavy; a++) {
                const int h = graph.bracket[a] ? graph.hydrogens[a] : Chem::ImplicitHydrogenCount(s, a);
                for (int k = 0; k < h; k++)
                    s.SetBond(a, s.AddAtom(1, Eigen::Vector3d::Zero()));
            }
            return Embed(s, warnings);
        }
        //
        // ---- Writing ----
        //
        std::string ToSMILES(const Chem::Structure &s) {
            const size_t n = s.NoAtoms();
            //Hydrogens on another atom are counts, not atoms
            std::vector<bool> isAtom(n, true);
            std::vector<int> hCount(n, 0);
            for (size_t a = 0; a < n; a++) {
                const Chem::StructAtom &atom = s.Atom(a);
                const std::vector<size_t> nb = s.Neighbours(a);
                if (atom.Z == 1 && atom.formalCharge == 0 && nb.size() == 1 && s.Atom(nb[0]).Z != 1) {
                    isAtom[a] = false;
                    hCount[nb[0]]++;
                }
            }
            std::vector<std::vector<size_t> > nb(n);
            for (const Chem::StructBond &b: s.Bonds())
                if (isAtom[b.a] && isAtom[b.b]) {
                    nb[b.a].push_back(b.b);
                    nb[b.b].push_back(b.a);
                }
            std::vector<bool> aromatic(n, false);
            for (const Chem::StructBond &b: s.Bonds())
                if (b.order == BondOrder::Aromatic)
                    aromatic[b.a] = aromatic[b.b] = true;
            //The heavy atom graph, to see which atoms SMILES's implicit hydrogens describe
            Chem::Structure heavy;
            std::vector<size_t> heavyIndex(n, SIZE_MAX);
            for (size_t a = 0; a < n; a++)
                if (isAtom[a])
                    heavyIndex[a] = heavy.AddAtom(s.Atom(a).Z, Eigen::Vector3d::Zero(), s.Atom(a).formalCharge);
            for (const Chem::StructBond &b: s.Bonds())
                if (isAtom[b.a] && isAtom[b.b])
                    heavy.SetBond(heavyIndex[b.a], heavyIndex[b.b], b.order);

            auto AtomText = [&](size_t a) {
                const Chem::StructAtom &atom = s.Atom(a);
                std::string symbol = Chem::ZToSymbol(atom.Z);
                const bool lower = aromatic[a] && CanBeAromatic(atom.Z);
                if (lower)
                    symbol = Text::Lower(symbol);
                const bool plain = OrganicSubset(atom.Z) && atom.formalCharge == 0 &&
                                   Chem::ImplicitHydrogenCount(heavy, heavyIndex[a]) == hCount[a] &&
                                   (!aromatic[a] || lower);
                if (plain)
                    return symbol;
                std::string text = "[" + symbol;
                if (hCount[a] == 1)
                    text += "H";
                else if (hCount[a] > 1)
                    text += "H" + std::to_string(hCount[a]);
                if (atom.formalCharge != 0) {
                    text += atom.formalCharge > 0 ? '+' : '-';
                    if (std::abs(atom.formalCharge) > 1)
                        text += std::to_string(std::abs(atom.formalCharge));
                }
                return text + "]";
            };
            auto BondText = [&](size_t a, size_t b) -> std::string {
                const BondOrder order = s.Bonds()[*s.FindBond(a, b)].order;
                switch (order) {
                    case BondOrder::Double: return "=";
                    case BondOrder::Triple: return "#";
                    case BondOrder::Aromatic:
                        return aromatic[a] && aromatic[b] && CanBeAromatic(s.Atom(a).Z) &&
                               CanBeAromatic(s.Atom(b).Z)
                                   ? ""
                                   : ":";
                    case BondOrder::Single: return aromatic[a] && aromatic[b] ? "-" : "";
                }
                return "";
            };

            //A depth first spanning tree; the other bonds are ring closures
            std::vector<int> order(n, -1);
            std::vector<size_t> parent(n, SIZE_MAX);
            std::vector<std::vector<size_t> > children(n);
            std::set<std::pair<size_t, size_t> > closures;
            int counter = 0;
            std::function<void(size_t)> Visit = [&](size_t a) {
                order[a] = counter++;
                for (const size_t b: nb[a]) {
                    if (b == parent[a])
                        continue;
                    if (order[b] >= 0) {
                        if (order[b] < order[a])
                            closures.insert(std::minmax(a, b));
                        continue;
                    }
                    parent[b] = a;
                    children[a].push_back(b);
                    Visit(b);
                }
            };
            //Ring closure digits, the lowest free one each time
            std::map<std::pair<size_t, size_t>, int> digits;
            std::set<int> free;
            for (int d = 1; d < 100; d++)
                free.insert(d);
            std::string out;
            std::function<void(size_t)> Emit = [&](size_t a) {
                out += AtomText(a);
                std::vector<std::pair<size_t, size_t> > here;
                for (const auto &c: closures)
                    if (c.first == a || c.second == a)
                        here.push_back(c);
                //Closing first (frees digits), then opening
                std::ranges::sort(here, [&](const auto &x, const auto &y) {
                    return digits.contains(x) > digits.contains(y);
                });
                for (const auto &c: here) {
                    const size_t other = c.first == a ? c.second : c.first;
                    int digit;
                    if (const auto it = digits.find(c); it != digits.end()) {
                        digit = it->second;
                        free.insert(digit);
                        digits.erase(it);
                    } else {
                        if (free.empty())
                            throw std::runtime_error("The molecule has more than 99 open rings");
                        digit = *free.begin();
                        free.erase(free.begin());
                        digits[c] = digit;
                        out += BondText(a, other);
                    }
                    out += digit < 10 ? std::to_string(digit) : "%" + std::to_string(digit);
                }
                for (size_t i = 0; i < children[a].size(); i++) {
                    const size_t b = children[a][i];
                    const bool branch = i + 1 < children[a].size();
                    if (branch)
                        out += "(";
                    out += BondText(a, b);
                    Emit(b);
                    if (branch)
                        out += ")";
                }
            };
            for (size_t a = 0; a < n; a++) {
                if (!isAtom[a] || order[a] >= 0)
                    continue;
                if (!out.empty())
                    out += ".";
                Visit(a);
                Emit(a);
            }
            return out;
        }
        //
        //One SMILES per line, optionally followed by a name
        void ReadSMILES(std::istream &stream, const ReadContext &, ReadResult &result) {
            Text::LineReader reader(stream);
            std::string line;
            while (reader.Next(line)) {
                const std::string_view trimmed = Text::Trim(line);
                if (trimmed.empty() || trimmed.starts_with("#"))
                    continue;
                const size_t space = trimmed.find_first_of(" \t");
                Chem::Structure s = FromSMILES(trimmed.substr(0, space), result.warnings);
                s.SetTitle(space == std::string_view::npos ? std::string() : std::string(Text::Trim(trimmed.substr(
                                   space))));
                result.structures.push_back(std::move(s));
            }
        }
        //
        void WriteSMILES(std::ostream &out, const Chem::Structure &s, const WriteOptions &) {
            out << ToSMILES(s);
            if (!s.Title().empty())
                out << ' ' << s.Title();
            out << '\n';
        }
    }
    //
    //
    FileFormat SMILES() {
        return {"smiles", "SMILES", {"smi", "smiles"}, true, ReadSMILES, WriteSMILES};
    }
    //
    //
}
