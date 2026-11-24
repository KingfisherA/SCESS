//Tripos MOL2 files and Chemical Markup Language (CML) molecules
#include <map>
#include <ostream>
#include <sstream>
#include <fmt/format.h>
//
#include "Formats.h"
#include "Text.h"

//
//
namespace SCESS::IO::FormatImpl {
    //
    //
    namespace {
        using Chem::BondOrder;
        //
        // ---- MOL2 ----
        //
        //The Sybyl atom type of an atom, from its element and bonds
        std::string SybylType(const Chem::Structure &s, size_t atom) {
            const Chem::StructAtom &a = s.Atom(atom);
            int doubles = 0, triples = 0, aromatic = 0;
            for (const Chem::StructBond &b: s.Bonds())
                if (b.a == atom || b.b == atom) {
                    doubles += b.order == BondOrder::Double;
                    triples += b.order == BondOrder::Triple;
                    aromatic += b.order == BondOrder::Aromatic;
                }
            const std::vector<size_t> nb = s.Neighbours(atom);
            const std::string &symbol = Chem::ZToSymbol(a.Z);
            //A neighbour with a double bond to O or S, for amides and sulfoxides
            auto DoubleToChalcogen = [&](size_t x) {
                for (const Chem::StructBond &b: s.Bonds())
                    if ((b.a == x || b.b == x) && b.order == BondOrder::Double &&
                        (s.Atom(b.Other(x)).Z == 8 || s.Atom(b.Other(x)).Z == 16))
                        return true;
                return false;
            };
            switch (a.Z) {
                case 6:
                    if (aromatic)
                        return "C.ar";
                    if (triples || doubles >= 2)
                        return "C.1";
                    return doubles ? "C.2" : "C.3";
                case 7:
                    if (aromatic)
                        return "N.ar";
                    if (triples || doubles >= 2)
                        return "N.1";
                    if (doubles)
                        return "N.2";
                    if (a.formalCharge > 0 && nb.size() == 4)
                        return "N.4";
                    for (const size_t x: nb)
                        if (s.Atom(x).Z == 6 && DoubleToChalcogen(x))
                            return "N.am";
                    return "N.3";
                case 8:
                    return doubles || aromatic ? "O.2" : "O.3";
                case 16: {
                    int oxo = 0;
                    for (const Chem::StructBond &b: s.Bonds())
                        if ((b.a == atom || b.b == atom) && b.order == BondOrder::Double && s.Atom(b.Other(atom)).Z ==
                            8)
                            oxo++;
                    if (oxo == 1 && nb.size() == 3)
                        return "S.O";
                    if (oxo == 2 && nb.size() == 4)
                        return "S.O2";
                    return doubles && nb.size() == 1 ? "S.2" : "S.3";
                }
                case 15: return "P.3";
                default: return symbol;
            }
        }
        //
        void ReadMol2(std::istream &stream, const ReadContext &, ReadResult &result) {
            Text::LineReader reader(stream);
            std::string line, section;
            Chem::Structure structure;
            std::map<long, size_t> ids;
            int moleculeLine = 0;
            bool any = false;
            auto Flush = [&] {
                if (!structure.Empty())
                    result.structures.push_back(std::move(structure));
                structure = {};
                ids.clear();
            };
            while (reader.Next(line)) {
                const std::string_view trimmed = Text::Trim(line);
                if (trimmed.empty() || trimmed.starts_with("#"))
                    continue;
                if (trimmed.starts_with("@<TRIPOS>")) {
                    section = std::string(trimmed.substr(9));
                    if (section == "MOLECULE") {
                        Flush();
                        moleculeLine = 0;
                        any = true;
                    }
                    continue;
                }
                const std::vector<std::string> tokens = Text::Split(trimmed);
                if (section == "MOLECULE") {
                    if (moleculeLine++ == 0)
                        structure.SetTitle(std::string(trimmed));
                } else if (section == "ATOM") {
                    if (tokens.size() < 6)
                        reader.Fail("A MOL2 atom needs an id, a name, three coordinates and a type");
                    const std::optional<long> id = Text::ParseInt(tokens[0]);
                    const std::optional<double> x = Text::ParseDouble(tokens[2]), y = Text::ParseDouble(tokens[3]),
                            z = Text::ParseDouble(tokens[4]);
                    if (!id || !x || !y || !z)
                        reader.Fail("Malformed MOL2 atom");
                    const std::string type = tokens[5];
                    const std::string element = type.substr(0, type.find('.'));
                    //Lone pairs and dummy atoms are not atoms
                    if (element == "LP" || element == "Du" || element == "Any" || element == "Hal")
                        continue;
                    int Z = Chem::SymbolToZ(element);
                    if (Z == 0)
                        Z = Text::LabelToZ(tokens[1]);
                    if (Z <= 0)
                        reader.Fail("Unknown MOL2 atom type " + type);
                    ids[*id] = structure.AddAtom(Z, Eigen::Vector3d(*x, *y, *z) * ANGSTROM_2_BOHR,
                                                 type == "N.4" ? 1 : 0);
                } else if (section == "BOND") {
                    if (tokens.size() < 4)
                        reader.Fail("A MOL2 bond needs an id, two atoms and a type");
                    const std::optional<long> a = Text::ParseInt(tokens[1]), b = Text::ParseInt(tokens[2]);
                    if (!a || !b)
                        reader.Fail("Malformed MOL2 bond");
                    if (!ids.contains(*a) || !ids.contains(*b) || tokens[3] == "nc")
                        continue;
                    const std::string &type = tokens[3];
                    const BondOrder order = type == "2"
                                                ? BondOrder::Double
                                                : type == "3"
                                                      ? BondOrder::Triple
                                                      : type == "ar"
                                                            ? BondOrder::Aromatic
                                                            : BondOrder::Single;
                    structure.SetBond(ids[*a], ids[*b], order);
                }
            }
            if (!any)
                throw std::runtime_error("The file has no @<TRIPOS>MOLECULE section");
            Flush();
        }
        //
        void WriteMol2(std::ostream &out, const Chem::Structure &s, const WriteOptions &) {
            out << "@<TRIPOS>MOLECULE\n" << (s.Title().empty() ? "*****" : s.Title()) << '\n';
            out << fmt::format("{} {} 1 0 0\nSMALL\nNO_CHARGES\n\n@<TRIPOS>ATOM\n", s.NoAtoms(), s.Bonds().size());
            std::map<int, int> count;
            for (size_t i = 0; i < s.NoAtoms(); i++) {
                const Chem::StructAtom &a = s.Atom(i);
                const Eigen::Vector3d p = a.position / ANGSTROM_2_BOHR;
                out << fmt::format("{:7} {:<8} {:10.4f} {:10.4f} {:10.4f} {:<6} 1  UNL1  {:7.4f}\n", i + 1,
                                   Chem::ZToSymbol(a.Z) + std::to_string(++count[a.Z]), p.x(), p.y(), p.z(),
                                   SybylType(s, i), (double) a.formalCharge);
            }
            out << "@<TRIPOS>BOND\n";
            for (size_t i = 0; i < s.Bonds().size(); i++) {
                const Chem::StructBond &b = s.Bonds()[i];
                std::string type = b.order == BondOrder::Aromatic ? "ar" : std::to_string((int) b.order);
                //C(=O)-N is an amide bond
                if (b.order == BondOrder::Single) {
                    const std::string ta = SybylType(s, b.a), tb = SybylType(s, b.b);
                    if ((ta == "N.am" && tb == "C.2") || (tb == "N.am" && ta == "C.2"))
                        type = "am";
                }
                out << fmt::format("{:6} {:5} {:5} {}\n", i + 1, b.a + 1, b.b + 1, type);
            }
        }
        //
        // ---- CML ----
        //
        struct Tag {
            std::string name;
            std::map<std::string, std::string> attributes;
            bool closing = false, selfClosing = false;
        };
        //
        std::string Unescape(std::string_view s) {
            std::string out;
            for (size_t i = 0; i < s.size(); i++) {
                if (s[i] != '&') {
                    out += s[i];
                    continue;
                }
                const size_t end = s.find(';', i);
                if (end == std::string_view::npos) {
                    out += s[i];
                    continue;
                }
                const std::string_view entity = s.substr(i + 1, end - i - 1);
                if (entity == "amp")
                    out += '&';
                else if (entity == "lt")
                    out += '<';
                else if (entity == "gt")
                    out += '>';
                else if (entity == "quot")
                    out += '"';
                else if (entity == "apos")
                    out += '\'';
                else if (!entity.empty() && entity[0] == '#') {
                    const long code = entity.size() > 1 && (entity[1] == 'x' || entity[1] == 'X')
                                          ? std::strtol(std::string(entity.substr(2)).c_str(), nullptr, 16)
                                          : std::strtol(std::string(entity.substr(1)).c_str(), nullptr, 10);
                    out += code > 0 && code < 128 ? (char) code : '?';
                } else
                    out += std::string(s.substr(i, end - i + 1));
                i = end;
            }
            return out;
        }
        //
        std::string Escape(std::string_view s) {
            std::string out;
            for (const char c: s)
                switch (c) {
                    case '&': out += "&amp;"; break;
                    case '<': out += "&lt;"; break;
                    case '>': out += "&gt;"; break;
                    case '"': out += "&quot;"; break;
                    default: out += c;
                }
            return out;
        }
        //
        //The tags of an XML document, without comments, declarations and text
        std::vector<Tag> Tags(const std::string &xml) {
            std::vector<Tag> tags;
            size_t i = 0;
            while ((i = xml.find('<', i)) != std::string::npos) {
                if (xml.compare(i, 4, "<!--") == 0) {
                    const size_t end = xml.find("-->", i);
                    if (end == std::string::npos)
                        throw std::runtime_error("An XML comment is not closed");
                    i = end + 3;
                    continue;
                }
                if (xml.compare(i, 9, "<![CDATA[") == 0) {
                    const size_t end = xml.find("]]>", i);
                    i = end == std::string::npos ? xml.size() : end + 3;
                    continue;
                }
                if (xml.compare(i, 2, "<?") == 0 || xml.compare(i, 2, "<!") == 0) {
                    const size_t end = xml.find('>', i);
                    i = end == std::string::npos ? xml.size() : end + 1;
                    continue;
                }
                Tag tag;
                size_t p = i + 1;
                if (p < xml.size() && xml[p] == '/') {
                    tag.closing = true;
                    p++;
                }
                const size_t nameStart = p;
                while (p < xml.size() && !std::isspace((unsigned char) xml[p]) && xml[p] != '>' && xml[p] != '/')
                    p++;
                tag.name = xml.substr(nameStart, p - nameStart);
                //Without a namespace prefix (cml:atom)
                if (const size_t colon = tag.name.find(':'); colon != std::string::npos)
                    tag.name = tag.name.substr(colon + 1);
                for (;;) {
                    while (p < xml.size() && std::isspace((unsigned char) xml[p]))
                        p++;
                    if (p >= xml.size())
                        throw std::runtime_error("An XML tag is not closed");
                    if (xml[p] == '>') {
                        p++;
                        break;
                    }
                    if (xml[p] == '/') {
                        tag.selfClosing = true;
                        p++;
                        continue;
                    }
                    const size_t keyStart = p;
                    while (p < xml.size() && xml[p] != '=' && !std::isspace((unsigned char) xml[p]) && xml[p] != '>')
                        p++;
                    std::string key = xml.substr(keyStart, p - keyStart);
                    while (p < xml.size() && std::isspace((unsigned char) xml[p]))
                        p++;
                    if (p >= xml.size() || xml[p] != '=') {
                        tag.attributes[key] = "";
                        continue;
                    }
                    p++;
                    while (p < xml.size() && std::isspace((unsigned char) xml[p]))
                        p++;
                    if (p >= xml.size() || (xml[p] != '"' && xml[p] != '\''))
                        throw std::runtime_error("An XML attribute value is not quoted");
                    const char quote = xml[p++];
                    const size_t valueEnd = xml.find(quote, p);
                    if (valueEnd == std::string::npos)
                        throw std::runtime_error("An XML attribute value is not closed");
                    if (const size_t colon = key.find(':'); colon != std::string::npos && key.substr(0, colon) !=
                                                            "xmlns")
                        key = key.substr(colon + 1);
                    tag.attributes[key] = Unescape(std::string_view(xml).substr(p, valueEnd - p));
                    p = valueEnd + 1;
                }
                tags.push_back(std::move(tag));
                i = p;
            }
            return tags;
        }
        //
        BondOrder CMLOrder(const std::string &order) {
            if (order == "2" || order == "D" || order == "d")
                return BondOrder::Double;
            if (order == "3" || order == "T" || order == "t")
                return BondOrder::Triple;
            if (order == "A" || order == "a" || order == "1.5")
                return BondOrder::Aromatic;
            return BondOrder::Single;
        }
        //
        void ReadCML(std::istream &stream, const ReadContext &, ReadResult &result) {
            std::ostringstream buffer;
            buffer << stream.rdbuf();
            const std::vector<Tag> tags = Tags(buffer.str());

            struct Pending {
                Chem::Structure structure;
                std::map<std::string, size_t> ids;
                std::optional<int> charge, multiplicity;
            };
            std::vector<Pending> stack;
            auto Attribute = [](const Tag &tag, const char *key) -> const std::string * {
                const auto it = tag.attributes.find(key);
                return it == tag.attributes.end() ? nullptr : &it->second;
            };
            auto Coordinates = [&](const Tag &tag) -> std::optional<Eigen::Vector3d> {
                for (const char *suffix: {"3", "2"}) {
                    const std::string *x = Attribute(tag, (std::string("x") + suffix).c_str());
                    const std::string *y = Attribute(tag, (std::string("y") + suffix).c_str());
                    if (!x || !y)
                        continue;
                    const std::string *z = suffix[0] == '3' ? Attribute(tag, "z3") : nullptr;
                    const std::optional<double> vx = Text::ParseDouble(*x), vy = Text::ParseDouble(*y);
                    const std::optional<double> vz = z ? Text::ParseDouble(*z) : std::optional<double>(0.0);
                    if (vx && vy && vz)
                        return Eigen::Vector3d(*vx, *vy, *vz);
                }
                return std::nullopt;
            };
            auto AddAtom = [&](Pending &m, const std::string &id, const std::string &element,
                               const Eigen::Vector3d &position, int charge) {
                int Z = Chem::SymbolToZ(element);
                if (element == "D" || element == "T")
                    Z = 1;
                if (Z == 0)
                    throw std::runtime_error("The CML atom " + id + " has the element \"" + element + "\"");
                m.ids[id] = m.structure.AddAtom(Z, position * ANGSTROM_2_BOHR, charge);
            };
            auto AddBond = [&](Pending &m, const std::string &a, const std::string &b, const std::string &order) {
                if (!m.ids.contains(a) || !m.ids.contains(b))
                    throw std::runtime_error("A CML bond refers to the atom " + (m.ids.contains(a) ? b : a) +
                                             ", which is not in its molecule");
                m.structure.SetBond(m.ids[a], m.ids[b], CMLOrder(order));
            };
            for (const Tag &tag: tags) {
                if (tag.name == "molecule") {
                    if (!tag.closing) {
                        Pending m;
                        if (const std::string *title = Attribute(tag, "title"))
                            m.structure.SetTitle(*title);
                        else if (const std::string *id = Attribute(tag, "id"))
                            m.structure.SetTitle(*id);
                        if (const std::string *q = Attribute(tag, "formalCharge"))
                            if (const std::optional<long> v = Text::ParseInt(*q))
                                m.charge = (int) *v;
                        if (const std::string *s = Attribute(tag, "spinMultiplicity"))
                            if (const std::optional<long> v = Text::ParseInt(*s))
                                m.multiplicity = (int) *v;
                        stack.push_back(std::move(m));
                    }
                    if (tag.closing || tag.selfClosing) {
                        if (stack.empty())
                            throw std::runtime_error("A CML </molecule> is not opened");
                        Pending m = std::move(stack.back());
                        stack.pop_back();
                        if (m.charge)
                            m.structure.SetNetCharge(*m.charge);
                        if (m.multiplicity)
                            m.structure.SetMultiplicity(*m.multiplicity);
                        if (!m.structure.Empty())
                            result.structures.push_back(std::move(m.structure));
                    }
                    continue;
                }
                if (stack.empty() || tag.closing)
                    continue;
                Pending &m = stack.back();
                if (tag.name == "atom") {
                    const std::string *id = Attribute(tag, "id");
                    const std::string *element = Attribute(tag, "elementType");
                    const std::optional<Eigen::Vector3d> position = Coordinates(tag);
                    if (!id || !element || !position)
                        throw std::runtime_error("A CML atom needs an id, elementType and coordinates");
                    const std::string *q = Attribute(tag, "formalCharge");
                    AddAtom(m, *id, *element, *position, q ? (int) Text::ParseInt(*q).value_or(0) : 0);
                } else if (tag.name == "atomArray" && Attribute(tag, "atomID")) {
                    //The array form: space separated lists
                    auto List = [&](const char *key) {
                        const std::string *value = Attribute(tag, key);
                        return value ? Text::Split(*value) : std::vector<std::string>{};
                    };
                    const std::vector<std::string> ids = List("atomID"), elements = List("elementType");
                    std::vector<std::string> x = List("x3"), y = List("y3"), z = List("z3");
                    if (x.empty()) {
                        x = List("x2");
                        y = List("y2");
                        z.assign(x.size(), "0");
                    }
                    const std::vector<std::string> charges = List("formalCharge");
                    if (elements.size() != ids.size() || x.size() != ids.size() || y.size() != ids.size() ||
                        z.size() != ids.size())
                        throw std::runtime_error("The lists of a CML atomArray are of different lengths");
                    for (size_t i = 0; i < ids.size(); i++) {
                        const std::optional<double> vx = Text::ParseDouble(x[i]), vy = Text::ParseDouble(y[i]),
                                vz = Text::ParseDouble(z[i]);
                        if (!vx || !vy || !vz)
                            throw std::runtime_error("Malformed coordinates of the CML atom " + ids[i]);
                        AddAtom(m, ids[i], elements[i], {*vx, *vy, *vz},
                                i < charges.size() ? (int) Text::ParseInt(charges[i]).value_or(0) : 0);
                    }
                } else if (tag.name == "bond") {
                    const std::string *refs = Attribute(tag, "atomRefs2");
                    const std::string *order = Attribute(tag, "order");
                    if (!refs)
                        throw std::runtime_error("A CML bond needs atomRefs2");
                    const std::vector<std::string> pair = Text::Split(*refs);
                    if (pair.size() != 2)
                        throw std::runtime_error("A CML bond's atomRefs2 is not two atoms");
                    AddBond(m, pair[0], pair[1], order ? *order : "1");
                } else if (tag.name == "bondArray" && Attribute(tag, "atomRef1")) {
                    const std::vector<std::string> a = Text::Split(*Attribute(tag, "atomRef1"));
                    const std::string *second = Attribute(tag, "atomRef2");
                    const std::vector<std::string> b = second ? Text::Split(*second) : std::vector<std::string>{};
                    const std::string *orders = Attribute(tag, "order");
                    const std::vector<std::string> o = orders ? Text::Split(*orders) : std::vector<std::string>{};
                    if (a.size() != b.size())
                        throw std::runtime_error("The lists of a CML bondArray are of different lengths");
                    for (size_t i = 0; i < a.size(); i++)
                        AddBond(m, a[i], b[i], i < o.size() ? o[i] : "1");
                }
            }
            if (result.structures.empty())
                throw std::runtime_error("The file has no CML molecule with atoms");
        }
        //
        void WriteCML(std::ostream &out, const Chem::Structure &s, const WriteOptions &) {
            out << "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<cml xmlns=\"http://www.xml-cml.org/schema\">\n";
            out << fmt::format("  <molecule id=\"m1\"{} formalCharge=\"{}\" spinMultiplicity=\"{}\">\n",
                               s.Title().empty() ? "" : " title=\"" + Escape(s.Title()) + "\"", s.NetCharge(),
                               EffectiveMultiplicity(s));
            out << "    <atomArray>\n";
            for (size_t i = 0; i < s.NoAtoms(); i++) {
                const Chem::StructAtom &a = s.Atom(i);
                const Eigen::Vector3d p = a.position / ANGSTROM_2_BOHR;
                out << fmt::format("      <atom id=\"a{}\" elementType=\"{}\"{} x3=\"{:.6f}\" y3=\"{:.6f}\" "
                                   "z3=\"{:.6f}\"/>\n", i + 1, Chem::ZToSymbol(a.Z),
                                   a.formalCharge ? fmt::format(" formalCharge=\"{}\"", a.formalCharge) : "", p.x(),
                                   p.y(), p.z());
            }
            out << "    </atomArray>\n";
            if (!s.Bonds().empty()) {
                out << "    <bondArray>\n";
                for (const Chem::StructBond &b: s.Bonds())
                    out << fmt::format("      <bond atomRefs2=\"a{} a{}\" order=\"{}\"/>\n", b.a + 1, b.b + 1,
                                       b.order == BondOrder::Aromatic ? "A" : std::to_string((int) b.order));
                out << "    </bondArray>\n";
            }
            out << "  </molecule>\n</cml>\n";
        }
    }
    //
    //
    FileFormat Mol2() {
        return {"mol2", "Tripos MOL2", {"mol2", "ml2"}, true, ReadMol2, WriteMol2};
    }
    //
    FileFormat CML() {
        return {"cml", "Chemical Markup Language", {"cml"}, true, ReadCML, WriteCML};
    }
    //
    //
}
