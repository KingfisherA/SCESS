//MDL (BIOVIA) Molfiles, V2000 and V3000, and SD files of them (CTfile formats, BIOVIA 2020)
#include <map>
#include <ostream>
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
        BondOrder FromMDL(long type) {
            switch (type) {
                case 2: return BondOrder::Double;
                case 3: return BondOrder::Triple;
                case 4: return BondOrder::Aromatic;
                //1, and the query types (single or double, any) as single
                default: return BondOrder::Single;
            }
        }
        //
        int ToMDL(BondOrder order) {
            switch (order) {
                case BondOrder::Single: return 1;
                case BondOrder::Double: return 2;
                case BondOrder::Triple: return 3;
                case BondOrder::Aromatic: return 4;
            }
            return 1;
        }
        //
        //The atom block's charge code: 1 = +3, 2 = +2, 3 = +1, 4 = doublet radical, 5 = -1, 6 = -2, 7 = -3
        int ChargeFromCode(long code) {
            return code >= 1 && code <= 7 && code != 4 ? (int) (4 - code) : 0;
        }
        int CodeFromCharge(int charge) {
            return charge >= -3 && charge <= 3 && charge != 0 ? 4 - charge : 0;
        }
        //
        int ElementOf(const std::string &symbol, Text::LineReader &reader) {
            const int Z = Chem::SymbolToZ(symbol);
            if (Z == 0) {
                if (symbol == "D" || symbol == "T")
                    return 1;
                reader.Fail("The atom \"" + symbol + "\" is not an element (query atoms are not supported)");
            }
            return Z;
        }
        //
        //The V3000 lines ("M  V30 ...") of the block, continuations joined
        std::string NextV30(Text::LineReader &reader) {
            std::string joined;
            for (;;) {
                const std::string line = reader.Require("M  END");
                if (!line.starts_with("M  V30 "))
                    reader.Fail("Expected an \"M  V30\" line in a V3000 Molfile");
                std::string content = line.substr(7);
                const bool continues = !content.empty() && content.back() == '-';
                if (continues)
                    content.pop_back();
                joined += content;
                if (!continues)
                    return std::string(Text::Trim(joined));
            }
        }
        //
        void ReadV3000(Text::LineReader &reader, Chem::Structure &structure) {
            std::map<long, size_t> index;
            std::string section;
            for (;;) {
                std::string line = reader.Require("M  END");
                if (line.starts_with("M  END"))
                    return;
                if (!line.starts_with("M  V30"))
                    continue;
                reader.PushBack(std::move(line));
                const std::string content = NextV30(reader);
                const std::vector<std::string> tokens = Text::Split(content);
                if (tokens.empty())
                    continue;
                if (tokens[0] == "BEGIN" && tokens.size() > 1) {
                    section = tokens[1];
                    continue;
                }
                if (tokens[0] == "END") {
                    section.clear();
                    continue;
                }
                if (section == "ATOM") {
                    if (tokens.size() < 5)
                        reader.Fail("A V3000 atom needs an index, a type and three coordinates");
                    const std::optional<long> id = Text::ParseInt(tokens[0]);
                    const std::optional<double> x = Text::ParseDouble(tokens[2]), y = Text::ParseDouble(tokens[3]),
                            z = Text::ParseDouble(tokens[4]);
                    if (!id || !x || !y || !z)
                        reader.Fail("Malformed V3000 atom");
                    int charge = 0;
                    for (size_t t = 5; t < tokens.size(); t++)
                        if (tokens[t].starts_with("CHG="))
                            charge = (int) Text::ParseInt(tokens[t].substr(4)).value_or(0);
                    index[*id] = structure.AddAtom(ElementOf(tokens[1], reader),
                                                   Eigen::Vector3d(*x, *y, *z) * ANGSTROM_2_BOHR, charge);
                } else if (section == "BOND") {
                    if (tokens.size() < 4)
                        reader.Fail("A V3000 bond needs an index, a type and two atoms");
                    const std::optional<long> type = Text::ParseInt(tokens[1]), a = Text::ParseInt(tokens[2]),
                            b = Text::ParseInt(tokens[3]);
                    if (!type || !a || !b || !index.contains(*a) || !index.contains(*b))
                        reader.Fail("Malformed V3000 bond");
                    structure.SetBond(index[*a], index[*b], FromMDL(*type));
                }
            }
        }
        //
        //One Molfile: the header, counts line, atom and bond blocks and properties up to M  END
        Chem::Structure ReadMolBlock(Text::LineReader &reader) {
            Chem::Structure structure;
            structure.SetTitle(std::string(Text::Trim(reader.Require("the Molfile header"))));
            reader.Require("the Molfile header");
            reader.Require("the Molfile header");
            const std::string counts = reader.Require("the counts line");
            if (counts.find("V3000") != std::string::npos) {
                ReadV3000(reader, structure);
                return structure;
            }
            const std::optional<long> nAtoms = Text::ParseInt(Text::Columns(counts, 0, 3));
            const std::optional<long> nBonds = Text::ParseInt(Text::Columns(counts, 3, 3));
            if (!nAtoms || !nBonds || *nAtoms < 0 || *nBonds < 0)
                reader.Fail("Malformed Molfile counts line");
            for (long i = 0; i < *nAtoms; i++) {
                const std::string line = reader.Require("every atom is given");
                std::optional<double> x = Text::ParseDouble(Text::Columns(line, 0, 10));
                std::optional<double> y = Text::ParseDouble(Text::Columns(line, 10, 10));
                std::optional<double> z = Text::ParseDouble(Text::Columns(line, 20, 10));
                std::string symbol(Text::Trim(Text::Columns(line, 31, 3)));
                int charge = ChargeFromCode(Text::ParseInt(Text::Columns(line, 36, 3)).value_or(0));
                if (!x || !y || !z || symbol.empty()) {
                    //Not in the fixed columns: whitespace separated
                    const std::vector<std::string> tokens = Text::Split(line);
                    if (tokens.size() < 4)
                        reader.Fail("Malformed Molfile atom");
                    x = Text::ParseDouble(tokens[0]);
                    y = Text::ParseDouble(tokens[1]);
                    z = Text::ParseDouble(tokens[2]);
                    symbol = tokens[3];
                    charge = tokens.size() > 5 ? ChargeFromCode(Text::ParseInt(tokens[5]).value_or(0)) : 0;
                    if (!x || !y || !z)
                        reader.Fail("Malformed Molfile atom");
                }
                structure.AddAtom(ElementOf(symbol, reader), Eigen::Vector3d(*x, *y, *z) * ANGSTROM_2_BOHR,
                                  charge);
            }
            for (long i = 0; i < *nBonds; i++) {
                const std::string line = reader.Require("every bond is given");
                std::optional<long> a = Text::ParseInt(Text::Columns(line, 0, 3));
                std::optional<long> b = Text::ParseInt(Text::Columns(line, 3, 3));
                std::optional<long> type = Text::ParseInt(Text::Columns(line, 6, 3));
                if (!a || !b || !type) {
                    const std::vector<std::string> tokens = Text::Split(line);
                    if (tokens.size() >= 3) {
                        a = Text::ParseInt(tokens[0]);
                        b = Text::ParseInt(tokens[1]);
                        type = Text::ParseInt(tokens[2]);
                    }
                }
                if (!a || !b || !type || *a < 1 || *b < 1 || *a > *nAtoms || *b > *nAtoms || *a == *b)
                    reader.Fail("Malformed Molfile bond");
                structure.SetBond((size_t) *a - 1, (size_t) *b - 1, FromMDL(*type));
            }
            //Properties: M  CHG replaces every charge of the atom block
            bool chargesReset = false;
            std::string line;
            while (reader.Next(line)) {
                if (line.starts_with("M  END"))
                    break;
                if (line.starts_with("$$$$")) {
                    reader.PushBack(line);
                    break;
                }
                if (line.starts_with("M  CHG")) {
                    if (!chargesReset) {
                        for (size_t a = 0; a < structure.NoAtoms(); a++)
                            structure.SetFormalCharge(a, 0);
                        chargesReset = true;
                    }
                    const std::vector<std::string> tokens = Text::Split(line.substr(6));
                    for (size_t t = 1; t + 1 < tokens.size(); t += 2) {
                        const std::optional<long> atom = Text::ParseInt(tokens[t]), q = Text::ParseInt(tokens[t + 1]);
                        if (atom && q && *atom >= 1 && *atom <= (long) structure.NoAtoms())
                            structure.SetFormalCharge((size_t) *atom - 1, (int) *q);
                    }
                }
            }
            return structure;
        }
        //
        void WriteMolBlock(std::ostream &out, const Chem::Structure &original) {
            //Aromatic bonds as a Kekule structure, which every program reads
            Chem::Structure structure = original;
            structure.Kekulize();
            const bool v3000 = structure.NoAtoms() > 999 || structure.Bonds().size() > 999;
            out << structure.Title() << "\n  SCESS          3D\n\n";
            if (v3000) {
                out << "  0  0  0     0  0            999 V3000\nM  V30 BEGIN CTAB\n";
                out << fmt::format("M  V30 COUNTS {} {} 0 0 0\nM  V30 BEGIN ATOM\n", structure.NoAtoms(),
                                   structure.Bonds().size());
                for (size_t i = 0; i < structure.NoAtoms(); i++) {
                    const Chem::StructAtom &a = structure.Atom(i);
                    const Eigen::Vector3d p = a.position / ANGSTROM_2_BOHR;
                    out << fmt::format("M  V30 {} {} {:.6f} {:.6f} {:.6f} 0", i + 1, Chem::ZToSymbol(a.Z), p.x(),
                                       p.y(), p.z());
                    if (a.formalCharge != 0)
                        out << " CHG=" << a.formalCharge;
                    out << '\n';
                }
                out << "M  V30 END ATOM\nM  V30 BEGIN BOND\n";
                for (size_t i = 0; i < structure.Bonds().size(); i++) {
                    const Chem::StructBond &b = structure.Bonds()[i];
                    out << fmt::format("M  V30 {} {} {} {}\n", i + 1, ToMDL(b.order), b.a + 1, b.b + 1);
                }
                out << "M  V30 END BOND\nM  V30 END CTAB\nM  END\n";
                return;
            }
            out << fmt::format("{:3}{:3}  0  0  0  0  0  0  0  0999 V2000\n", structure.NoAtoms(),
                               structure.Bonds().size());
            std::vector<std::pair<size_t, int> > charges;
            for (size_t i = 0; i < structure.NoAtoms(); i++) {
                const Chem::StructAtom &a = structure.Atom(i);
                const Eigen::Vector3d p = a.position / ANGSTROM_2_BOHR;
                out << fmt::format("{:10.4f}{:10.4f}{:10.4f} {:<3} 0{:3}  0  0  0  0  0  0  0  0  0  0\n", p.x(),
                                   p.y(), p.z(), Chem::ZToSymbol(a.Z), CodeFromCharge(a.formalCharge));
                if (a.formalCharge != 0)
                    charges.emplace_back(i, a.formalCharge);
            }
            for (const Chem::StructBond &b: structure.Bonds())
                out << fmt::format("{:3}{:3}{:3}  0\n", b.a + 1, b.b + 1, ToMDL(b.order));
            for (size_t start = 0; start < charges.size(); start += 8) {
                const size_t count = std::min<size_t>(8, charges.size() - start);
                out << fmt::format("M  CHG{:3}", count);
                for (size_t k = start; k < start + count; k++)
                    out << fmt::format(" {:3} {:3}", charges[k].first + 1, charges[k].second);
                out << '\n';
            }
            out << "M  END\n";
        }
        //
        void ReadMol(std::istream &stream, const ReadContext &, ReadResult &result) {
            Text::LineReader reader(stream);
            result.structures.push_back(ReadMolBlock(reader));
        }
        //
        void ReadSDF(std::istream &stream, const ReadContext &, ReadResult &result) {
            Text::LineReader reader(stream);
            std::string line;
            //A record's first line is its title, which may be blank
            while (reader.Next(line)) {
                reader.PushBack(line);
                Chem::Structure structure = ReadMolBlock(reader);
                //The data items, to the end of the record; SCESS's CHARGE and MULTIPLICITY are kept
                bool ended = false;
                while (reader.Next(line)) {
                    if (line.starts_with("$$$$")) {
                        ended = true;
                        break;
                    }
                    if (!line.starts_with(">"))
                        continue;
                    const bool charge = line.find("<CHARGE>") != std::string::npos;
                    const bool multiplicity = line.find("<MULTIPLICITY>") != std::string::npos;
                    if (!charge && !multiplicity)
                        continue;
                    std::string value;
                    if (!reader.Next(value))
                        break;
                    if (const std::optional<long> v = Text::ParseInt(value)) {
                        if (charge)
                            structure.SetNetCharge((int) *v);
                        else
                            structure.SetMultiplicity((int) *v);
                    }
                }
                result.structures.push_back(std::move(structure));
                if (!ended)
                    break;
                //Skip blank lines between records
                while (reader.Next(line))
                    if (!Text::Trim(line).empty()) {
                        reader.PushBack(line);
                        break;
                    }
            }
        }
        //
        void WriteMol(std::ostream &out, const Chem::Structure &structure, const WriteOptions &) {
            WriteMolBlock(out, structure);
        }
        //
        void WriteSDF(std::ostream &out, const Chem::Structure &structure, const WriteOptions &) {
            WriteMolBlock(out, structure);
            if (structure.NetCharge() != structure.FormalChargeSum())
                out << ">  <CHARGE>\n" << structure.NetCharge() << "\n\n";
            if (structure.Multiplicity() > 0)
                out << ">  <MULTIPLICITY>\n" << structure.Multiplicity() << "\n\n";
            out << "$$$$\n";
        }
    }
    //
    //
    FileFormat Molfile() {
        return {"mol", "MDL Molfile", {"mol", "mdl"}, true, ReadMol, WriteMol};
    }
    //
    FileFormat SDF() {
        return {"sdf", "SD file", {"sdf", "sd"}, true, ReadSDF, WriteSDF};
    }
    //
    //
}
