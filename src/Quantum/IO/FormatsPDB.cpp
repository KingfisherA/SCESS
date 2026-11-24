//Protein Data Bank files (wwPDB format 3.3): ATOM and HETATM records, CONECT bonds (repeated for multiple bonds, as
//Open Babel and RDKit write them) and MODEL ensembles
#include <map>
#include <ostream>
#include <set>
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
        //
        //The element of an ATOM or HETATM record: its element columns, or else its atom name
        int RecordElement(const std::string &line, bool hetero) {
            const std::string element(Text::Trim(Text::Columns(line, 76, 2)));
            if (!element.empty()) {
                if (element == "D" || element == "T")
                    return 1;
                if (const int Z = Chem::SymbolToZ(element))
                    return Z;
            }
            const std::string name(Text::Columns(line, 12, 4));
            if (name.empty())
                return 0;
            //A name starting in column 13 (after a space or digit) is of a one letter element
            if (name[0] == ' ' || std::isdigit((unsigned char) name[0])) {
                for (const char c: name.substr(1))
                    if (std::isalpha((unsigned char) c))
                        return Chem::SymbolToZ(std::string(1, c));
                return 0;
            }
            //Hydrogens of standard residues are named from column 12 too (e.g. HG21), so only het groups may have
            //two letter elements there (FE, CL)
            if (hetero && name.size() >= 2 && std::isalpha((unsigned char) name[1]))
                if (const int Z = Chem::SymbolToZ(name.substr(0, 2)))
                    return Z;
            return Chem::SymbolToZ(std::string(1, name[0]));
        }
        //
        //"2+", "1-" (or "+1")
        int RecordCharge(const std::string &line) {
            const std::string field(Text::Trim(Text::Columns(line, 78, 2)));
            if (field.size() != 2)
                return 0;
            const char digit = std::isdigit((unsigned char) field[0]) ? field[0] : field[1];
            const char sign = std::isdigit((unsigned char) field[0]) ? field[1] : field[0];
            if (!std::isdigit((unsigned char) digit) || (sign != '+' && sign != '-'))
                return 0;
            return (sign == '-' ? -1 : 1) * (digit - '0');
        }
        //
        struct Model {
            Chem::Structure structure;
            std::map<long, size_t> serials;
            //CONECT partners as listed, with repeats
            std::map<std::pair<size_t, size_t>, int> listed;
        };
        //
        void Finish(Model &model, ReadResult &result) {
            Chem::Structure &s = model.structure;
            if (s.Empty())
                return;
            bool hydrogens = false;
            for (const Chem::StructAtom &a: s.Atoms())
                hydrogens |= a.Z == 1;
            //Without hydrogens the valences cannot give the bond orders
            auto PerceivedConnectivity = [&](Chem::Structure &copy) {
                copy.PerceiveBonds();
                if (!hydrogens)
                    for (const Chem::StructBond &b: std::vector(copy.Bonds()))
                        copy.SetBond(b.a, b.b, Chem::BondOrder::Single);
            };
            if (model.listed.empty()) {
                PerceivedConnectivity(s);
                result.structures.push_back(std::move(s));
                return;
            }
            //CONECT bonds, each with the order of the times it is listed, and perceived bonds of the atoms without
            //CONECT records (usually the standard residues)
            std::set<size_t> connected;
            bool orders = false;
            std::map<std::pair<size_t, size_t>, int> bonds;
            for (const auto &[pair, count]: model.listed) {
                const std::pair<size_t, size_t> key = std::minmax(pair.first, pair.second);
                bonds[key] = std::max(bonds[key], std::min(count, 3));
                orders |= count > 1;
                connected.insert(pair.first);
                connected.insert(pair.second);
            }
            Chem::Structure perceived = s;
            PerceivedConnectivity(perceived);
            for (const Chem::StructBond &b: perceived.Bonds())
                if (!connected.contains(b.a) && !connected.contains(b.b))
                    bonds.try_emplace(std::minmax(b.a, b.b), 1);
            for (const auto &[key, order]: bonds)
                s.SetBond(key.first, key.second, (Chem::BondOrder) order);
            if (!orders && hydrogens)
                s.PerceiveBondOrders();
            result.structures.push_back(std::move(s));
        }
        //
        void ReadPDB(std::istream &stream, const ReadContext &, ReadResult &result) {
            Text::LineReader reader(stream);
            std::string line, title;
            Model model;
            bool altLocWarned = false;
            while (reader.Next(line)) {
                const std::string record(Text::Trim(Text::Columns(line, 0, 6)));
                if (record == "ATOM" || record == "HETATM") {
                    //Only the first alternate location of a disordered atom
                    const char altLoc = line.size() > 16 ? line[16] : ' ';
                    if (altLoc != ' ' && altLoc != 'A' && altLoc != '1') {
                        if (!altLocWarned)
                            result.warnings.emplace_back("Only the first alternate location of each atom is read");
                        altLocWarned = true;
                        continue;
                    }
                    const std::optional<double> x = Text::ParseDouble(Text::Columns(line, 30, 8));
                    const std::optional<double> y = Text::ParseDouble(Text::Columns(line, 38, 8));
                    const std::optional<double> z = Text::ParseDouble(Text::Columns(line, 46, 8));
                    if (!x || !y || !z)
                        reader.Fail("Malformed coordinates in an " + record + " record");
                    const int Z = RecordElement(line, record == "HETATM");
                    if (Z <= 0)
                        reader.Fail("The element of an " + record + " record is not known");
                    const size_t index = model.structure.AddAtom(Z, Eigen::Vector3d(*x, *y, *z) * ANGSTROM_2_BOHR,
                                                                 RecordCharge(line));
                    if (const std::optional<long> serial = Text::ParseInt(Text::Columns(line, 6, 5)))
                        model.serials[*serial] = index;
                } else if (record == "CONECT") {
                    const std::optional<long> from = Text::ParseInt(Text::Columns(line, 6, 5));
                    if (!from || !model.serials.contains(*from))
                        continue;
                    for (size_t column = 11; column < 31; column += 5) {
                        const std::optional<long> to = Text::ParseInt(Text::Columns(line, column, 5));
                        if (to && model.serials.contains(*to) && *to != *from)
                            model.listed[{model.serials[*from], model.serials[*to]}]++;
                    }
                } else if (record == "MODEL") {
                    Finish(model, result);
                    model = {};
                } else if (record == "ENDMDL") {
                    //CONECT records come after the last model, so keep the serials for them
                    Finish(model, result);
                    model.structure = {};
                    model.listed.clear();
                } else if ((record == "COMPND" || record == "TITLE") && title.empty()) {
                    title = std::string(Text::Trim(Text::Columns(line, 10, 70)));
                    if (title.starts_with("MOLECULE:"))
                        title = std::string(Text::Trim(title.substr(9)));
                } else if (record == "END")
                    break;
            }
            //CONECT records after ENDMDL (in a multi-model file) apply to the models already read: ignored then
            Finish(model, result);
            for (Chem::Structure &s: result.structures)
                if (s.Title().empty())
                    s.SetTitle(title);
        }
        //
        void WritePDB(std::ostream &out, const Chem::Structure &original, const WriteOptions &) {
            if (original.NoAtoms() > 99999)
                throw std::runtime_error("A PDB file holds at most 99999 atoms");
            Chem::Structure structure = original;
            structure.Kekulize();
            if (!structure.Title().empty())
                out << fmt::format("COMPND    {}\n", structure.Title().substr(0, 70));
            out << "AUTHOR    GENERATED BY SCESS\n";
            std::map<int, int> count;
            for (size_t i = 0; i < structure.NoAtoms(); i++) {
                const Chem::StructAtom &a = structure.Atom(i);
                const std::string &symbol = Chem::ZToSymbol(a.Z);
                const std::string label = Text::Lower(symbol).size() == 1
                                              ? fmt::format(" {:<3}", symbol + std::to_string(++count[a.Z]))
                                              : fmt::format("{:<4}", fmt::format("{}{}", symbol, ++count[a.Z]));
                std::string upper = symbol;
                for (char &c: upper)
                    c = (char) std::toupper((unsigned char) c);
                const std::string charge = a.formalCharge == 0
                                               ? "  "
                                               : fmt::format("{}{}", std::abs(a.formalCharge),
                                                             a.formalCharge > 0 ? '+' : '-');
                const Eigen::Vector3d p = a.position / ANGSTROM_2_BOHR;
                out << fmt::format("HETATM{:5} {:4} UNL A   1    {:8.3f}{:8.3f}{:8.3f}  1.00  0.00          {:>2}{}\n",
                                   i + 1, label.substr(0, 4), p.x(), p.y(), p.z(), upper, charge);
            }
            //Each partner once per unit of bond order
            for (size_t i = 0; i < structure.NoAtoms(); i++) {
                std::vector<size_t> partners;
                for (const Chem::StructBond &b: structure.Bonds())
                    if (b.a == i || b.b == i) {
                        const int repeat = b.order == Chem::BondOrder::Aromatic ? 1 : (int) b.order;
                        for (int r = 0; r < repeat; r++)
                            partners.push_back(b.Other(i));
                    }
                for (size_t start = 0; start < partners.size(); start += 4) {
                    out << fmt::format("CONECT{:5}", i + 1);
                    for (size_t k = start; k < std::min(start + 4, partners.size()); k++)
                        out << fmt::format("{:5}", partners[k] + 1);
                    out << '\n';
                }
            }
            out << "END\n";
        }
    }
    //
    //
    FileFormat PDB() {
        return {"pdb", "Protein Data Bank", {"pdb", "ent"}, true, ReadPDB, WritePDB};
    }
    //
    //
}
