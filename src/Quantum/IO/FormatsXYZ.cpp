//XYZ (with the extended XYZ charge and multiplicity in the comment line) and Turbomole coord files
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
        //key=value pairs of an extended XYZ comment line that SCESS uses
        void ReadComment(const std::string &comment, Chem::Structure &structure) {
            std::string title;
            for (const std::string &token: Text::Split(comment)) {
                const size_t eq = token.find('=');
                if (eq != std::string::npos) {
                    const std::string key = Text::Lower(token.substr(0, eq));
                    const std::optional<long> value = Text::ParseInt(token.substr(eq + 1));
                    if (value && (key == "charge" || key == "q")) {
                        structure.SetNetCharge((int) *value);
                        continue;
                    }
                    if (value && (key == "multiplicity" || key == "mult" || key == "spin_multiplicity")) {
                        structure.SetMultiplicity((int) *value);
                        continue;
                    }
                    //Other extended XYZ properties (Lattice=, Properties=, energy=) are not part of the title
                    if (key == "properties" || key == "lattice" || key == "pbc")
                        continue;
                }
                title += (title.empty() ? "" : " ") + token;
            }
            structure.SetTitle(title);
        }
        //
        //"Symbol x y z" (angstrom); the symbol may be an atomic number or a label like C1
        bool ReadAtom(const std::string &line, Chem::Structure &structure, Text::LineReader &reader) {
            const std::vector<std::string> tokens = Text::Split(line);
            if (tokens.empty())
                return false;
            if (tokens.size() < 4)
                reader.Fail("An atom needs a symbol and three coordinates");
            const int Z = Text::LabelToZ(tokens[0]);
            if (Z <= 0)
                reader.Fail("Unknown element \"" + tokens[0] + "\"");
            const std::optional<double> x = Text::ParseDouble(tokens[1]), y = Text::ParseDouble(tokens[2]),
                    z = Text::ParseDouble(tokens[3]);
            if (!x || !y || !z)
                reader.Fail("Malformed coordinates");
            structure.AddAtom(Z, Eigen::Vector3d(*x, *y, *z) * ANGSTROM_2_BOHR);
            return true;
        }
        //
        void ReadXYZ(std::istream &stream, const ReadContext &, ReadResult &result) {
            Text::LineReader reader(stream);
            std::string line;
            while (reader.Next(line)) {
                if (Text::Trim(line).empty())
                    continue;
                const std::optional<long> count = Text::ParseInt(Text::Trim(line));
                Chem::Structure structure;
                ReadComment(reader.Require("the comment line"), structure);
                if (!count) {
                    //No atom count (as Molecule::LoadFromXYZ allowed): every following line is an atom
                    while (reader.Next(line))
                        ReadAtom(line, structure, reader);
                } else {
                    if (*count < 0)
                        reader.Fail("A negative number of atoms");
                    for (long i = 0; i < *count; i++)
                        if (!ReadAtom(reader.Require("every atom is given"), structure, reader))
                            reader.Fail("A blank line where an atom was expected");
                }
                AddPerceived(result, std::move(structure));
            }
        }
        //
        void WriteXYZ(std::ostream &out, const Chem::Structure &structure, const WriteOptions &) {
            std::string comment = structure.Title();
            if (structure.NetCharge() != 0 || structure.Multiplicity() > 0)
                comment += fmt::format("{}charge={} multiplicity={}", comment.empty() ? "" : " ",
                                       structure.NetCharge(), EffectiveMultiplicity(structure));
            out << structure.NoAtoms() << '\n' << comment << '\n';
            for (const Chem::StructAtom &a: structure.Atoms()) {
                const Eigen::Vector3d p = a.position / ANGSTROM_2_BOHR;
                out << fmt::format("{:<2} {:16.10f} {:16.10f} {:16.10f}\n", Chem::ZToSymbol(a.Z), p.x(), p.y(),
                                   p.z());
            }
        }
        //
        //$coord with "x y z element [f]" in bohr, ending at the next $ group
        void ReadTurbomole(std::istream &stream, const ReadContext &, ReadResult &result) {
            Text::LineReader reader(stream);
            std::string line;
            bool inCoord = false;
            double scale = 1.0;
            Chem::Structure structure;
            while (reader.Next(line)) {
                const std::string_view trimmed = Text::Trim(line);
                if (trimmed.starts_with("$")) {
                    if (inCoord)
                        break;
                    if (Text::StartsWithIgnoreCase(trimmed, "$coord")) {
                        inCoord = true;
                        //"$coord natoms=3" or "$coord 1.0" (a scale) or "$coord angs"
                        if (trimmed.find("angs") != std::string_view::npos)
                            scale = ANGSTROM_2_BOHR;
                    }
                    continue;
                }
                if (!inCoord || trimmed.empty() || trimmed.starts_with("#"))
                    continue;
                const std::vector<std::string> tokens = Text::Split(trimmed);
                if (tokens.size() < 4)
                    reader.Fail("A coord line needs three coordinates and an element");
                const int Z = Text::LabelToZ(tokens[3]);
                const std::optional<double> x = Text::ParseDouble(tokens[0]), y = Text::ParseDouble(tokens[1]),
                        z = Text::ParseDouble(tokens[2]);
                if (Z <= 0 || !x || !y || !z)
                    reader.Fail("Malformed coord line");
                structure.AddAtom(Z, Eigen::Vector3d(*x, *y, *z) * scale);
            }
            if (!inCoord)
                throw std::runtime_error("The file has no $coord group");
            AddPerceived(result, std::move(structure));
        }
        //
        void WriteTurbomole(std::ostream &out, const Chem::Structure &structure, const WriteOptions &) {
            out << "$coord\n";
            for (const Chem::StructAtom &a: structure.Atoms())
                out << fmt::format("{:20.14f} {:20.14f} {:20.14f}  {}\n", a.position.x(), a.position.y(),
                                   a.position.z(), Text::Lower(Chem::ZToSymbol(a.Z)));
            out << "$end\n";
        }
    }
    //
    //
    FileFormat XYZ() {
        return {"xyz", "XYZ", {"xyz"}, false, ReadXYZ, WriteXYZ};
    }
    //
    FileFormat Turbomole() {
        return {"turbomole", "Turbomole coord", {"coord", "tmol"}, false, ReadTurbomole, WriteTurbomole};
    }
    //
    //
}
