//The inputs of Gaussian, ORCA, Q-Chem and NWChem, the outputs of Gaussian and ORCA, and Z-matrix files
#include <fstream>
#include <ostream>
#include <sstream>
#include <fmt/format.h>
//
#include "Formats.h"
#include "Text.h"
#include "ZMatrix.h"

//
//
namespace SCESS::IO::FormatImpl {
    //
    //
    namespace {
        //
        std::string Upper(std::string_view s) {
            std::string out(s);
            for (char &c: out)
                c = (char) std::toupper((unsigned char) c);
            return out;
        }
        //
        //Cartesian lines "Sym x y z" in angstrom
        std::string CartesianLines(const Chem::Structure &s, const char *indent = "") {
            std::string out;
            for (const Chem::StructAtom &a: s.Atoms()) {
                const Eigen::Vector3d p = a.position / ANGSTROM_2_BOHR;
                out += fmt::format("{}{:<2} {:16.10f} {:16.10f} {:16.10f}\n", indent, Chem::ZToSymbol(a.Z), p.x(),
                                   p.y(), p.z());
            }
            return out;
        }
        //
        //Charge and multiplicity from a line of two integers
        bool ChargeLine(std::string_view line, Chem::Structure &s) {
            const std::vector<std::string> tokens = Text::Split(line, true);
            if (tokens.size() < 2)
                return false;
            const std::optional<long> q = Text::ParseInt(tokens[0]), m = Text::ParseInt(tokens[1]);
            if (!q || !m)
                return false;
            s.SetNetCharge((int) *q);
            s.SetMultiplicity((int) *m);
            return true;
        }
        //
        //A structure from Z-matrix (or Cartesian) lines, keeping a charge and multiplicity already set
        Chem::Structure FromZMatrix(const std::vector<std::string> &lines, const std::vector<std::string> &variables,
                                    const Chem::Structure &header, double scale = 1.0) {
            Chem::Structure s = ZMatrix::ToStructure(ZMatrix::Parse(lines, variables));
            if (s.Empty())
                throw std::runtime_error("The molecule has no atoms");
            if (scale != 1.0)
                for (size_t a = 0; a < s.NoAtoms(); a++)
                    s.SetPosition(a, s.Atom(a).position * scale);
            s.SetNetCharge(header.NetCharge());
            s.SetMultiplicity(header.Multiplicity());
            s.SetTitle(header.Title());
            return s;
        }
        //
        // ---- Gaussian ----
        //
        //A Gaussian molecule specification line as plain Z-matrix input: the label without its fragment, atom type
        //and charge decorations, and only the coordinates of an ONIOM line
        std::string CleanGaussianLine(const std::string &line) {
            std::vector<std::string> tokens = Text::Split(line, true);
            if (tokens.empty())
                return line;
            std::string &label = tokens[0];
            label = label.substr(0, std::min(label.find('('), label.find('-', 1)));
            //"C 0 x y z ..." (a freeze code) or "C-CT--0.1 0 x y z H ..." (ONIOM)
            if (tokens.size() > 5 && (tokens[1] == "0" || tokens[1] == "-1") && Text::ParseDouble(tokens[2]) &&
                Text::ParseDouble(tokens[3]) && Text::ParseDouble(tokens[4]))
                tokens.resize(5);
            std::string out;
            for (const std::string &t: tokens)
                out += (out.empty() ? "" : " ") + t;
            return out;
        }
        //
        void ReadGaussianInput(std::istream &stream, const ReadContext &, ReadResult &result) {
            Text::LineReader reader(stream);
            std::string line, route;
            //Link 0 commands, then the route section to a blank line
            while (reader.Next(line)) {
                const std::string_view t = Text::Trim(line);
                if (t.empty() && route.empty())
                    continue;
                if (t.starts_with("%") && route.empty())
                    continue;
                if (t.empty())
                    break;
                if (route.empty() && !t.starts_with("#"))
                    reader.Fail("A Gaussian input's route section starts with #");
                route += " " + std::string(t);
            }
            const std::string lowerRoute = Text::Lower(route);
            const bool bohr = lowerRoute.find("units=au") != std::string::npos ||
                              lowerRoute.find("units=bohr") != std::string::npos ||
                              lowerRoute.find("units(au") != std::string::npos ||
                              lowerRoute.find("units(bohr") != std::string::npos;
            Chem::Structure header;
            //Geom=AllCheck and the like read the molecule from a checkpoint file
            if (lowerRoute.find("allcheck") != std::string::npos || lowerRoute.find("geom=check") !=
                std::string::npos || lowerRoute.find("geom(check") != std::string::npos)
                throw std::runtime_error("The input reads its molecule from a checkpoint file");
            std::string title;
            while (reader.Next(line) && !Text::Trim(line).empty())
                title += (title.empty() ? "" : " ") + std::string(Text::Trim(line));
            header.SetTitle(title);
            if (!reader.Next(line) || !ChargeLine(line, header))
                reader.Fail("Expected the charge and multiplicity");
            std::vector<std::string> molecule, variables;
            while (reader.Next(line) && !Text::Trim(line).empty())
                molecule.push_back(CleanGaussianLine(line));
            while (reader.Next(line) && !Text::Trim(line).empty())
                variables.push_back(line);
            //The section after the molecule is its variables only if it needs them (otherwise it may be a basis
            //set, ModRedundant input, ...)
            const double scale = bohr ? 1.0 / ANGSTROM_2_BOHR : 1.0;
            Chem::Structure structure;
            try {
                structure = FromZMatrix(molecule, {}, header, scale);
            } catch (const std::runtime_error &) {
                structure = FromZMatrix(molecule, variables, header, scale);
            }
            AddPerceived(result, std::move(structure));
        }
        //
        void WriteGaussianInput(std::ostream &out, const Chem::Structure &s, const WriteOptions &options) {
            out << fmt::format("#p {}/{}\n\n{}\n\n{} {}\n", options.method, options.basis,
                               s.Title().empty() ? "Molecule from SCESS" : s.Title(), s.NetCharge(),
                               EffectiveMultiplicity(s));
            out << CartesianLines(s) << "\n\n";
        }
        //
        //The last "Standard orientation" (else "Input orientation") of a Gaussian log
        void ReadGaussianOutput(std::istream &stream, const ReadContext &, ReadResult &result) {
            Text::LineReader reader(stream);
            std::string line;
            std::optional<Chem::Structure> standard, input;
            Chem::Structure header;
            while (reader.Next(line)) {
                if (line.find("Charge =") != std::string::npos && line.find("Multiplicity =") != std::string::npos) {
                    const std::vector<std::string> t = Text::Split(line);
                    for (size_t i = 0; i + 2 < t.size(); i++) {
                        if (t[i] == "Charge" && t[i + 1] == "=")
                            header.SetNetCharge((int) Text::ParseInt(t[i + 2]).value_or(0));
                        if (t[i] == "Multiplicity" && t[i + 1] == "=")
                            header.SetMultiplicity((int) Text::ParseInt(t[i + 2]).value_or(0));
                    }
                    continue;
                }
                const bool isStandard = line.find("Standard orientation:") != std::string::npos;
                const bool isInput = line.find("Input orientation:") != std::string::npos ||
                                     line.find("Z-Matrix orientation:") != std::string::npos;
                if (!isStandard && !isInput)
                    continue;
                //Dashes, two heading lines, dashes, then the atoms to the next dashes
                for (int i = 0; i < 4; i++)
                    reader.Require("the orientation table");
                Chem::Structure s;
                while (reader.Next(line) && !Text::Trim(line).starts_with("---")) {
                    const std::vector<std::string> t = Text::Split(line);
                    if (t.size() < 5)
                        reader.Fail("Malformed orientation table");
                    const size_t o = t.size() >= 6 ? 3 : 2;
                    const std::optional<long> Z = Text::ParseInt(t[1]);
                    const std::optional<double> x = Text::ParseDouble(t[o]), y = Text::ParseDouble(t[o + 1]),
                            z = Text::ParseDouble(t[o + 2]);
                    if (!Z || !x || !y || !z)
                        reader.Fail("Malformed orientation table");
                    //Dummy atoms are -1 and ghosts 0
                    if (*Z >= 1)
                        s.AddAtom((int) *Z, Eigen::Vector3d(*x, *y, *z) * ANGSTROM_2_BOHR);
                }
                (isStandard ? standard : input) = std::move(s);
            }
            std::optional<Chem::Structure> &chosen = standard ? standard : input;
            if (!chosen)
                throw std::runtime_error("The Gaussian output has no geometry");
            chosen->SetNetCharge(header.NetCharge());
            chosen->SetMultiplicity(header.Multiplicity());
            AddPerceived(result, std::move(*chosen));
        }
        //
        // ---- ORCA ----
        //
        //ORCA's internal coordinates "Sym a b c R A D" with 1-based references (0 for none)
        std::vector<ZMatrix::Row> OrcaInternal(const std::vector<std::string> &lines) {
            std::vector<ZMatrix::Row> rows;
            for (const std::string &line: lines) {
                const std::vector<std::string> t = Text::Split(line);
                if (t.empty())
                    continue;
                if (t.size() < 7)
                    throw std::runtime_error("An ORCA internal coordinate line needs 7 entries: " + line);
                ZMatrix::Row row;
                row.label = t[0];
                row.Z = Text::LabelToZ(t[0]);
                if (row.Z == 0)
                    throw std::runtime_error("\"" + t[0] + "\" is not an element");
                const int refs[3] = {
                    (int) Text::ParseInt(t[1]).value_or(0) - 1, (int) Text::ParseInt(t[2]).value_or(0) - 1,
                    (int) Text::ParseInt(t[3]).value_or(0) - 1
                };
                const size_t i = rows.size();
                row.bondAtom = i >= 1 ? refs[0] : -1;
                row.angleAtom = i >= 2 ? refs[1] : -1;
                row.dihedralAtom = i >= 3 ? refs[2] : -1;
                for (const int r: {row.bondAtom, row.angleAtom, row.dihedralAtom})
                    if (r >= (int) i)
                        throw std::runtime_error("An ORCA internal coordinate refers to a later atom: " + line);
                if ((i >= 1 && row.bondAtom < 0) || (i >= 2 && row.angleAtom < 0) || (i >= 3 && row.dihedralAtom <
                                                                                       0))
                    throw std::runtime_error("An ORCA internal coordinate line lacks a reference: " + line);
                row.distance = Text::ParseDouble(t[4]).value_or(0.0);
                row.angle = Text::ParseDouble(t[5]).value_or(0.0);
                row.dihedral = Text::ParseDouble(t[6]).value_or(0.0);
                rows.push_back(std::move(row));
            }
            return rows;
        }
        //
        //"Sym x y z ..." lines, without ghost atoms (Sym:)
        std::vector<std::string> OrcaCartesian(const std::vector<std::string> &lines) {
            std::vector<std::string> out;
            for (const std::string &line: lines) {
                const std::vector<std::string> t = Text::Split(line);
                if (t.empty() || t[0].ends_with(":"))
                    continue;
                if (t.size() < 4)
                    throw std::runtime_error("An ORCA coordinate line needs a symbol and three coordinates: " + line);
                std::string label = t[0].substr(0, t[0].find('('));
                out.push_back(label + " " + t[1] + " " + t[2] + " " + t[3]);
            }
            return out;
        }
        //
        void ReadOrcaInput(std::istream &stream, const ReadContext &context, ReadResult &result) {
            Text::LineReader reader(stream);
            std::string line;
            bool bohr = false;
            while (reader.Next(line)) {
                std::string_view t = Text::Trim(line);
                if (t.starts_with("!")) {
                    const std::string lower = Text::Lower(t);
                    bohr |= lower.find("bohrs") != std::string::npos;
                    continue;
                }
                const double scale = bohr ? 1.0 / ANGSTROM_2_BOHR : 1.0;
                if (t.starts_with("*")) {
                    //"* xyz 0 1", "*xyz 0 1", "* int 0 1", "* gzmt 0 1", "* xyzfile 0 1 file.xyz"
                    std::string spec(t.substr(1));
                    const std::vector<std::string> tokens = Text::Split(spec);
                    if (tokens.size() < 3)
                        reader.Fail("Expected \"* type charge multiplicity\"");
                    const std::string type = Text::Lower(tokens[0]);
                    Chem::Structure header;
                    if (!ChargeLine(tokens[1] + " " + tokens[2], header))
                        reader.Fail("Malformed charge and multiplicity");
                    if (type == "xyzfile" || type == "gzmtfile") {
                        if (tokens.size() < 4)
                            reader.Fail("xyzfile needs a file name");
                        const std::filesystem::path path = context.directory / tokens[3];
                        ReadResult inner = Read(path);
                        for (Chem::Structure &s: inner.structures) {
                            s.SetNetCharge(header.NetCharge());
                            s.SetMultiplicity(header.Multiplicity());
                        }
                        result.structures = std::move(inner.structures);
                        return;
                    }
                    std::vector<std::string> body;
                    while (reader.Next(line) && !Text::Trim(line).starts_with("*"))
                        body.push_back(line);
                    if (type == "xyz")
                        AddPerceived(result, FromZMatrix(OrcaCartesian(body), {}, header, scale));
                    else if (type == "int" || type == "internal") {
                        Chem::Structure s = ZMatrix::ToStructure(OrcaInternal(body));
                        s.SetNetCharge(header.NetCharge());
                        s.SetMultiplicity(header.Multiplicity());
                        AddPerceived(result, std::move(s));
                    } else if (type == "gzmt") {
                        std::vector<std::string> rows, variables;
                        bool inVariables = false;
                        for (const std::string &b: body) {
                            if (Text::Trim(b).empty()) {
                                inVariables = !rows.empty();
                                continue;
                            }
                            (inVariables ? variables : rows).push_back(b);
                        }
                        AddPerceived(result, FromZMatrix(rows, variables, header));
                    } else
                        reader.Fail("Unknown ORCA coordinate type " + tokens[0]);
                    return;
                }
                //%coords ... coords ... end ... end
                if (Text::StartsWithIgnoreCase(t, "%coords")) {
                    Chem::Structure header;
                    std::string ctype = "xyz";
                    bool angstrom = !bohr;
                    std::vector<std::string> body;
                    while (reader.Next(line)) {
                        const std::vector<std::string> tokens = Text::Split(line);
                        if (tokens.empty())
                            continue;
                        const std::string key = Text::Lower(tokens[0]);
                        if (key == "end")
                            break;
                        if (key == "ctyp" && tokens.size() > 1)
                            ctype = Text::Lower(tokens[1]);
                        else if (key == "charge" && tokens.size() > 1)
                            header.SetNetCharge((int) Text::ParseInt(tokens[1]).value_or(0));
                        else if (key == "mult" && tokens.size() > 1)
                            header.SetMultiplicity((int) Text::ParseInt(tokens[1]).value_or(0));
                        else if (key == "units" && tokens.size() > 1)
                            angstrom = !Text::StartsWithIgnoreCase(tokens[1], "bohr");
                        else if (key == "coords") {
                            while (reader.Next(line) && Text::Lower(Text::Trim(line)) != "end")
                                body.push_back(line);
                        }
                    }
                    const double s = angstrom ? 1.0 : 1.0 / ANGSTROM_2_BOHR;
                    if (ctype == "internal") {
                        Chem::Structure structure = ZMatrix::ToStructure(OrcaInternal(body));
                        structure.SetNetCharge(header.NetCharge());
                        structure.SetMultiplicity(header.Multiplicity());
                        AddPerceived(result, std::move(structure));
                    } else
                        AddPerceived(result, FromZMatrix(OrcaCartesian(body), {}, header, s));
                    return;
                }
            }
            throw std::runtime_error("The ORCA input has no coordinates (* xyz ... *)");
        }
        //
        void WriteOrcaInput(std::ostream &out, const Chem::Structure &s, const WriteOptions &options) {
            if (!s.Title().empty())
                out << "# " << s.Title() << '\n';
            out << fmt::format("! {} {}\n\n* xyz {} {}\n", options.method, options.basis, s.NetCharge(),
                               EffectiveMultiplicity(s));
            out << CartesianLines(s, "  ") << "*\n";
        }
        //
        //The last "CARTESIAN COORDINATES (ANGSTROEM)" of an ORCA output
        void ReadOrcaOutput(std::istream &stream, const ReadContext &, ReadResult &result) {
            Text::LineReader reader(stream);
            std::string line;
            std::optional<Chem::Structure> last;
            Chem::Structure header;
            while (reader.Next(line)) {
                const std::string_view t = Text::Trim(line);
                if ((t.starts_with("Total Charge") || t.starts_with("Multiplicity")) &&
                    t.find("....") != std::string_view::npos) {
                    const std::vector<std::string> tokens = Text::Split(t);
                    if (const std::optional<long> v = Text::ParseInt(tokens.back())) {
                        if (t.starts_with("Total Charge"))
                            header.SetNetCharge((int) *v);
                        else
                            header.SetMultiplicity((int) *v);
                    }
                    continue;
                }
                if (t != "CARTESIAN COORDINATES (ANGSTROEM)")
                    continue;
                reader.Require("the coordinates");
                Chem::Structure s;
                while (reader.Next(line) && !Text::Trim(line).empty()) {
                    const std::vector<std::string> tokens = Text::Split(line);
                    if (tokens.size() < 4)
                        reader.Fail("Malformed ORCA coordinates");
                    const int Z = Text::LabelToZ(tokens[0]);
                    const std::optional<double> x = Text::ParseDouble(tokens[1]), y = Text::ParseDouble(tokens[2]),
                            z = Text::ParseDouble(tokens[3]);
                    if (!x || !y || !z || Z == 0)
                        reader.Fail("Malformed ORCA coordinates");
                    if (Z > 0)
                        s.AddAtom(Z, Eigen::Vector3d(*x, *y, *z) * ANGSTROM_2_BOHR);
                }
                last = std::move(s);
            }
            if (!last)
                throw std::runtime_error("The ORCA output has no geometry");
            last->SetNetCharge(header.NetCharge());
            last->SetMultiplicity(header.Multiplicity());
            AddPerceived(result, std::move(*last));
        }
        //
        // ---- Q-Chem ----
        //
        void ReadQChem(std::istream &stream, const ReadContext &, ReadResult &result) {
            Text::LineReader reader(stream);
            std::string line;
            bool bohr = false, found = false;
            Chem::Structure header;
            std::vector<std::string> molecule, variables;
            std::string section;
            while (reader.Next(line)) {
                const std::string_view t = Text::Trim(line);
                if (t.starts_with("$")) {
                    section = Text::Lower(t.substr(1));
                    if (section == "end")
                        section.clear();
                    continue;
                }
                if (section == "molecule" && !found) {
                    if (t.empty())
                        continue;
                    if (Text::EqualsIgnoreCase(t, "read"))
                        throw std::runtime_error("The Q-Chem input reads its molecule from the previous job");
                    if (!ChargeLine(t, header))
                        reader.Fail("Expected the charge and multiplicity");
                    //The atoms, then (for a Z-matrix) its variables after a blank line
                    bool inVariables = false;
                    while (reader.Next(line) && !Text::Trim(line).starts_with("$")) {
                        if (Text::Trim(line).empty())
                            inVariables = !molecule.empty();
                        else
                            (inVariables ? variables : molecule).push_back(line);
                    }
                    reader.PushBack(line);
                    found = true;
                } else if (section == "rem") {
                    const std::vector<std::string> tokens = Text::Split(t);
                    if (tokens.size() >= 2 && Text::EqualsIgnoreCase(tokens[0], "input_bohr"))
                        bohr = Text::EqualsIgnoreCase(tokens[1], "true") || tokens[1] == "1";
                }
            }
            if (!found)
                throw std::runtime_error("The Q-Chem input has no $molecule section");
            AddPerceived(result, FromZMatrix(molecule, variables, header, bohr ? 1.0 / ANGSTROM_2_BOHR : 1.0));
        }
        //
        void WriteQChem(std::ostream &out, const Chem::Structure &s, const WriteOptions &options) {
            if (!s.Title().empty())
                out << "$comment\n" << s.Title() << "\n$end\n\n";
            out << fmt::format("$molecule\n{} {}\n", s.NetCharge(), EffectiveMultiplicity(s));
            out << CartesianLines(s) << "$end\n\n";
            out << fmt::format("$rem\n   METHOD   {}\n   BASIS    {}\n$end\n", options.method, options.basis);
        }
        //
        // ---- NWChem ----
        //
        void ReadNWChem(std::istream &stream, const ReadContext &, ReadResult &result) {
            Text::LineReader reader(stream);
            std::string line;
            Chem::Structure s;
            bool found = false;
            std::optional<int> charge, multiplicity;
            static const char *SPINS[] = {
                "singlet", "doublet", "triplet", "quartet", "quintet", "sextet", "septet", "octet"
            };
            while (reader.Next(line)) {
                const std::string_view t = Text::Trim(line);
                const std::vector<std::string> tokens = Text::Split(t);
                if (tokens.empty() || tokens[0].starts_with("#"))
                    continue;
                const std::string key = Text::Lower(tokens[0]);
                if (key == "charge" && tokens.size() > 1)
                    charge = (int) Text::ParseInt(tokens[1]).value_or(0);
                else if (key == "mult" && tokens.size() > 1)
                    multiplicity = (int) Text::ParseInt(tokens[1]).value_or(0);
                else if (key == "nopen" && tokens.size() > 1)
                    multiplicity = (int) Text::ParseInt(tokens[1]).value_or(0) + 1;
                else if (key == "title" && tokens.size() > 1) {
                    std::string title(Text::Trim(t.substr(5)));
                    if (title.size() >= 2 && title.front() == '"' && title.back() == '"')
                        title = title.substr(1, title.size() - 2);
                    s.SetTitle(title);
                } else if (key == "geometry" && !found) {
                    double scale = ANGSTROM_2_BOHR;
                    for (size_t i = 1; i + 1 < tokens.size(); i++)
                        if (Text::EqualsIgnoreCase(tokens[i], "units")) {
                            const std::string unit = Text::Lower(tokens[i + 1]);
                            if (unit == "au" || unit == "a.u." || unit == "bohr" || unit == "atomic")
                                scale = 1.0;
                            else if (unit == "nm" || unit == "nanometers")
                                scale = 10.0 * ANGSTROM_2_BOHR;
                            else if (unit == "pm" || unit == "picometers")
                                scale = 0.01 * ANGSTROM_2_BOHR;
                        }
                    while (reader.Next(line)) {
                        const std::vector<std::string> g = Text::Split(line);
                        if (g.empty())
                            continue;
                        const std::string first = Text::Lower(g[0]);
                        if (first == "end")
                            break;
                        if (first == "zmatrix" || first == "zcoord")
                            reader.Fail("NWChem Z-matrix geometries are not supported");
                        if (first == "symmetry" || first == "system" || first == "load" || first == "print" ||
                            first == "noprint")
                            continue;
                        if (g.size() < 4)
                            reader.Fail("An NWChem geometry line needs a tag and three coordinates");
                        const int Z = Text::LabelToZ(g[0]);
                        const std::optional<double> x = Text::ParseDouble(g[1]), y = Text::ParseDouble(g[2]),
                                z = Text::ParseDouble(g[3]);
                        if (Z == 0 || !x || !y || !z)
                            reader.Fail("Malformed NWChem geometry line");
                        //Bq (ghost) and X (dummy) centres are not atoms
                        if (Z > 0 && !Text::StartsWithIgnoreCase(g[0], "bq"))
                            s.AddAtom(Z, Eigen::Vector3d(*x, *y, *z) * scale);
                    }
                    found = true;
                } else
                    for (int m = 0; m < 8; m++)
                        if (key == SPINS[m])
                            multiplicity = m + 1;
            }
            if (!found)
                throw std::runtime_error("The NWChem input has no geometry block");
            if (charge)
                s.SetNetCharge(*charge);
            if (multiplicity)
                s.SetMultiplicity(*multiplicity);
            AddPerceived(result, std::move(s));
        }
        //
        void WriteNWChem(std::ostream &out, const Chem::Structure &s, const WriteOptions &options) {
            const std::string method = Upper(options.method);
            const int multiplicity = EffectiveMultiplicity(s);
            out << fmt::format("title \"{}\"\n\nstart molecule\n\ncharge {}\n\ngeometry units angstroms\n",
                               s.Title().empty() ? "Molecule from SCESS" : s.Title(), s.NetCharge());
            out << CartesianLines(s, "  ") << "end\n\n";
            out << fmt::format("basis\n  * library {}\nend\n\n", options.basis);
            const bool hf = method == "HF" || method == "RHF" || method == "UHF" || method == "ROHF";
            const bool correlated = method == "MP2" || method == "CCSD" || method == "CCSD(T)";
            if (hf || correlated) {
                out << fmt::format("scf\n  nopen {}\n{}end\n\n", multiplicity - 1,
                                   method == "UHF" ? "  uhf\n" : method == "ROHF" ? "  rohf\n" : "");
                out << fmt::format("task {} energy\n", hf ? "scf" : Text::Lower(method));
            } else {
                out << fmt::format("dft\n  xc {}\n  mult {}\nend\n\ntask dft energy\n", Text::Lower(method),
                                   multiplicity);
            }
        }
        //
        // ---- Z-matrix files ----
        //
        void ReadZMatrix(std::istream &stream, const ReadContext &context, ReadResult &result) {
            std::ostringstream buffer;
            buffer << stream.rdbuf();
            const std::string text = buffer.str();
            //Open Babel's .gzmat files are Gaussian inputs
            const std::string_view start = Text::Trim(text);
            if (start.starts_with("#") || start.starts_with("%")) {
                std::istringstream in(text);
                ReadGaussianInput(in, context, result);
                return;
            }
            std::istringstream in(text);
            Text::LineReader reader(in);
            std::string line;
            std::vector<std::string> rows, variables;
            bool inVariables = false;
            while (reader.Next(line)) {
                if (Text::Trim(line).empty()) {
                    inVariables = !rows.empty();
                    continue;
                }
                (inVariables ? variables : rows).push_back(line);
            }
            AddPerceived(result, FromZMatrix(rows, variables, {}));
        }
        //
        void WriteZMatrix(std::ostream &out, const Chem::Structure &s, const WriteOptions &) {
            out << ZMatrix::Format(ZMatrix::FromStructure(s), true);
        }
    }
    //
    //
    FileFormat ZMatrixFormat() {
        return {"zmat", "Z-matrix", {"zmat", "gzmat", "zmt"}, false, ReadZMatrix, WriteZMatrix};
    }
    FileFormat GaussianInput() {
        return {"gaussian", "Gaussian input", {"gjf", "com", "gau"}, false, ReadGaussianInput, WriteGaussianInput};
    }
    FileFormat GaussianOutput() {
        return {"gaussian-log", "Gaussian output", {"log"}, false, ReadGaussianOutput, nullptr};
    }
    FileFormat OrcaInput() {
        return {"orca", "ORCA input", {"inp"}, false, ReadOrcaInput, WriteOrcaInput};
    }
    FileFormat OrcaOutput() {
        return {"orca-out", "ORCA output", {"out"}, false, ReadOrcaOutput, nullptr};
    }
    FileFormat QChemInput() {
        return {"qchem", "Q-Chem input", {"qcin", "in"}, false, ReadQChem, WriteQChem};
    }
    FileFormat NWChemInput() {
        return {"nwchem", "NWChem input", {"nw", "nwi"}, false, ReadNWChem, WriteNWChem};
    }
    //
    //
}
