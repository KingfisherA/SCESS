#include "ZMatrix.h"
//
#include <cmath>
#include <stdexcept>
#include <fmt/format.h>
//
#include "Text.h"
#include "Quantum/Structure/PeriodicTable.h"

//
//
namespace SCESS::IO::ZMatrix {
    //
    //
    using Eigen::Vector3d;
    namespace {
        constexpr double DEG = 3.14159265358979323846 / 180.0;
    }
    //
    //
    std::vector<Row> Parse(const std::vector<std::string> &lines, const std::vector<std::string> &variableLines) {
        std::map<std::string, double> variables;
        for (const std::string &raw: variableLines) {
            std::string line(Text::Trim(raw));
            for (char &c: line)
                if (c == '=' || c == ',')
                    c = ' ';
            const std::vector<std::string> tokens = Text::Split(line);
            if (tokens.empty() || Text::StartsWithIgnoreCase(tokens[0], "variables") ||
                Text::StartsWithIgnoreCase(tokens[0], "constants"))
                continue;
            if (tokens.size() < 2)
                throw std::runtime_error("The Z-matrix variable line \"" + raw + "\" has no value");
            const std::optional<double> value = Text::ParseDouble(tokens[1]);
            if (!value)
                throw std::runtime_error("The Z-matrix variable " + tokens[0] + " has the value \"" + tokens[1] +
                                         "\", which is not a number");
            variables[tokens[0]] = *value;
        }

        std::vector<Row> rows;
        std::map<std::string, int> labels;
        auto Value = [&](const std::string &token) {
            if (const std::optional<double> v = Text::ParseDouble(token))
                return *v;
            const bool negative = !token.empty() && token.front() == '-';
            const std::string name = negative || (!token.empty() && token.front() == '+') ? token.substr(1) : token;
            const auto it = variables.find(name);
            if (it == variables.end())
                throw std::runtime_error("The Z-matrix variable " + name + " is not defined");
            return negative ? -it->second : it->second;
        };
        auto Reference = [&](const std::string &token, size_t row) {
            int index;
            if (const std::optional<long> i = Text::ParseInt(token))
                index = (int) *i - 1;
            else {
                const auto it = labels.find(token);
                if (it == labels.end())
                    throw std::runtime_error("The Z-matrix refers to the atom " + token + ", which is not before it");
                index = it->second;
            }
            if (index < 0 || index >= (int) row)
                throw std::runtime_error("Atom " + std::to_string(row + 1) + " of the Z-matrix refers to atom " +
                                         token + ", which is not before it");
            return index;
        };
        for (const std::string &raw: lines) {
            std::string line(Text::Trim(raw));
            for (char &c: line)
                if (c == ',')
                    c = ' ';
            const std::vector<std::string> tokens = Text::Split(line);
            if (tokens.empty())
                continue;
            Row row;
            row.label = tokens[0];
            row.Z = Text::LabelToZ(tokens[0]);
            if (row.Z == 0)
                throw std::runtime_error("\"" + tokens[0] + "\" in the Z-matrix is not an element");
            const size_t index = rows.size();
            //"C x y z" or Gaussian's "C 0 x y z" are Cartesian
            const bool numbers = tokens.size() >= 4 && Text::ParseDouble(tokens[1]) && Text::ParseDouble(tokens[2])
                                 && Text::ParseDouble(tokens[3]);
            if ((tokens.size() == 4 && numbers) || (tokens.size() == 5 && Text::ParseInt(tokens[1]) &&
                                                    *Text::ParseInt(tokens[1]) <= 0 && Text::ParseDouble(tokens[4]))) {
                const size_t o = tokens.size() == 5 ? 2 : 1;
                row.cartesian = true;
                row.x = Value(tokens[o]);
                row.y = Value(tokens[o + 1]);
                row.z = Value(tokens[o + 2]);
            } else {
                const size_t expected = index == 0 ? 1 : index == 1 ? 3 : index == 2 ? 5 : 7;
                if (tokens.size() < expected)
                    throw std::runtime_error("Atom " + std::to_string(index + 1) + " of the Z-matrix (\"" + raw +
                                             "\") needs " + std::to_string(expected) + " entries");
                if (index >= 1) {
                    row.bondAtom = Reference(tokens[1], index);
                    row.distance = Value(tokens[2]);
                }
                if (index >= 2) {
                    row.angleAtom = Reference(tokens[3], index);
                    row.angle = Value(tokens[4]);
                }
                if (index >= 3) {
                    row.dihedralAtom = Reference(tokens[5], index);
                    row.dihedral = Value(tokens[6]);
                }
            }
            labels.try_emplace(tokens[0], (int) index);
            rows.push_back(std::move(row));
        }
        return rows;
    }
    //
    Chem::Structure ToStructure(const std::vector<Row> &rows) {
        std::vector<Vector3d> r(rows.size());
        for (size_t i = 0; i < rows.size(); i++) {
            const Row &row = rows[i];
            if (row.cartesian) {
                r[i] = {row.x, row.y, row.z};
                continue;
            }
            if (row.bondAtom < 0) {
                r[i] = Vector3d::Zero();
                continue;
            }
            const Vector3d &a = r[row.bondAtom];
            if (row.angleAtom < 0) {
                r[i] = a + Vector3d(0, 0, row.distance);
                continue;
            }
            const Vector3d &b = r[row.angleAtom];
            const double theta = row.angle * DEG;
            Vector3d ab = (b - a).normalized();
            if (row.dihedralAtom < 0) {
                //In the xz plane
                Vector3d perpendicular = Vector3d::UnitX() - Vector3d::UnitX().dot(ab) * ab;
                if (perpendicular.norm() < 1e-8)
                    perpendicular = Vector3d::UnitY() - Vector3d::UnitY().dot(ab) * ab;
                perpendicular.normalize();
                r[i] = a + row.distance * (std::cos(theta) * ab + std::sin(theta) * perpendicular);
                continue;
            }
            //The natural extension reference frame (Parsons et al., J. Comput. Chem. 26, 1063 (2005)) for
            //c-b-a-new with the dihedral new-a-b-c
            const Vector3d &c = r[row.dihedralAtom];
            const Vector3d along = -ab;
            Vector3d n = (b - c).cross(along);
            if (n.norm() < 1e-10)
                n = along.cross(std::abs(along.x()) < 0.9 ? Vector3d::UnitX() : Vector3d::UnitY());
            n.normalize();
            const Vector3d m = n.cross(along);
            const double phi = row.dihedral * DEG;
            r[i] = a + row.distance * (-std::cos(theta) * along + std::sin(theta) * std::cos(phi) * m +
                                       std::sin(theta) * std::sin(phi) * n);
        }
        Chem::Structure structure;
        for (size_t i = 0; i < rows.size(); i++)
            if (rows[i].Z > 0)
                structure.AddAtom(rows[i].Z, r[i] * ANGSTROM_2_BOHR);
        return structure;
    }
    //
    std::vector<Row> FromStructure(const Chem::Structure &structure) {
        const size_t n = structure.NoAtoms();
        std::vector<Vector3d> r(n);
        for (size_t i = 0; i < n; i++)
            r[i] = structure.Atom(i).position / ANGSTROM_2_BOHR;
        auto Angle = [&](size_t a, size_t b, size_t c) {
            const Vector3d u = r[a] - r[b], v = r[c] - r[b];
            return std::atan2(u.cross(v).norm(), u.dot(v)) / DEG;
        };
        auto Dihedral = [&](size_t a, size_t b, size_t c, size_t d) {
            const Vector3d b1 = r[b] - r[a], b2 = r[c] - r[b], b3 = r[d] - r[c];
            const Vector3d n1 = b1.cross(b2), n2 = b2.cross(b3);
            return std::atan2(b2.norm() * b1.dot(n2), n1.dot(n2)) / DEG;
        };
        //The earlier atoms, bonded ones first and then the closest
        auto Candidates = [&](size_t of, size_t before) {
            std::vector<size_t> list;
            for (size_t j = 0; j < before; j++)
                list.push_back(j);
            std::ranges::sort(list, [&](size_t x, size_t y) {
                const bool bx = structure.FindBond(of, x).has_value(), by = structure.FindBond(of, y).has_value();
                if (bx != by)
                    return bx;
                return (r[x] - r[of]).squaredNorm() < (r[y] - r[of]).squaredNorm();
            });
            return list;
        };
        //Not (nearly) collinear, so the angle defines a plane
        auto Usable = [&](size_t a, size_t b, size_t c) {
            const double t = Angle(a, b, c);
            return t > 5.0 && t < 175.0;
        };

        std::vector<Row> rows(n);
        for (size_t i = 0; i < n; i++) {
            Row &row = rows[i];
            row.Z = structure.Atom(i).Z;
            row.label = Chem::ZToSymbol(row.Z);
            if (i == 0)
                continue;
            const std::vector<size_t> bondChoices = Candidates(i, i);
            const size_t a = bondChoices.front();
            row.bondAtom = (int) a;
            row.distance = (r[i] - r[a]).norm();
            if (i == 1)
                continue;
            //The angle and dihedral references: near the bond atom, not collinear
            size_t b = SIZE_MAX;
            for (const size_t candidate: Candidates(a, i))
                if (candidate != a && (b == SIZE_MAX || Usable(i, a, candidate))) {
                    b = candidate;
                    if (Usable(i, a, candidate))
                        break;
                }
            row.angleAtom = (int) b;
            row.angle = Angle(i, a, b);
            if (i == 2)
                continue;
            size_t c = SIZE_MAX;
            for (const size_t candidate: Candidates(b, i))
                if (candidate != a && candidate != b && (c == SIZE_MAX || Usable(a, b, candidate))) {
                    c = candidate;
                    if (Usable(a, b, candidate))
                        break;
                }
            row.dihedralAtom = (int) c;
            row.dihedral = Dihedral(i, a, b, c);
        }
        return rows;
    }
    //
    std::string Format(const std::vector<Row> &rows, bool variables) {
        std::string out, values;
        for (size_t i = 0; i < rows.size(); i++) {
            const Row &row = rows[i];
            out += fmt::format("{:<3}", row.label);
            auto Entry = [&](int atom, double value, const char *prefix, int decimals) {
                out += fmt::format(" {:>3}", atom + 1);
                if (variables) {
                    const std::string name = fmt::format("{}{}", prefix, i + 1);
                    out += fmt::format(" {:<6}", name);
                    values += fmt::format("{:<6} = {:.{}f}\n", name, value, decimals);
                } else
                    out += fmt::format(" {:14.{}f}", value, decimals);
            };
            if (row.bondAtom >= 0)
                Entry(row.bondAtom, row.distance, "r", 8);
            if (row.angleAtom >= 0)
                Entry(row.angleAtom, row.angle, "a", 8);
            if (row.dihedralAtom >= 0)
                Entry(row.dihedralAtom, row.dihedral, "d", 8);
            out += '\n';
        }
        if (variables && !values.empty())
            out += "\n" + values;
        return out;
    }
    //
    //
}
