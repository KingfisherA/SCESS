#include "Elements.h"
//
#include <fstream>
#include <map>
#include <mutex>
#include <unordered_map>
#include <nlohmann/json.hpp>
//
#include "Quantum/Molecule.h"
#include "Resources/AssetFolder.h"

namespace SCESS::Viewer::Elements {
    namespace {
        struct Style {
            glm::vec3 colour;
            //Bondi van der Waals radius in angstrom
            double vdw;
        };

        //Jmol colours
        const std::unordered_map<std::string_view, Style> STYLES = {
            {"H", {{1.000f, 1.000f, 1.000f}, 1.20}},
            {"He", {{0.851f, 1.000f, 1.000f}, 1.40}},
            {"Li", {{0.800f, 0.502f, 1.000f}, 1.82}},
            {"Be", {{0.761f, 1.000f, 0.000f}, 1.53}},
            {"B", {{1.000f, 0.710f, 0.710f}, 1.92}},
            {"C", {{0.565f, 0.565f, 0.565f}, 1.70}},
            {"N", {{0.188f, 0.314f, 0.973f}, 1.55}},
            {"O", {{1.000f, 0.051f, 0.051f}, 1.52}},
            {"F", {{0.565f, 0.878f, 0.314f}, 1.47}},
            {"Ne", {{0.702f, 0.890f, 0.961f}, 1.54}},
            {"Na", {{0.671f, 0.361f, 0.949f}, 2.27}},
            {"Mg", {{0.541f, 1.000f, 0.000f}, 1.73}},
            {"Al", {{0.749f, 0.651f, 0.651f}, 1.84}},
            {"Si", {{0.941f, 0.784f, 0.627f}, 2.10}},
            {"P", {{1.000f, 0.502f, 0.000f}, 1.80}},
            {"S", {{1.000f, 1.000f, 0.188f}, 1.80}},
            {"Cl", {{0.122f, 0.941f, 0.122f}, 1.75}},
            {"Ar", {{0.502f, 0.820f, 0.890f}, 1.88}},
            {"K", {{0.561f, 0.251f, 0.831f}, 2.75}},
            {"Ca", {{0.239f, 1.000f, 0.000f}, 2.31}},
            {"Br", {{0.651f, 0.161f, 0.161f}, 1.85}},
            {"Kr", {{0.361f, 0.722f, 0.820f}, 2.02}},
            {"Ag", {{0.753f, 0.753f, 0.753f}, 1.72}},
            {"Xe", {{0.259f, 0.620f, 0.690f}, 2.16}},
            {"I", {{0.580f, 0.000f, 0.580f}, 1.98}},
        };

        constexpr double PM_2_BOHR = 0.01 * ANGSTROM_2_BOHR;

        //Numbers in the periodic table data are sometimes strings ("-" when unknown) or lists
        double ReadNumber(const nlohmann::json &value, double fallback) {
            if (value.is_number())
                return value.get<double>();
            if (value.is_array() && !value.empty() && value[0].is_number())
                return value[0].get<double>();
            return fallback;
        }

        std::map<std::string, Element, std::less<> > LoadElements() {
            std::map<std::string, Element, std::less<> > elements;
            std::ifstream in(Res::AssetsFolder::Get().GetResourcePath("Data/Periodic Table Data.json").string());
            if (!in.is_open())
                return elements;

            nlohmann::json data;
            try {
                data = nlohmann::json::parse(in);
            } catch (const std::exception &) {
                return elements;
            }

            for (const nlohmann::json &entry: data) {
                Element e;
                e.symbol = entry.value("Symbol", "");
                if (e.symbol.empty())
                    continue;
                e.name = entry.value("Name", e.symbol);
                e.atomicNumber = entry.value("Atomic_Number", 0);
                e.atomicWeight = ReadNumber(entry.value("Atomic_Weight", nlohmann::json()), 0.0);
                const double covalentPm = ReadNumber(entry.value("Covalent_Radius", nlohmann::json()), 0.0);
                if (covalentPm > 0.0)
                    e.covalentRadius = covalentPm * PM_2_BOHR;
                if (const auto it = STYLES.find(e.symbol); it != STYLES.end()) {
                    e.colour = it->second.colour;
                    e.vdwRadius = it->second.vdw * ANGSTROM_2_BOHR;
                }
                elements.emplace(e.symbol, std::move(e));
            }
            return elements;
        }

        const std::map<std::string, Element, std::less<> > &AllElements() {
            static const std::map<std::string, Element, std::less<> > elements = LoadElements();
            return elements;
        }
    }

    const Element &Get(std::string_view symbol) {
        const auto &elements = AllElements();
        if (const auto it = elements.find(symbol); it != elements.end())
            return it->second;

        //Unknown symbols (or missing data) get a placeholder made once per symbol
        static std::mutex mutex;
        static std::map<std::string, Element, std::less<> > placeholders;
        std::lock_guard lock(mutex);
        auto [it, inserted] = placeholders.try_emplace(std::string(symbol));
        if (inserted) {
            it->second.symbol = symbol;
            it->second.name = symbol;
            if (const auto style = STYLES.find(symbol); style != STYLES.end()) {
                it->second.colour = style->second.colour;
                it->second.vdwRadius = style->second.vdw * ANGSTROM_2_BOHR;
            }
        }
        return it->second;
    }

    std::vector<BondPair> FindBonds(const Molecule &molecule) {
        std::vector<BondPair> bonds;
        const auto &atoms = molecule.GetAtoms();
        for (size_t i = 0; i < atoms.size(); i++)
            for (size_t j = i + 1; j < atoms.size(); j++) {
                const double maxLength = 1.15 * (Get(atoms[i].GetAtomSymbol()).covalentRadius +
                                                 Get(atoms[j].GetAtomSymbol()).covalentRadius);
                if ((atoms[i].GetPos() - atoms[j].GetPos()).norm() < maxLength)
                    bonds.push_back({i, j});
            }
        return bonds;
    }

    std::string Formula(const Molecule &molecule) {
        std::map<std::string, int> counts;
        for (const Atom &a: molecule.GetAtoms())
            counts[a.GetAtomSymbol()]++;

        std::string formula;
        auto Append = [&formula](const std::string &symbol, int count) {
            formula += symbol;
            if (count > 1)
                formula += std::to_string(count);
        };
        //Hill system: carbon then hydrogen first when there is carbon, then alphabetical
        if (counts.contains("C")) {
            Append("C", counts["C"]);
            counts.erase("C");
            if (counts.contains("H")) {
                Append("H", counts["H"]);
                counts.erase("H");
            }
        }
        for (const auto &[symbol, count]: counts)
            Append(symbol, count);
        return formula;
    }

    double MolecularWeight(const Molecule &molecule) {
        double weight = 0.0;
        for (const Atom &a: molecule.GetAtoms())
            weight += Get(a.GetAtomSymbol()).atomicWeight;
        return weight;
    }
}
