#include "MoleculeIO.h"
//
#include <algorithm>
#include <fstream>
#include <sstream>
//
#include "Formats.h"
#include "Text.h"

//
//
namespace SCESS::IO {
    //
    //
    std::span<const FileFormat> Formats() {
        static const std::vector<FileFormat> FORMATS = {
            FormatImpl::XYZ(), FormatImpl::Molfile(), FormatImpl::SDF(), FormatImpl::PDB(), FormatImpl::Mol2(), FormatImpl::CML(),
            FormatImpl::SMILES(), FormatImpl::ZMatrixFormat(), FormatImpl::GaussianInput(), FormatImpl::GaussianOutput(),
            FormatImpl::OrcaInput(), FormatImpl::OrcaOutput(), FormatImpl::QChemInput(), FormatImpl::NWChemInput(),
            FormatImpl::Turbomole(),
        };
        return FORMATS;
    }
    //
    const FileFormat *FindFormat(std::string_view idOrExtension) {
        std::string key = Text::Lower(Text::Trim(idOrExtension));
        if (key.starts_with("."))
            key.erase(0, 1);
        for (const FileFormat &f: Formats())
            if (f.id == key)
                return &f;
        for (const FileFormat &f: Formats())
            for (const std::string &e: f.extensions)
                if (e == key)
                    return &f;
        return nullptr;
    }
    //
    namespace {
        //The start of a file, for telling apart the programs that share extensions
        std::string Head(const std::filesystem::path &path, size_t bytes = 1 << 16) {
            std::ifstream in(path, std::ios::binary);
            std::string head(bytes, '\0');
            in.read(head.data(), (std::streamsize) bytes);
            head.resize((size_t) std::max<std::streamsize>(0, in.gcount()));
            return head;
        }
        //
        bool HasLineStarting(const std::string &text, std::string_view prefix) {
            std::istringstream in(text);
            std::string line;
            while (std::getline(in, line))
                if (Text::StartsWithIgnoreCase(Text::Trim(line), prefix))
                    return true;
            return false;
        }
    }
    //
    const FileFormat *DetectFormat(const std::filesystem::path &path) {
        const std::string name = Text::Lower(path.filename().string());
        if (name == "coord")
            return FindFormat("turbomole");
        std::string extension = Text::Lower(path.extension().string());
        if (extension.starts_with("."))
            extension.erase(0, 1);
        if (extension == "out" || extension == "log") {
            const std::string head = Head(path);
            if (head.find("Gaussian, Inc.") != std::string::npos || head.find("Entering Gaussian System") !=
                std::string::npos || head.find("Entering Link 1") != std::string::npos)
                return FindFormat("gaussian-log");
            if (head.find("O   R   C   A") != std::string::npos)
                return FindFormat("orca-out");
            return extension == "log" ? FindFormat("gaussian-log") : FindFormat("orca-out");
        }
        if (extension == "in") {
            const std::string head = Head(path);
            if (HasLineStarting(head, "$molecule"))
                return FindFormat("qchem");
            if (HasLineStarting(head, "geometry"))
                return FindFormat("nwchem");
            if (HasLineStarting(head, "* xyz") || HasLineStarting(head, "*xyz") || HasLineStarting(head, "!"))
                return FindFormat("orca");
            return FindFormat("qchem");
        }
        if (extension == "inp") {
            const std::string head = Head(path);
            if (HasLineStarting(head, "$molecule"))
                return FindFormat("qchem");
            if (HasLineStarting(head, "$data") || HasLineStarting(head, "$contrl"))
                return nullptr;
            return FindFormat("orca");
        }
        if (extension.empty())
            return nullptr;
        return FindFormat(extension);
    }
    //
    bool IsReadable(const std::filesystem::path &path) {
        std::string extension = Text::Lower(path.extension().string());
        if (extension.starts_with("."))
            extension.erase(0, 1);
        if (Text::Lower(path.filename().string()) == "coord")
            return true;
        if (extension.empty())
            return false;
        const FileFormat *format = FindFormat(extension);
        return format && format->CanRead();
    }
    //
    ReadResult ReadString(const std::string &text, const FileFormat &format, const ReadContext &context) {
        if (!format.CanRead())
            throw std::runtime_error(format.name + " files cannot be read");
        std::istringstream in(text);
        ReadResult result;
        format.read(in, context, result);
        if (result.structures.empty())
            throw std::runtime_error("No molecule was found in the " + format.name + " file");
        return result;
    }
    //
    ReadResult Read(const std::filesystem::path &path, const FileFormat *format) {
        if (!format)
            format = DetectFormat(path);
        if (!format)
            throw std::runtime_error("The format of \"" + path.filename().string() + "\" is not known (from its "
                                     "extension \"" + path.extension().string() + "\")");
        if (!format->CanRead())
            throw std::runtime_error(format->name + " files cannot be read");
        std::ifstream in(path);
        if (!in)
            throw std::runtime_error("Cannot open \"" + path.string() + "\"");
        ReadResult result;
        try {
            format->read(in, {path.parent_path()}, result);
        } catch (const std::runtime_error &e) {
            throw std::runtime_error("Reading the " + format->name + " file \"" + path.filename().string() +
                                     "\": " + e.what());
        }
        if (result.structures.empty())
            throw std::runtime_error("No molecule was found in \"" + path.filename().string() + "\"");
        for (Chem::Structure &s: result.structures)
            if (s.Title().empty())
                s.SetTitle(path.stem().string());
        return result;
    }
    //
    std::string WriteString(const Chem::Structure &structure, const FileFormat &format, const WriteOptions &options) {
        if (!format.CanWrite())
            throw std::runtime_error(format.name + " files cannot be written");
        std::ostringstream out;
        format.write(out, structure, options);
        return out.str();
    }
    //
    void Write(const std::filesystem::path &path, const Chem::Structure &structure, const FileFormat *format,
               const WriteOptions &options) {
        if (!format)
            format = DetectFormat(path);
        //.out and .log are only read
        if (!format || !format->CanWrite())
            format = FindFormat(path.extension().string());
        if (!format)
            throw std::runtime_error("The format to write \"" + path.filename().string() + "\" in is not known "
                                     "(from its extension \"" + path.extension().string() + "\")");
        const std::string text = WriteString(structure, *format, options);
        std::ofstream out(path, std::ios::binary);
        if (!out)
            throw std::runtime_error("Cannot write \"" + path.string() + "\"");
        out << text;
        if (!out)
            throw std::runtime_error("Writing \"" + path.string() + "\" failed");
    }
    //
    std::string DialogFilterList(bool forWriting, bool all) {
        std::vector<std::string> groups, seen;
        std::string everything;
        for (const FileFormat &f: Formats()) {
            if (forWriting ? !f.CanWrite() : !f.CanRead())
                continue;
            std::string group;
            for (const std::string &e: f.extensions) {
                //Turbomole's coord is a file name, not an extension
                if (e == "coord")
                    continue;
                group += (group.empty() ? "" : ",") + e;
                if (std::ranges::find(seen, e) == seen.end()) {
                    seen.push_back(e);
                    everything += (everything.empty() ? "" : ",") + e;
                }
            }
            if (!group.empty())
                groups.push_back(group);
        }
        std::string list = all ? everything : "";
        for (const std::string &g: groups)
            list += (list.empty() ? "" : ";") + g;
        return list;
    }
    //
    int EffectiveMultiplicity(const Chem::Structure &structure) {
        if (structure.Multiplicity() > 0)
            return structure.Multiplicity();
        long electrons = -structure.NetCharge();
        for (const Chem::StructAtom &a: structure.Atoms())
            electrons += a.Z;
        return electrons > 0 && electrons % 2 ? 2 : 1;
    }
    //
    //
}
