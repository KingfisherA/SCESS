#pragma once
#include <filesystem>
#include <functional>
#include <iosfwd>
#include <span>
#include <string>
#include <string_view>
#include <vector>
//
#include "Quantum/Structure/Structure.h"

//Reading and writing molecules in the common chemistry file formats: XYZ, MDL Molfile and SD files, PDB, Tripos
//MOL2, CML, SMILES, Z-matrices, the inputs of Gaussian, ORCA, Q-Chem and NWChem, the outputs of Gaussian and ORCA
//and Turbomole coord files. Formats with bonds keep them; for the others the bonds are perceived from the distances.
namespace SCESS::IO {
    //
    //
    struct ReadContext {
        //For files that refer to others (ORCA's xyzfile)
        std::filesystem::path directory;
    };
    //
    struct ReadResult {
        //Every molecule in the file: an SD file's records, an XYZ file's frames, a PDB file's models
        std::vector<Chem::Structure> structures;
        //Things read but not kept (e.g. SMILES stereochemistry)
        std::vector<std::string> warnings;
    };
    //
    //For writing the inputs of quantum chemistry programs
    struct WriteOptions {
        std::string method = "HF";
        std::string basis = "STO-3G";
    };
    //
    struct FileFormat {
        std::string id;
        std::string name;
        //Lowercase without the dot; the first is the one written
        std::vector<std::string> extensions;
        //Whether the bonds are stored (otherwise they are perceived on reading)
        bool storesBonds = false;
        //Throw std::runtime_error for a malformed file
        std::function<void(std::istream &, const ReadContext &, ReadResult &)> read;
        std::function<void(std::ostream &, const Chem::Structure &, const WriteOptions &)> write;

        [[nodiscard]] bool CanRead() const { return (bool) read; }
        [[nodiscard]] bool CanWrite() const { return (bool) write; }
    };
    //
    //
    std::span<const FileFormat> Formats();
    //The format with this id or extension (case insensitive, with or without the dot), or nullptr
    const FileFormat *FindFormat(std::string_view idOrExtension);
    //The format of a file from its name, looking at the contents for the extensions several programs use (.out,
    //.log, .inp, .in); nullptr if unknown
    const FileFormat *DetectFormat(const std::filesystem::path &path);
    //Whether a path has the extension of a readable format
    bool IsReadable(const std::filesystem::path &path);
    //
    /**
     * Reads every molecule in a file
     * @param format The format, or nullptr to detect it
     * @throws std::runtime_error if the file cannot be read or holds no molecule
     */
    ReadResult Read(const std::filesystem::path &path, const FileFormat *format = nullptr);
    ReadResult ReadString(const std::string &text, const FileFormat &format, const ReadContext &context = {});
    //
    //Writes a molecule (the format from the extension when nullptr); throws std::runtime_error on failure
    void Write(const std::filesystem::path &path, const Chem::Structure &structure, const FileFormat *format = nullptr,
               const WriteOptions &options = {});
    std::string WriteString(const Chem::Structure &structure, const FileFormat &format,
                            const WriteOptions &options = {});
    //
    //A native file dialog filter list ("xyz;mol,sdf;..."): every readable (or writable) extension first when
    //`all`, then one group per format
    std::string DialogFilterList(bool forWriting, bool all = true);
    //
    //The multiplicity a structure has (its own, or the lowest for its electrons)
    int EffectiveMultiplicity(const Chem::Structure &structure);
    //
    //
}
