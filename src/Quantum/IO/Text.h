#pragma once
#include <cctype>
#include <charconv>
#include <cstdlib>
#include <istream>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>
//
#include "Quantum/Structure/PeriodicTable.h"

//Helpers shared by the file format readers and writers
namespace SCESS::IO::Text {
    //
    //
    inline std::string_view Trim(std::string_view s) {
        while (!s.empty() && std::isspace((unsigned char) s.front()))
            s.remove_prefix(1);
        while (!s.empty() && std::isspace((unsigned char) s.back()))
            s.remove_suffix(1);
        return s;
    }
    //
    inline std::string Lower(std::string_view s) {
        std::string out(s);
        for (char &c: out)
            c = (char) std::tolower((unsigned char) c);
        return out;
    }
    //
    inline bool StartsWithIgnoreCase(std::string_view s, std::string_view prefix) {
        if (s.size() < prefix.size())
            return false;
        for (size_t i = 0; i < prefix.size(); i++)
            if (std::tolower((unsigned char) s[i]) != std::tolower((unsigned char) prefix[i]))
                return false;
        return true;
    }
    //
    inline bool EqualsIgnoreCase(std::string_view a, std::string_view b) {
        return a.size() == b.size() && StartsWithIgnoreCase(a, b);
    }
    //
    //Whitespace (and, optionally, comma) separated tokens
    inline std::vector<std::string> Split(std::string_view s, bool commas = false) {
        std::vector<std::string> tokens;
        std::string current;
        for (const char c: s) {
            if (std::isspace((unsigned char) c) || (commas && c == ',')) {
                if (!current.empty())
                    tokens.push_back(std::move(current));
                current.clear();
            } else
                current += c;
        }
        if (!current.empty())
            tokens.push_back(std::move(current));
        return tokens;
    }
    //
    //A number, accepting Fortran's D exponents (1.0D-03)
    inline std::optional<double> ParseDouble(std::string_view s) {
        s = Trim(s);
        if (s.empty())
            return std::nullopt;
        std::string text(s);
        for (char &c: text)
            if (c == 'd' || c == 'D')
                c = 'e';
        char *end = nullptr;
        const double value = std::strtod(text.c_str(), &end);
        if (end != text.c_str() + text.size())
            return std::nullopt;
        return value;
    }
    //
    inline std::optional<long> ParseInt(std::string_view s) {
        s = Trim(s);
        if (!s.empty() && s.front() == '+')
            s.remove_prefix(1);
        long value = 0;
        const auto [ptr, ec] = std::from_chars(s.data(), s.data() + s.size(), value);
        if (ec != std::errc() || ptr != s.data() + s.size() || s.empty())
            return std::nullopt;
        return value;
    }
    //
    //Columns [start, start + length) of a fixed format line (empty past its end)
    inline std::string_view Columns(std::string_view line, size_t start, size_t length) {
        if (start >= line.size())
            return {};
        return line.substr(start, std::min(length, line.size() - start));
    }
    //
    //The element of an atom label as programs write them: a symbol ("Cl"), an atomic number ("17"), or a symbol
    //followed by a number or decoration ("Cl12", "C_a", "H-CT", "C(Fragment=1)"); 0 if none. Dummy atoms ("X",
    //"Xx", "Bq", "Gh") are -1.
    inline int LabelToZ(std::string_view label) {
        label = Trim(label);
        if (label.empty())
            return 0;
        if (std::isdigit((unsigned char) label.front())) {
            const std::optional<long> Z = ParseInt(label);
            return Z && *Z >= 0 && *Z <= Chem::MAX_ATOMIC_NUMBER ? (int) *Z : 0;
        }
        size_t letters = 0;
        while (letters < label.size() && std::isalpha((unsigned char) label[letters]))
            letters++;
        const std::string_view alpha = label.substr(0, letters);
        if (EqualsIgnoreCase(alpha, "X") || EqualsIgnoreCase(alpha, "Xx") || EqualsIgnoreCase(alpha, "Bq") ||
            EqualsIgnoreCase(alpha, "Gh") || EqualsIgnoreCase(alpha, "Du"))
            return -1;
        //A two letter symbol, unless only the first letter is (e.g. "HA" in a PDB name is H)
        if (alpha.size() >= 2)
            if (const int Z = Chem::SymbolToZ(alpha.substr(0, 2)); Z > 0 &&
                                                                   !std::isupper((unsigned char) alpha[1]))
                return Z;
        if (alpha.size() >= 2 && alpha.size() <= 2)
            if (const int Z = Chem::SymbolToZ(alpha); Z > 0)
                return Z;
        if (!alpha.empty())
            return Chem::SymbolToZ(alpha.substr(0, 1));
        return 0;
    }
    //
    //Reads lines, keeping the line number for error messages
    class LineReader {
    public:
        explicit LineReader(std::istream &stream) : mStream(stream) {
        }

        bool Next(std::string &line) {
            if (mPushedBack) {
                line = std::move(mBack);
                mPushedBack = false;
                mLine++;
                return true;
            }
            if (!std::getline(mStream, line))
                return false;
            if (!line.empty() && line.back() == '\r')
                line.pop_back();
            mLine++;
            return true;
        }
        //The next line, or throws
        std::string Require(const char *what) {
            std::string line;
            if (!Next(line))
                throw std::runtime_error(std::string("The file ends before ") + what);
            return line;
        }
        void PushBack(std::string line) {
            mBack = std::move(line);
            mPushedBack = true;
            mLine--;
        }
        [[nodiscard]] size_t LineNumber() const { return mLine; }
        [[noreturn]] void Fail(const std::string &message) const {
            throw std::runtime_error(message + " (line " + std::to_string(mLine) + ")");
        }

    private:
        std::istream &mStream;
        size_t mLine = 0;
        std::string mBack;
        bool mPushedBack = false;
    };
    //
    //
}
