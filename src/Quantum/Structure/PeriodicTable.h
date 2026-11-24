#pragma once
#include <span>
#include <string>
#include <string_view>

//The elements' symbols, covalent radii and usual valences, for building and reading molecules
namespace SCESS::Chem {
    //
    //
    constexpr int MAX_ATOMIC_NUMBER = 118;
    //
    //The atomic number of an element symbol, ignoring case ("CL", "cl" and "Cl" are chlorine), or 0 if there is
    //no such element
    int SymbolToZ(std::string_view symbol);
    //
    //The symbol of an element, e.g. "Cl"; throws std::out_of_range unless 1 <= Z <= 118
    const std::string &ZToSymbol(int Z);
    //
    //The covalent radius in angstrom (Cordero et al., Dalton Trans. 2832 (2008), sp3 for carbon and low spin for
    //Mn, Fe and Co; 1.6 for the elements beyond curium)
    double CovalentRadius(int Z);
    //
    //The usual numbers of bonds (counting multiplicity) of a neutral atom, lowest first, e.g. {3, 5} for N; empty for
    //elements (the transition metals, lanthanides and actinides) without a usual valence
    std::span<const int> DefaultValences(int Z);
    //
    //Group (1-18) and period (1-7) of the periodic table; the lanthanides and actinides are in group 3
    int Group(int Z);
    int Period(int Z);
    //
    //The valences of an atom with a formal charge: those of the isoelectronic neighbour of a p block atom (N+ bonds
    //like C, O- like F, C+ like B), otherwise those of the neutral atom
    std::span<const int> ChargedValences(int Z, int formalCharge);
    //
    //
}
