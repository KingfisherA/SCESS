#pragma once
#include <span>
#include <string>
#include <vector>
//
#include "Structure.h"

//The molecule editor's library of groups to attach to an atom (methyl, phenyl, carboxyl, ...) or place on their own
namespace SCESS::Chem {
    //
    //
    struct Fragment {
        std::string name;
        //The whole group capped with a hydrogen where it attaches (e.g. methane for methyl)
        Structure structure;
        //The atom that bonds to the parent, and the hydrogen it replaces
        size_t anchor = 0, leaving = 0;
    };
    //
    //The built-in fragments
    std::span<const Fragment> FragmentLibrary();
    //The fragment with this name (case insensitive), or nullptr
    const Fragment *FindFragment(std::string_view name);
    //
    /**
     * Bonds a fragment to an atom: a terminal hydrogen of the atom becomes the fragment's anchor (or the anchor goes
     * in the atom's best free direction), the fragment points away from the atom and is turned about the new bond
     * to keep its atoms furthest from the rest of the structure. Every existing index is kept.
     * @return The indices of the fragment's atoms in the structure, anchor first
     */
    std::vector<size_t> AttachFragment(Structure &structure, size_t atom, const Fragment &fragment);
    //
    //Adds the whole fragment (with the hydrogen it would replace) centred at a point (bohr); returns its atoms
    std::vector<size_t> PlaceFragment(Structure &structure, const Fragment &fragment, const Eigen::Vector3d &centre);
    //
    //
}
