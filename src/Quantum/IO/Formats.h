#pragma once
#include "MoleculeIO.h"

//The formats MoleculeIO registers, one function each (internal to Quantum/IO)
namespace SCESS::IO::FormatImpl {
    //
    //
    FileFormat XYZ();
    FileFormat Turbomole();
    FileFormat Molfile();
    FileFormat SDF();
    FileFormat PDB();
    FileFormat Mol2();
    FileFormat CML();
    FileFormat SMILES();
    FileFormat ZMatrixFormat();
    FileFormat GaussianInput();
    FileFormat GaussianOutput();
    FileFormat OrcaInput();
    FileFormat OrcaOutput();
    FileFormat QChemInput();
    FileFormat NWChemInput();
    //
    //Gives a structure read without bonds the bonds perceived from its distances, and stores it
    inline void AddPerceived(ReadResult &result, Chem::Structure structure) {
        structure.PerceiveBonds();
        result.structures.push_back(std::move(structure));
    }
    //
    //
}
