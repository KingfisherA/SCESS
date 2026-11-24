#pragma once
//
//Internals shared by CASCI.cpp and CASSCF.cpp
//
#include "MCSCF.h"

namespace SCESS::MCSCF::Detail {
    //
    //The active-space CI of an ActiveHamiltonian
    struct CISolution {
        bool converged = false;
        //Total energies (with E_core, without the spin penalty) and <S^2> of the roots, lowest first
        Eigen::VectorXd energies, spinSquared;
        Eigen::MatrixXd vectors;
        //The single root targeted (or the lowest of a state average)
        int target = 0;
        //Energy and spin-summed RDMs of the target, or the weighted averages over the states
        double energy = 0.0;
        double targetSpinSquared = 0.0;
        Eigen::MatrixXd gamma;
        TEITensor Gamma;
        std::vector<std::pair<double, std::string> > leadingDeterminants;
    };
    //
    //The number of roots to solve for: enough for the target (and its neighbour when tracking) or the averaged
    //states
    int NumRoots(const OrbitalPartition &partition, const CASOptions &options, bool tracking);
    //
    //Solves the CI; guess (optional) holds previous CI vectors for a warm start and previousTarget the previous
    //target vector, against which the target root is tracked (within one root of options.root) by overlap
    CISolution SolveCI(const ActiveHamiltonian &ham, const OrbitalPartition &partition, const CASOptions &options,
                       int nRoots, const Eigen::MatrixXd *guess, const Eigen::VectorXd *previousTarget,
                       const DH::Thread *thread);
    //
    //FI + FA over the molecular orbitals C, FA = J[D_active] - 1/2 K[D_active]
    Eigen::MatrixXd InactiveActiveFock(const Integrals::MolInts &mints, const Eigen::MatrixXd &C,
                                       const OrbitalPartition &partition, const ActiveHamiltonian &ham,
                                       const Eigen::MatrixXd &gamma, Eigen::MatrixXd *FI_MO = nullptr);
    //
    //Rotates C into the final orbitals: inactive and virtual canonical on FI + FA, active natural orbitals
    //(decreasing occupation). Returns the orbital energies through energies and the occupations through occupations.
    Eigen::MatrixXd Canonicalise(const Integrals::MolInts &mints, const Eigen::MatrixXd &C,
                                 const OrbitalPartition &partition, const ActiveHamiltonian &ham,
                                 const Eigen::MatrixXd &gamma, Eigen::VectorXd &energies,
                                 Eigen::VectorXd &occupations);
    //
    //Copies a CI solution into a wavefunction
    void Store(const CISolution &ci, CAS_Wfn &wfn);
    //
    //Prints the roots, the leading determinants and the natural occupations of wfn
    void PrintSummary(const CAS_Wfn &wfn, std::stringstream &console);
    //
    //
}
