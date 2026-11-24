#pragma once

//
//
namespace SCESS::Tests {
//
//
void ProfileMolInts();
void TestMolecularInts();
void TestDFT();
void TestCoupledCluster();
void TestCCSD_T();
void TestFullCI();
void TestFCIQMC();
void TestCCQMC();
void TestHelium();
void TestF12Integrals();
void TestMP2_F12_Optimise();
void TestMP2_F12_Fixed();
void TestCCQMC_MP2_F12();
// void TestUHF();
//
void TestTensorEinsum();
//
// Run the deterministic methods against reference energies without user
// interaction. Returns the number of failures.
int RunRegressionTests();
// The UFF force field and minimiser against RDKit (part of the regression
// tests; "SCESS test uff" runs them alone). Returns the number of failures.
int RunForceFieldTests();
// CASCI and CASSCF against PySCF and internal identities (part of the
// regression tests; "SCESS test cas" runs them alone). Returns the number of
// failures.
int RunMCSCFTests();
// The DHF QED potentials against exact results, the published tables and
// regression values (part of the regression tests; "SCESS test qed" runs them
// alone). Returns the number of failures.
int RunQEDTests();
// The molecule editor's structures, hydrogens and fragments (part of the
// regression tests; "SCESS test structure" runs them alone). Returns the
// number of failures.
int RunStructureTests();
// Every molecule file format against files written by RDKit, and written then
// read back ("SCESS test io" runs them alone). Returns the number of failures.
int RunFileFormatTests();
//
//
} // namespace SCESS::Tests
