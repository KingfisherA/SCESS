#include "Density.h"
//
#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <unsupported/Eigen/CXX11/Tensor>
//
#include "Quantum/DFT/DFT.h"
#include "Quantum/HF/HF.h"
#include "Quantum/MCSCF/MCSCF.h"
#include "Quantum/Molecule.h"


//
//
namespace SCESS::Properties {
    //
    using namespace Eigen;
    //
    //
    NaturalOrbitals MakeNaturalOrbitals(const MatrixXd &P, const MatrixXd &S) {
        //S P S c = n S c gives the natural orbitals c (S-orthonormal) and occupations n
        const MatrixXd Psym = 0.5 * (P + P.transpose());
        const GeneralizedSelfAdjointEigenSolver<MatrixXd> solver(S * Psym * S, S);
        const Index n = S.rows();
        NaturalOrbitals natural{MatrixXd(n, n), VectorXd(n)};
        for (Index k = 0; k < n; k++) {
            natural.C.col(k) = solver.eigenvectors().col(n - 1 - k);
            natural.occupations(k) = solver.eigenvalues()(n - 1 - k);
        }
        return natural;
    }
    //
    double OneParticleDensity::Electrons(const MatrixXd &S) const {
        return total.cwiseProduct(S).sum();
    }
    //
    OneParticleDensity FromAO(std::string label, const MatrixXd &P, const MatrixXd &S, const MatrixXd *spinP) {
        OneParticleDensity density;
        density.label = std::move(label);
        density.total = 0.5 * (P + P.transpose());
        if (spinP)
            density.spin = 0.5 * (*spinP + spinP->transpose());
        density.natural = MakeNaturalOrbitals(density.total, S);
        return density;
    }
    //
    OneParticleDensity FromMO(std::string label, const MatrixXd &gammaMO, const MatrixXd &C, const MatrixXd &S,
                              const MatrixXd *spinGammaMO) {
        const auto Cg = C.leftCols(gammaMO.rows());
        const MatrixXd P = Cg * gammaMO * Cg.transpose();
        std::optional<MatrixXd> spinP;
        if (spinGammaMO)
            spinP = Cg * *spinGammaMO * Cg.transpose();
        OneParticleDensity density = FromAO(std::move(label), P, S, spinP ? &*spinP : nullptr);
        density.asymmetry = (gammaMO - gammaMO.transpose()).norm();
        return density;
    }
    //
    OneParticleDensity FromRHF(const HF::HF_Wfn &rhf, const MatrixXd &S, std::string label) {
        return FromAO(std::move(label), rhf.D_Alpha, S);
    }
    //
    OneParticleDensity FromUHF(const HF::HF_Wfn &uhf, const MatrixXd &S, std::string label) {
        const MatrixXd spin = uhf.D_Alpha - uhf.D_Beta;
        return FromAO(std::move(label), uhf.D_Alpha + uhf.D_Beta, S, &spin);
    }
    //
    OneParticleDensity FromKS(const DFT::KS_Wfn &ks, const MatrixXd &S, std::string label) {
        return FromAO(std::move(label), 2.0 * ks.D, S);
    }
    //
    OneParticleDensity FromCAS(const MCSCF::CAS_Wfn &cas, const MatrixXd &S, std::string label,
                               const MatrixXd *gammaActive) {
        const MCSCF::OrbitalPartition &p = cas.partition;
        const MatrixXd &active = gammaActive ? *gammaActive : cas.gamma;
        MatrixXd gamma = MatrixXd::Zero(p.nInactive + p.nActive, p.nInactive + p.nActive);
        gamma.topLeftCorner(p.nInactive, p.nInactive).diagonal().setConstant(2.0);
        gamma.bottomRightCorner(p.nActive, p.nActive) = active;
        return FromMO(std::move(label), gamma, cas.C, S);
    }
    //
    MatrixXd ToMO(const MatrixXd &P, const MatrixXd &C, const MatrixXd &S) {
        const MatrixXd SC = S * C;
        return SC.transpose() * P * SC;
    }
    //
    Vector3d DipoleMoment(const MatrixXd &P, const std::array<MatrixXd, 3> &mu, const Molecule &mol,
                          const Vector3d &origin) {
        Vector3d dipole = Vector3d::Zero();
        for (const Atom &atom: mol.GetAtoms())
            dipole += (double) atom.GetCharge() * (atom.GetPos() - origin);
        for (int x = 0; x < 3; x++)
            dipole(x) -= P.cwiseProduct(mu[(size_t) x]).sum();
        return dipole;
    }
    //
    //
}
