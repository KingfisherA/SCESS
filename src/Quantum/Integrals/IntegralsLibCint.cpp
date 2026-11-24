#include <Quantum/Q_PCH.h>
#include <libint2.hpp>
#include <fmt/format.h>
//
#include "IntegralsLibCint.h"
#include "Quantum/Basis/BasisSet.h"
#include "Quantum/Molecule.h"
#include "Tensor/TensorParallel.h"
#include "Dahlia/Tools/Threading.h"
#include "Utilities/Profiler.h"
//
//libcint declares its functions without C linkage guards. It is included last because of its atm() and bas() macros,
//which are removed straight away.
extern "C" {
#include <cint_funcs.h>
}
#undef atm
#undef bas

//The installed cint.h only declares this for C (it uses C99 complex) and with kappa and l swapped: this is the
//signature of the definition in libcint's src/cart2sph.c. std::complex<double> has the layout of double complex.
extern "C" void CINTc2s_ket_spinor_sf1(std::complex<double> *gspa, std::complex<double> *gspb, double *gcart,
                                       FINT lds, FINT ldc, FINT nctr, FINT kappa, FINT l);

//
//
namespace SCESS::Integrals::LibCint {
    //
    //
    using namespace Eigen;
    //
    //
    namespace {
        //Mass number of the most abundant isotope of each element (index Z), as pyscf.data.elements.ISOTOPE_MAIN
        constexpr int MAIN_ISOTOPE_MASS[] = {
            0, 1, 4, 7, 9, 11, 12, 14, 16, 19, 20, 23, 24, 27, 28, 31, 32, 35, 40, 39, 40, 45, 48, 51, 52, 55, 56,
            59, 58, 63, 64, 69, 74, 75, 80, 79, 84, 85, 88, 89, 90, 93, 98, 98, 102, 103, 106, 107, 114, 115, 120,
            121, 130, 127, 132, 133, 138, 139, 140, 141, 144, 145, 152, 153, 158, 159, 162, 162, 168, 169, 174, 175,
            180, 181, 184, 187, 192, 193, 195, 197, 202, 205, 208, 209, 209, 210, 222
        };
        //
        //int_0^inf r^n exp(-a r^2) dr
        double GaussianIntegral(int n, double a) {
            const double n1 = (n + 1) * 0.5;
            return std::tgamma(n1) / (2.0 * std::pow(a, n1));
        }
        //
        //The coefficients of a contraction normalised in libcint's convention: libcint multiplies each primitive
        //r^l exp(-a r^2) by its radial normalisation and needs sum_ij c_i c_j <r^l e_i|r^l e_j>_radial = 1. Libint2's
        //primitive normalisation differs from this only by a factor depending on l, so renormalising its
        //coefficients gives libcint's.
        std::vector<double> NormaliseContraction(int l, const std::vector<double> &alpha,
                                                 const std::vector<double> &coeffs) {
            double norm = 0.0;
            for (size_t i = 0; i < alpha.size(); i++)
                for (size_t j = 0; j < alpha.size(); j++)
                    norm += coeffs[i] * coeffs[j] * GaussianIntegral(2 * l + 2, alpha[i] + alpha[j]);
            std::vector<double> result(coeffs);
            for (double &c: result)
                c /= std::sqrt(norm);
            return result;
        }
        //
        //RAII ownership of a libcint optimiser
        class Optimiser {
        public:
            Optimiser(CINTOptimizerFunction *init, const CintBasis &basis) {
                if (init)
                    init(&mOpt, const_cast<int *>(basis.atm.data()), basis.nAtoms,
                         const_cast<int *>(basis.bas.data()), basis.nShells, const_cast<double *>(basis.env.data()));
            }
            ~Optimiser() {
                if (mOpt)
                    CINTdel_optimizer(&mOpt);
            }
            Optimiser(const Optimiser &) = delete;
            Optimiser &operator=(const Optimiser &) = delete;

            [[nodiscard]] CINTOpt *Get() const { return mOpt; }

        private:
            CINTOpt *mOpt = nullptr;
        };
        //
        //Calls a libcint integral function on a pair or quartet of shells, writing a column-major complex block
        CACHE_SIZE_T Compute(CINTIntegralFunction *fn, const CintBasis &basis, int *shells, Complex *out,
                             CINTOpt *opt) {
            return fn(reinterpret_cast<double *>(out), nullptr, shells, const_cast<int *>(basis.atm.data()),
                      basis.nAtoms, const_cast<int *>(basis.bas.data()), basis.nShells,
                      const_cast<double *>(basis.env.data()), opt, nullptr);
        }
    }
    //
    //
    int CintBasis::AngularMomentum(int shell) const {
        return bas[BAS_SLOTS * shell + ANG_OF];
    }

    int CintBasis::AtomCharge(int atom) const {
        return atm[ATM_SLOTS * atom + CHARGE_OF];
    }

    Vector3d CintBasis::AtomCentre(int atom) const {
        const double *r = env.data() + atm[ATM_SLOTS * atom + PTR_COORD];
        return {r[0], r[1], r[2]};
    }

    double CintBasis::AtomNuclearExponent(int atom) const {
        if (atm[ATM_SLOTS * atom + NUC_MOD_OF] != GAUSSIAN_NUC)
            return 0.0;
        return env[atm[ATM_SLOTS * atom + PTR_ZETA]];
    }

    int CintBasis::ShellAtom(int shell) const {
        return bas[BAS_SLOTS * shell + ATOM_OF];
    }

    int CintBasis::NumPrimitives(int shell) const {
        return bas[BAS_SLOTS * shell + NPRIM_OF];
    }

    Vector3d CintBasis::Centre(int shell) const {
        const int atom = bas[BAS_SLOTS * shell + ATOM_OF];
        const double *r = env.data() + atm[ATM_SLOTS * atom + PTR_COORD];
        return {r[0], r[1], r[2]};
    }

    const double *CintBasis::Exponents(int shell) const {
        return env.data() + bas[BAS_SLOTS * shell + PTR_EXP];
    }

    const double *CintBasis::Coefficients(int shell) const {
        return env.data() + bas[BAS_SLOTS * shell + PTR_COEFF];
    }
    //
    //
    double GaussianNucleusExponent(int Z) {
        if (Z < 1 || Z >= (int) std::size(MAIN_ISOTOPE_MASS))
            throw std::out_of_range(fmt::format("No nuclear model parameters for Z = {}", Z));
        //Nuclear radius in fm, converted to bohr as PySCF does (1 bohr = 52917.7249 fm)
        const double r = (0.836 * std::cbrt((double) MAIN_ISOTOPE_MASS[Z]) + 0.570) / 52917.7249;
        return 1.5 / (r * r);
    }
    //
    //
    CintBasis BuildCintBasis(const BasisSet &basisSet, const Molecule &mol, NuclearModel nuclearModel) {
        if (!basisSet.HasShells())
            throw std::invalid_argument("Dirac-Hartree-Fock needs a basis set loaded from a basis set file");
        return BuildCintBasis(basisSet.GetShells(), mol, nuclearModel);
    }
    //
    CintBasis BuildCintBasis(const std::vector<libint2::Shell> &shells, const Molecule &mol,
                             NuclearModel nuclearModel) {
        CintBasis basis;
        basis.nuclearModel = nuclearModel;
        basis.env.assign(PTR_ENV_START, 0.0);

        const std::vector<Atom> &atoms = mol.GetAtoms();
        basis.nAtoms = (int) atoms.size();
        for (const Atom &atom: atoms) {
            const int ptr = (int) basis.env.size();
            const Vector3d &r = atom.GetPos();
            basis.env.insert(basis.env.end(), {r.x(), r.y(), r.z()});
            basis.env.push_back(nuclearModel == NuclearModel::Gaussian
                                    ? GaussianNucleusExponent(atom.GetCharge())
                                    : 0.0);
            basis.atm.insert(basis.atm.end(), {
                                 atom.GetCharge(), ptr,
                                 nuclearModel == NuclearModel::Gaussian ? GAUSSIAN_NUC : POINT_NUC,
                                 ptr + 3, 0, 0
                             });
        }

        //The shells of a basis set are made atom by atom, so they are matched to the atoms by their centres
        auto AtomOf = [&](const std::array<double, 3> &O) {
            for (int a = 0; a < basis.nAtoms; a++)
                if ((atoms[a].GetPos() - Vector3d(O[0], O[1], O[2])).norm() < 1e-8)
                    return a;
            throw std::logic_error("A basis function is not centred on an atom");
        };

        basis.shellOffsets.push_back(0);
        for (const libint2::Shell &shell: shells) {
            if (shell.contr.size() != 1)
                throw std::logic_error("Expected the general contractions to be split into separate shells");
            const int l = shell.contr[0].l;
            const int nPrim = (int) shell.alpha.size();

            const int ptrExp = (int) basis.env.size();
            basis.env.insert(basis.env.end(), shell.alpha.begin(), shell.alpha.end());
            const int ptrCoeff = (int) basis.env.size();
            const std::vector<double> alpha(shell.alpha.begin(), shell.alpha.end());
            const std::vector<double> coeffs(shell.contr[0].coeff.begin(), shell.contr[0].coeff.end());
            const std::vector<double> norm = NormaliseContraction(l, alpha, coeffs);
            basis.env.insert(basis.env.end(), norm.begin(), norm.end());

            basis.bas.insert(basis.bas.end(), {AtomOf(shell.O), l, nPrim, 1, 0, ptrExp, ptrCoeff, 0});
            basis.nShells++;
            basis.shellOffsets.push_back(basis.shellOffsets.back() + CINTcgto_spinor(basis.nShells - 1,
                                                                                         basis.bas.data()));
        }
        basis.n2c = basis.shellOffsets.back();
        return basis;
    }
    //
    //
    MatrixXcd SpinorOneElectron(const CintBasis &basis, OneElectron op) {
        CINTIntegralFunction *fn = nullptr;
        switch (op) {
            case OneElectron::Overlap: fn = int1e_ovlp_spinor;
                break;
            case OneElectron::Nuclear: fn = int1e_nuc_spinor;
                break;
            case OneElectron::SpSp: fn = int1e_spsp_spinor;
                break;
            case OneElectron::SpNucSp: fn = int1e_spnucsp_spinor;
                break;
        }

        MatrixXcd M(basis.n2c, basis.n2c);
        std::vector<Complex> block;
        for (int i = 0; i < basis.nShells; i++)
            for (int j = 0; j < basis.nShells; j++) {
                const int di = basis.ShellSize(i), dj = basis.ShellSize(j);
                block.assign((size_t) di * dj, 0.0);
                int shells[2] = {i, j};
                Compute(fn, basis, shells, block.data(), nullptr);
                M.block(basis.shellOffsets[i], basis.shellOffsets[j], di, dj) = Map<const MatrixXcd>(
                    block.data(), di, dj);
            }

        //Every one of these operators is Hermitian, so this only removes rounding errors
        const double asymmetry = (M - M.adjoint()).cwiseAbs().maxCoeff();
        if (asymmetry > 1e-8 * std::max(1.0, M.cwiseAbs().maxCoeff()))
            throw std::logic_error(fmt::format("A spinor one electron matrix is not Hermitian ({:.3e})", asymmetry));
        return (M + M.adjoint()) * 0.5;
    }
    //
    //
    ComplexTEI SpinorTwoElectron(const CintBasis &basis, TwoElectron op, double scale, const DH::Thread *thread) {
        CINTIntegralFunction *fn = nullptr;
        CINTOptimizerFunction *init = nullptr;
        const char *profileName = "";
        switch (op) {
            case TwoElectron::LLLL: fn = int2e_spinor;
                init = int2e_optimizer;
                profileName = "Integrals/DHF (LL|LL)";
                break;
            case TwoElectron::SSLL: fn = int2e_spsp1_spinor;
                init = int2e_spsp1_optimizer;
                profileName = "Integrals/DHF (SS|LL)";
                break;
            case TwoElectron::SSSS: fn = int2e_spsp1spsp2_spinor;
                init = int2e_spsp1spsp2_optimizer;
                profileName = "Integrals/DHF (SS|SS)";
                break;
        }
        SCESS_PROFILE_SCOPE(profileName);

        const Index n = basis.n2c;
        ComplexTEI tei(n, n, n, n);
        //(ij|kl) = (kl|ij) when both pairs are of the same kind, so only the quartets with (ij) >= (kl) are computed
        const bool pairSymmetric = op != TwoElectron::SSLL;

        //The optimiser is only read while integrals are evaluated, so the threads share it (as PySCF does)
        const Optimiser opt(init, basis);
        const int nShells = basis.nShells;
        const size_t nPairs = (size_t) nShells * nShells;
        std::vector<std::vector<Complex> > buffers(NumComputeThreads());

        //Each item is a bra shell pair, the most expensive (last) pairs first. With pair symmetry item p writes the
        //blocks (p|q) and (q|p) for q <= p, which no other item writes.
        ParallelForDynamic(nPairs, [&](size_t item, int threadIdx) {
            if (thread && thread->ShouldStop())
                return;
            const int p = (int) (nPairs - 1 - item);
            const int i = p / nShells, j = p % nShells;
            const int di = basis.ShellSize(i), dj = basis.ShellSize(j);
            const Index oi = basis.shellOffsets[i], oj = basis.shellOffsets[j];
            std::vector<Complex> &buffer = buffers[threadIdx];

            const int qMax = pairSymmetric ? p : (int) nPairs - 1;
            for (int q = 0; q <= qMax; q++) {
                const int k = q / nShells, l = q % nShells;
                const int dk = basis.ShellSize(k), dl = basis.ShellSize(l);
                const Index ok = basis.shellOffsets[k], ol = basis.shellOffsets[l];
                buffer.assign((size_t) di * dj * dk * dl, 0.0);
                int shells[4] = {i, j, k, l};
                if (!Compute(fn, basis, shells, buffer.data(), opt.Get()))
                    std::fill(buffer.begin(), buffer.end(), Complex(0.0));

                for (Index d = 0, f = 0; d < dl; d++)
                    for (Index c = 0; c < dk; c++)
                        for (Index b = 0; b < dj; b++)
                            for (Index a = 0; a < di; a++, f++) {
                                const Complex value = buffer[f] * scale;
                                tei(oi + a, oj + b, ok + c, ol + d) = value;
                                if (pairSymmetric)
                                    tei(ok + c, ol + d, oi + a, oj + b) = value;
                            }
            }
        });

        if (thread && thread->ShouldStop())
            return {};
        return tei;
    }
    //
    //
    void CartesianToSpinor(int l, MatrixXcd &alpha, MatrixXcd &beta) {
        const int nCart = (l + 1) * (l + 2) / 2, nSpinor = 4 * l + 2;
        //Transforming the identity gives the coefficients themselves: element (c, m) of each output
        MatrixXd identity = MatrixXd::Identity(nCart, nCart);
        alpha.resize(nCart, nSpinor);
        beta.resize(nCart, nSpinor);
        CINTc2s_ket_spinor_sf1(alpha.data(), beta.data(), identity.data(), nCart, nCart, 1, 0, l);

        //libcint leaves the angular normalisation of s and p functions out of the transformation and applies it to
        //the integrals instead (CINTcommon_fac_sp): 1/sqrt(4 pi) and sqrt(3/(4 pi))
        if (l == 0) {
            alpha *= 0.282094791773878143;
            beta *= 0.282094791773878143;
        } else if (l == 1) {
            alpha *= 0.488602511902919921;
            beta *= 0.488602511902919921;
        }
    }
    //
    //
}
