#pragma once
#include <array>
#include <vector>
#include <Eigen/Core>
//
#include "Quantum/Basis/Shell.h"

namespace SCESS {
    class Atom;
}

//
//
//Real Gaussian integrals from libcint over SCESS's shells: the one- and two-electron integrals of the SCF methods, their
//first derivatives (analytic gradients) and the Slater-type geminal integrals of the F12 methods. libcint's own header
//is only included by the implementation: it defines function-like macros (atm(), bas()) that would leak into other
//code.
//
//Every block is column-major, the function of the first shell running fastest: element (f1, f2[, f3, f4]) of a block
//is at f1 + n1 (f2 + n2 (f3 + n3 f4)), and a block of an operator with several components holds them one after the
//other.
namespace SCESS::Integrals::Cint {
    //
    //
    using Eigen::Index;
    //
    //The shells in libcint's atm/bas/env form. The contraction of every shell is normalised (see Shell). Solid harmonic
    //and Cartesian shells of l >= 2 cannot be mixed, as libcint evaluates every shell of a call alike; for l < 2 the
    //two are the same functions.
    class Basis {
    public:
        //The first nShells shells. Each shell's atom indexes nuclei, whose charges and positions are those of the
        //nuclear attraction operator; without nuclei the atoms are the shells' centres, with no charge.
        Basis(const std::vector<Shell> &shells, size_t nShells, const std::vector<Atom> &nuclei);
        Basis(const std::vector<Shell> &shells, const std::vector<Atom> &nuclei);
        Basis(const std::vector<Shell> &shells, size_t nShells);
        explicit Basis(const std::vector<Shell> &shells);

        [[nodiscard]] int NumShells() const { return mNumShells; }
        [[nodiscard]] Index NumFunctions() const { return mFirst.back(); }
        [[nodiscard]] Index First(int shell) const { return mFirst[shell]; }
        [[nodiscard]] Index Size(int shell) const { return mFirst[shell + 1] - mFirst[shell]; }
        [[nodiscard]] int Atom(int shell) const { return mShellAtom[shell]; }
        [[nodiscard]] int NumAtoms() const { return mNumAtoms; }
        [[nodiscard]] int AtomCharge(int atom) const;
        //True if libcint evaluates the integrals over Cartesian functions: when any shell of l >= 2 is Cartesian
        [[nodiscard]] bool Cartesian() const { return mCartesian; }
        //True if solid harmonic and Cartesian shells of l >= 2 are mixed (e.g. a Pople orbital basis set with a
        //solid harmonic CABS). The solid harmonic shells' integrals are then evaluated over their Cartesian functions
        //and transformed, as libcint's own _sph functions do.
        [[nodiscard]] bool Mixed() const { return mMixed; }
        //For Mixed(): if shell s is transformed, and the number of its Cartesian functions
        [[nodiscard]] bool Transformed(int shell) const { return mTransformed[shell]; }
        [[nodiscard]] Index CartesianSize(int shell) const { return mCartesianSize[shell]; }
        //The Cartesian to solid harmonic coefficients of angular momentum l (CartesianToSolidHarmonic), for Mixed()
        [[nodiscard]] const Eigen::MatrixXd &Transform(int l) const { return mTransforms[l]; }
        [[nodiscard]] int AngularMomentum(int shell) const;
        //Smallest and largest primitive exponent
        [[nodiscard]] double MinExponent() const { return mMinExponent; }
        [[nodiscard]] double MaxExponent() const { return mMaxExponent; }

        //libcint's arrays. env is copied by the integral evaluators, which set the operator's parameters in theirs.
        std::vector<int> atm, bas;
        std::vector<double> env;

    private:
        std::vector<Index> mFirst, mCartesianSize;
        std::vector<int> mShellAtom;
        std::vector<bool> mTransformed;
        std::vector<Eigen::MatrixXd> mTransforms;
        int mNumShells = 0, mNumAtoms = 0;
        bool mCartesian = false, mMixed = false;
        double mMinExponent = 0.0, mMaxExponent = 0.0;
    };
    //
    //
    enum class OneElectron {
        //<i|j>
        Overlap,
        //<i|-1/2 nabla^2|j>
        Kinetic,
        //<i|sum_A -Z_A/|r - R_A||j> over the nuclei of the basis
        Nuclear,
        //<i|r - O|j>: x, y and z
        Dipole,
        //<nabla i|j>, <nabla i|-1/2 nabla^2|j> and <nabla i|sum_A -Z_A/|r - R_A||j>: x, y and z, nabla acting on the
        //electron's coordinate
        IpOverlap,
        IpKinetic,
        IpNuclear,
        //<nabla i|1/|r - O||j>: x, y and z
        IpRinv
    };
    //
    enum class TwoElectron {
        //(ij|1/r12|kl)
        Coulomb,
        //(ij|exp(-zeta r12)|kl), the Slater-type geminal
        Slater,
        //(ij|exp(-zeta r12)/r12|kl), the Yukawa potential
        Yukawa,
        //(nabla i j|1/r12|kl): x, y and z
        IpCoulomb
    };
    //
    //Number of components of an operator
    int Components(OneElectron op);
    int Components(TwoElectron op);
    //
    //
    //Evaluates the integrals of one operator over pairs of shells. Thread-safe: every thread passes its own cache
    //(of CacheSize() doubles).
    class OneElectronEvaluator {
    public:
        //origin is O of Dipole and IpRinv
        OneElectronEvaluator(const Basis &basis, OneElectron op, const Eigen::Vector3d &origin = Eigen::Vector3d::Zero());

        //The block of shells s1, s2 (every component) into out. Returns false, with out zeroed, if every integral is 0.
        bool Compute(int s1, int s2, double *out, double *cache) const;
        [[nodiscard]] size_t CacheSize() const { return mCacheSize; }
        [[nodiscard]] int Components() const { return mComponents; }

    private:
        const Basis &mBasis;
        std::vector<double> mEnv;
        void *mFunction = nullptr;
        //libcint's part of the cache; with a Mixed() basis the rest holds the Cartesian blocks being transformed
        size_t mCacheSize = 0, mCintCacheSize = 0;
        int mComponents = 1;
    };
    //
    //Evaluates the integrals of one operator over quartets of shells, as OneElectronEvaluator
    class TwoElectronEvaluator {
    public:
        //zeta is the exponent of Slater and Yukawa. Throws if it is outside the range libcint's Slater-type geminal
        //quadrature is tabulated for with the basis set's exponents (see the implementation).
        TwoElectronEvaluator(const Basis &basis, TwoElectron op, double zeta = 0.0);
        ~TwoElectronEvaluator();
        TwoElectronEvaluator(const TwoElectronEvaluator &) = delete;
        TwoElectronEvaluator &operator=(const TwoElectronEvaluator &) = delete;

        bool Compute(int s1, int s2, int s3, int s4, double *out, double *cache) const;
        [[nodiscard]] size_t CacheSize() const { return mCacheSize; }
        [[nodiscard]] int Components() const { return mComponents; }

    private:
        const Basis &mBasis;
        std::vector<double> mEnv;
        void *mFunction = nullptr;
        //libcint's CINTOpt, shared by the threads (it is only read while integrals are evaluated, as in PySCF)
        void *mOptimiser = nullptr;
        size_t mCacheSize = 0, mCintCacheSize = 0;
        int mComponents = 1;
    };
    //
    //
    //The matrices (one per component) of a one-electron operator over every function of the basis, evaluated on
    //every hardware thread. The Ip operators are not symmetric: element (i, j) is <nabla i|...|j>.
    std::vector<Eigen::MatrixXd> OneElectronMatrices(const Basis &basis, OneElectron op,
                                                     const Eigen::Vector3d &origin = Eigen::Vector3d::Zero());
    //The matrix of a one-component operator
    Eigen::MatrixXd OneElectronMatrix(const Basis &basis, OneElectron op);
    //
    //libcint's transformation of a shell of angular momentum l from its Cartesian functions (x descending, then y
    //descending) to its solid harmonics: element (c, m) is the coefficient of Cartesian function c in solid harmonic m,
    //for libcint's Cartesian functions of the same contraction. For l = 1 the solid harmonics are x, y and z.
    Eigen::MatrixXd CartesianToSolidHarmonic(int l);
    //
    //The overlap with itself of the x^l function of libcint's Cartesian functions of a shell, in Basis's
    //normalisation: the functions a solid harmonic shell is built from, or a Cartesian shell's own
    double CartesianLeadingNorm2(const Shell &shell);
    //
    //Largest angular momentum libcint supports
    int MaxAngularMomentum();
    //
    //
}
