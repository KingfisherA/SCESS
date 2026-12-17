#include <Quantum/Q_PCH.h>
#include <fmt/format.h>
//
#include "IntegralsCint.h"
#include "Quantum/Molecule.h"
#include "Tensor/TensorParallel.h"
//
//libcint declares its functions without C linkage guards. It is included last because of its atm() and bas() macros,
//which are removed straight away.
extern "C" {
#include <cint_funcs.h>
}
#undef atm
#undef bas

//The Slater-type geminal and Yukawa integrals, which libcint only builds WITH_F12 and its header does not declare
extern "C" {
CINTIntegralFunction int2e_stg_sph, int2e_yp_sph;
CINTOptimizerFunction int2e_stg_optimizer, int2e_yp_optimizer;
//libcint's own building blocks of them (exported from libcint.a, declared in its internal headers g2e.h, cint2e.h
//and cart2sph.h), for the Cartesian versions below
void CINTinit_int2e_stg_EnvVars(CINTEnvVars *envs, FINT *ng, FINT *shls, FINT *atm, FINT natm, FINT *bas,
                                FINT nbas, double *env);
void CINTinit_int2e_yp_EnvVars(CINTEnvVars *envs, FINT *ng, FINT *shls, FINT *atm, FINT natm, FINT *bas,
                               FINT nbas, double *env);
void CINTgout2e(double *g, double *gout, FINT *idx, CINTEnvVars *envs, FINT gout_empty);
CACHE_SIZE_T CINT2e_drv(double *out, FINT *dims, CINTEnvVars *envs, CINTOpt *opt, double *cache,
                        void (*f_c2s)());
void c2s_cart_2e1(double *fijkl, double *gctr, FINT *dims, CINTEnvVars *envs, double *cache);
}

namespace {
    //libcint builds the geminal integrals only over solid harmonic functions. These are int2e_stg_sph and
    //int2e_yp_sph (src/cint2e_f12.c) with the Cartesian output of int2e_cart, for the Cartesian F12 basis sets.
    template<void (*Init)(CINTEnvVars *, FINT *, FINT *, FINT *, FINT, FINT *, FINT, double *)>
    CACHE_SIZE_T GeminalCart(double *out, FINT *dims, FINT *shls, FINT *atm, FINT natm, FINT *bas, FINT nbas,
                             double *env, CINTOpt *opt, double *cache) {
        FINT ng[] = {0, 0, 0, 0, 0, 1, 1, 1};
        CINTEnvVars envs;
        Init(&envs, ng, shls, atm, natm, bas, nbas, env);
        envs.f_gout = reinterpret_cast<void (*)()>(&CINTgout2e);
        return CINT2e_drv(out, dims, &envs, opt, cache, reinterpret_cast<void (*)()>(&c2s_cart_2e1));
    }
    CACHE_SIZE_T int2e_stg_cart(double *out, FINT *dims, FINT *shls, FINT *atm, FINT natm, FINT *bas, FINT nbas,
                                double *env, CINTOpt *opt, double *cache) {
        return GeminalCart<CINTinit_int2e_stg_EnvVars>(out, dims, shls, atm, natm, bas, nbas, env, opt, cache);
    }
    CACHE_SIZE_T int2e_yp_cart(double *out, FINT *dims, FINT *shls, FINT *atm, FINT natm, FINT *bas, FINT nbas,
                               double *env, CINTOpt *opt, double *cache) {
        return GeminalCart<CINTinit_int2e_yp_EnvVars>(out, dims, shls, atm, natm, bas, nbas, env, opt, cache);
    }
}

//
//
namespace SCESS::Integrals::Cint {
    //
    //
    using namespace Eigen;
    //
    //
    namespace {
        //int_0^inf r^n exp(-a r^2) dr
        double GaussianIntegral(int n, double a) {
            const double n1 = (n + 1) * 0.5;
            return std::tgamma(n1) / (2.0 * std::pow(a, n1));
        }
        //
        //The contraction coefficients in libcint's convention, which multiplies each primitive r^l exp(-a r^2) by its
        //coefficient alone: the file's coefficients (of normalised primitives) times the radial normalisation of each
        //primitive, scaled so that the radial function sum_p c_p r^l exp(-a_p r^2) has unit norm. libcint's solid
        //harmonics of such a shell have unit norm.
        std::vector<double> RadialCoefficients(const Shell &shell) {
            const int l = shell.l;
            const size_t n = shell.nprim();
            std::vector<double> c(n);
            for (size_t p = 0; p < n; p++)
                c[p] = shell.coefficients[p] / std::sqrt(GaussianIntegral(2 * l + 2, 2.0 * shell.exponents[p]));
            double norm = 0.0;
            for (size_t p = 0; p < n; p++)
                for (size_t q = 0; q < n; q++)
                    norm += c[p] * c[q] * GaussianIntegral(2 * l + 2, shell.exponents[p] + shell.exponents[q]);
            for (double &x: c)
                x /= std::sqrt(norm);
            return c;
        }
        //
        //A libcint integral function for solid harmonic and for Cartesian shells
        struct Functions {
            CINTIntegralFunction *sph, *cart;
        };
        //
        Functions FunctionsOf(OneElectron op) {
            switch (op) {
                case OneElectron::Overlap: return {int1e_ovlp_sph, int1e_ovlp_cart};
                case OneElectron::Kinetic: return {int1e_kin_sph, int1e_kin_cart};
                case OneElectron::Nuclear: return {int1e_nuc_sph, int1e_nuc_cart};
                case OneElectron::Dipole: return {int1e_r_sph, int1e_r_cart};
                case OneElectron::IpOverlap: return {int1e_ipovlp_sph, int1e_ipovlp_cart};
                case OneElectron::IpKinetic: return {int1e_ipkin_sph, int1e_ipkin_cart};
                case OneElectron::IpNuclear: return {int1e_ipnuc_sph, int1e_ipnuc_cart};
                case OneElectron::IpRinv: return {int1e_iprinv_sph, int1e_iprinv_cart};
            }
            throw std::invalid_argument("Unknown one-electron operator");
        }
        //
        Functions FunctionsOf(TwoElectron op, CINTOptimizerFunction *&optimiser) {
            switch (op) {
                case TwoElectron::Coulomb: optimiser = int2e_optimizer;
                    return {int2e_sph, int2e_cart};
                case TwoElectron::Slater: optimiser = int2e_stg_optimizer;
                    return {int2e_stg_sph, int2e_stg_cart};
                case TwoElectron::Yukawa: optimiser = int2e_yp_optimizer;
                    return {int2e_yp_sph, int2e_yp_cart};
                case TwoElectron::IpCoulomb: optimiser = int2e_ip1_optimizer;
                    return {int2e_ip1_sph, int2e_ip1_cart};
            }
            throw std::invalid_argument("Unknown two-electron operator");
        }
        //
        CACHE_SIZE_T Call(void *function, const Basis &basis, const std::vector<double> &env, int *shells,
                          double *out, void *optimiser, double *cache) {
            return reinterpret_cast<CINTIntegralFunction *>(function)(
                out, nullptr, shells, const_cast<int *>(basis.atm.data()), basis.NumAtoms(),
                const_cast<int *>(basis.bas.data()), basis.NumShells(), const_cast<double *>(env.data()),
                static_cast<CINTOpt *>(optimiser), cache);
        }
        //
        //The largest cache any shell set needs, as PySCF finds it: that of every shell with itself
        template<int N>
        size_t MaxCacheSize(void *function, const Basis &basis, const std::vector<double> &env) {
            size_t size = 0;
            for (int s = 0; s < basis.NumShells(); s++) {
                int shells[N];
                std::fill(shells, shells + N, s);
                size = std::max(size, (size_t) Call(function, basis, env, shells, nullptr, nullptr, nullptr));
            }
            return size;
        }
        //
        //The scratch a Mixed() basis needs beyond libcint's cache: two of the largest Cartesian blocks
        template<int N>
        size_t ScratchSize(const Basis &basis, int components) {
            if (!basis.Mixed())
                return 0;
            Index largest = 0;
            for (int s = 0; s < basis.NumShells(); s++)
                largest = std::max(largest, basis.CartesianSize(s));
            size_t size = (size_t) components;
            for (int k = 0; k < N; k++)
                size *= (size_t) largest;
            return 2 * size;
        }
        //
        //Evaluates a block of N shells into out (column major, the first shell's functions fastest, then the
        //components). With a Mixed() basis libcint's Cartesian block goes into the scratch after its cache, and the
        //index of every transformed shell is contracted with its Cartesian to solid harmonic coefficients.
        template<int N>
        bool Evaluate(void *function, const Basis &basis, const std::vector<double> &env, int *shells, double *out,
                      void *optimiser, double *cache, size_t cintCacheSize, int components) {
            bool transform = false;
            for (int k = 0; k < N; k++)
                transform = transform || basis.Transformed(shells[k]);
            if (!transform)
                return Call(function, basis, env, shells, out, optimiser, cache) != 0;

            double *from = cache + cintCacheSize;
            Index dims[N], size = components;
            for (int k = 0; k < N; k++) {
                dims[k] = basis.CartesianSize(shells[k]);
                size *= dims[k];
            }
            double *to = from + size;
            if (!Call(function, basis, env, shells, from, optimiser, cache))
                return false;
            for (int k = 0; k < N; k++) {
                if (!basis.Transformed(shells[k]))
                    continue;
                const MatrixXd &B = basis.Transform(basis.AngularMomentum(shells[k]));
                Index inner = 1, outer = components;
                for (int j = 0; j < k; j++)
                    inner *= dims[j];
                for (int j = k + 1; j < N; j++)
                    outer *= dims[j];
                for (Index o = 0; o < outer; o++)
                    Map<MatrixXd>(to + o * inner * B.cols(), inner, B.cols()).noalias() =
                            Map<const MatrixXd>(from + o * inner * B.rows(), inner, B.rows()) * B;
                dims[k] = B.cols();
                std::swap(from, to);
            }
            size = components;
            for (int k = 0; k < N; k++)
                size *= dims[k];
            std::copy(from, from + size, out);
            return true;
        }
    }
    //
    //
    Basis::Basis(const std::vector<Shell> &shells, const std::vector<SCESS::Atom> &nuclei)
        : Basis(shells, shells.size(), nuclei) {
    }
    //
    Basis::Basis(const std::vector<Shell> &shells, size_t nShells) : Basis(shells, nShells, {}) {
    }
    //
    Basis::Basis(const std::vector<Shell> &shells) : Basis(shells, shells.size(), {}) {
    }
    //
    Basis::Basis(const std::vector<Shell> &shells, size_t nShells, const std::vector<SCESS::Atom> &nuclei) {
        if (nShells > shells.size())
            throw std::invalid_argument("Integrals::Cint::Basis: more shells requested than given");
        env.assign(PTR_ENV_START, 0.0);

        //The atoms: the nuclei, or the shells' centres
        std::vector<Vector3d> positions;
        std::vector<int> charges;
        if (!nuclei.empty())
            for (const SCESS::Atom &atom: nuclei) {
                positions.push_back(atom.GetPos());
                charges.push_back(atom.GetCharge());
            }
        else
            for (size_t s = 0; s < nShells; s++) {
                if (shells[s].atom >= positions.size()) {
                    positions.resize(shells[s].atom + 1, Vector3d::Zero());
                    charges.resize(shells[s].atom + 1, 0);
                }
                positions[shells[s].atom] = shells[s].centre;
            }
        mNumAtoms = (int) positions.size();
        for (int a = 0; a < mNumAtoms; a++) {
            const int ptr = (int) env.size();
            env.insert(env.end(), {positions[a].x(), positions[a].y(), positions[a].z()});
            atm.insert(atm.end(), {charges[a], ptr, POINT_NUC, 0, 0, 0});
        }

        //libcint evaluates every shell of a call alike: over Cartesian functions if any shell of l >= 2 is Cartesian,
        //when the solid harmonic shells of l >= 2 are transformed afterwards
        bool anyPure = false, anyCartesian = false;
        for (size_t s = 0; s < nShells; s++)
            if (shells[s].l >= 2)
                (shells[s].pure ? anyPure : anyCartesian) = true;
        mCartesian = anyCartesian;
        mMixed = anyPure && anyCartesian;

        mMinExponent = std::numeric_limits<double>::infinity();
        mMaxExponent = 0.0;
        mFirst.push_back(0);
        for (size_t s = 0; s < nShells; s++) {
            const Shell &shell = shells[s];
            if (shell.l < 0 || shell.l > ANG_MAX)
                throw std::runtime_error(fmt::format("Shells of angular momentum {} are not supported (libcint's "
                                                     "maximum is {})", shell.l, ANG_MAX));
            if (shell.nprim() == 0 || shell.coefficients.size() != shell.nprim())
                throw std::invalid_argument("A shell has no primitives or mismatched exponents and coefficients");
            if ((int) shell.atom >= mNumAtoms || (shell.centre - positions[shell.atom]).norm() > 1e-8)
                throw std::logic_error("A shell is not centred on its atom");

            const int ptrExp = (int) env.size();
            env.insert(env.end(), shell.exponents.begin(), shell.exponents.end());
            const int ptrCoeff = (int) env.size();
            const std::vector<double> c = RadialCoefficients(shell);
            env.insert(env.end(), c.begin(), c.end());
            bas.insert(bas.end(), {(int) shell.atom, shell.l, (int) shell.nprim(), 1, 0, ptrExp, ptrCoeff, 0});
            mShellAtom.push_back((int) shell.atom);
            mNumShells++;

            for (const double a: shell.exponents) {
                mMinExponent = std::min(mMinExponent, a);
                mMaxExponent = std::max(mMaxExponent, a);
            }
            const bool transformed = mMixed && shell.pure && shell.l >= 2;
            mTransformed.push_back(transformed);
            mCartesianSize.push_back((Index) CINTcgto_cart(mNumShells - 1, bas.data()));
            mFirst.push_back(mFirst.back() + (Index) (mCartesian && !transformed
                                                          ? CINTcgto_cart(mNumShells - 1, bas.data())
                                                          : CINTcgto_spheric(mNumShells - 1, bas.data())));
            if (transformed) {
                if ((int) mTransforms.size() <= shell.l)
                    mTransforms.resize(shell.l + 1);
                if (mTransforms[shell.l].size() == 0)
                    mTransforms[shell.l] = CartesianToSolidHarmonic(shell.l);
            }
        }

        //A Cartesian shell's x^l function is given unit norm (as the CGF's); the shell's other functions share its
        //contraction. Transformed solid harmonic shells keep libcint's normalisation, which its _sph functions use.
        if (mCartesian)
            for (int s = 0; s < mNumShells; s++) {
                if (bas[BAS_SLOTS * s + ANG_OF] < 2 || mTransformed[s])
                    continue;
                const Index n = mCartesianSize[s];
                std::vector<double> block((size_t) (n * n));
                int pair[2] = {s, s};
                int1e_ovlp_cart(block.data(), nullptr, pair, atm.data(), mNumAtoms, bas.data(), mNumShells,
                                env.data(), nullptr, nullptr);
                const double scale = 1.0 / std::sqrt(block[0]);
                double *coeff = env.data() + bas[BAS_SLOTS * s + PTR_COEFF];
                for (int p = 0; p < bas[BAS_SLOTS * s + NPRIM_OF]; p++)
                    coeff[p] *= scale;
            }
    }
    //
    int Basis::AngularMomentum(int shell) const {
        return bas[BAS_SLOTS * shell + ANG_OF];
    }
    //
    int Basis::AtomCharge(int atom) const {
        return atm[ATM_SLOTS * atom + CHARGE_OF];
    }
    //
    //
    int Components(OneElectron op) {
        return op == OneElectron::Overlap || op == OneElectron::Kinetic || op == OneElectron::Nuclear ? 1 : 3;
    }
    //
    int Components(TwoElectron op) {
        return op == TwoElectron::IpCoulomb ? 3 : 1;
    }
    //
    //
    OneElectronEvaluator::OneElectronEvaluator(const Basis &basis, OneElectron op, const Vector3d &origin)
        : mBasis(basis), mEnv(basis.env), mComponents(Cint::Components(op)) {
        const Functions functions = FunctionsOf(op);
        mFunction = reinterpret_cast<void *>(basis.Cartesian() ? functions.cart : functions.sph);
        for (int x = 0; x < 3; x++) {
            mEnv[PTR_COMMON_ORIG + x] = origin[x];
            mEnv[PTR_RINV_ORIG + x] = origin[x];
        }
        mCintCacheSize = MaxCacheSize<2>(mFunction, mBasis, mEnv);
        mCacheSize = mCintCacheSize + ScratchSize<2>(mBasis, mComponents);
    }
    //
    bool OneElectronEvaluator::Compute(int s1, int s2, double *out, double *cache) const {
        int shells[2] = {s1, s2};
        if (Evaluate<2>(mFunction, mBasis, mEnv, shells, out, nullptr, cache, mCintCacheSize, mComponents))
            return true;
        std::fill(out, out + mComponents * mBasis.Size(s1) * mBasis.Size(s2), 0.0);
        return false;
    }
    //
    //
    //libcint's Slater-type geminal quadrature (stg_roots.c) is tabulated for 1e-7 < U < 1e3, U = zeta^2 / (4 a0) with
    //a0 = a_ij a_kl / (a_ij + a_kl) for the primitive pair exponents a_ij = a_i + a_j and a_kl = a_k + a_l; outside it
    //it ends the program. a0 lies between the smallest and largest primitive exponent, which bound U.
    constexpr double STG_MIN_U = 1e-7, STG_MAX_U = 1e3;
    //
    TwoElectronEvaluator::TwoElectronEvaluator(const Basis &basis, TwoElectron op, double zeta)
        : mBasis(basis), mEnv(basis.env), mComponents(Cint::Components(op)) {
        CINTOptimizerFunction *optimiser = nullptr;
        const Functions functions = FunctionsOf(op, optimiser);
        mFunction = reinterpret_cast<void *>(basis.Cartesian() ? functions.cart : functions.sph);

        if (op == TwoElectron::Slater || op == TwoElectron::Yukawa) {
            if (!(zeta > 0.0))
                throw std::invalid_argument("The Slater-type geminal needs an exponent zeta > 0");
            const double minU = zeta * zeta / (4.0 * basis.MaxExponent());
            const double maxU = zeta * zeta / (4.0 * basis.MinExponent());
            if (minU <= STG_MIN_U || maxU >= STG_MAX_U)
                throw std::runtime_error(fmt::format(
                    "The F12 geminal exponent {} is outside the range libcint's geminal integrals are tabulated for "
                    "with these basis sets: their primitive exponents must lie between {:.3g} and {:.3g}, but they "
                    "range from {:.3g} to {:.3g}",
                    zeta, zeta * zeta / (4.0 * STG_MAX_U), zeta * zeta / (4.0 * STG_MIN_U), basis.MinExponent(),
                    basis.MaxExponent()));
            mEnv[PTR_F12_ZETA] = zeta;
        }

        CINTOpt *opt = nullptr;
        optimiser(&opt, const_cast<int *>(basis.atm.data()), basis.NumAtoms(), const_cast<int *>(basis.bas.data()),
                  basis.NumShells(), mEnv.data());
        mOptimiser = opt;
        mCintCacheSize = MaxCacheSize<4>(mFunction, mBasis, mEnv);
        mCacheSize = mCintCacheSize + ScratchSize<4>(mBasis, mComponents);
    }
    //
    TwoElectronEvaluator::~TwoElectronEvaluator() {
        if (mOptimiser) {
            CINTOpt *opt = static_cast<CINTOpt *>(mOptimiser);
            CINTdel_optimizer(&opt);
        }
    }
    //
    bool TwoElectronEvaluator::Compute(int s1, int s2, int s3, int s4, double *out, double *cache) const {
        int shells[4] = {s1, s2, s3, s4};
        if (Evaluate<4>(mFunction, mBasis, mEnv, shells, out, mOptimiser, cache, mCintCacheSize, mComponents))
            return true;
        std::fill(out, out + mComponents * mBasis.Size(s1) * mBasis.Size(s2) * mBasis.Size(s3) * mBasis.Size(s4),
                  0.0);
        return false;
    }
    //
    //
    std::vector<MatrixXd> OneElectronMatrices(const Basis &basis, OneElectron op, const Vector3d &origin) {
        const OneElectronEvaluator evaluator(basis, op, origin);
        const int nComp = evaluator.Components();
        const Index N = basis.NumFunctions();
        const int nShells = basis.NumShells();
        //Overlap, kinetic, nuclear and dipole are symmetric, so only s2 <= s1 is computed
        const bool symmetric = op == OneElectron::Overlap || op == OneElectron::Kinetic ||
                               op == OneElectron::Nuclear || op == OneElectron::Dipole;

        std::vector<MatrixXd> matrices(nComp, MatrixXd::Zero(N, N));
        std::vector<std::vector<double> > buffers(NumComputeThreads()), caches(NumComputeThreads());
        //Each item owns the rows of shell s1 (and, when symmetric, the columns of its transpose)
        ParallelForDynamic((size_t) nShells, [&](size_t item, int thread) {
            const int s1 = (int) item;
            const Index n1 = basis.Size(s1), f1 = basis.First(s1);
            std::vector<double> &buffer = buffers[thread], &cache = caches[thread];
            cache.resize(evaluator.CacheSize());
            for (int s2 = 0; s2 < (symmetric ? s1 + 1 : nShells); s2++) {
                const Index n2 = basis.Size(s2), f2 = basis.First(s2);
                buffer.resize((size_t) (nComp * n1 * n2));
                if (!evaluator.Compute(s1, s2, buffer.data(), cache.data()))
                    continue;
                for (int c = 0; c < nComp; c++) {
                    const Map<const MatrixXd> block(buffer.data() + c * n1 * n2, n1, n2);
                    matrices[c].block(f1, f2, n1, n2) = block;
                    if (symmetric)
                        matrices[c].block(f2, f1, n2, n1) = block.transpose();
                }
            }
        });
        return matrices;
    }
    //
    MatrixXd OneElectronMatrix(const Basis &basis, OneElectron op) {
        if (Components(op) != 1)
            throw std::invalid_argument("OneElectronMatrix: the operator has several components");
        return std::move(OneElectronMatrices(basis, op)[0]);
    }
    //
    //
    MatrixXd CartesianToSolidHarmonic(int l) {
        if (l < 0 || l > ANG_MAX)
            throw std::invalid_argument("CartesianToSolidHarmonic: unsupported angular momentum");
        const int nCart = (l + 1) * (l + 2) / 2, nSph = 2 * l + 1;
        //Transforming the identity (one bra row per Cartesian function) gives the coefficients themselves. libcint
        //returns its input unchanged for s and p functions.
        std::vector<double> identity((size_t) (nCart * nCart), 0.0);
        for (int c = 0; c < nCart; c++)
            identity[(size_t) (c * nCart + c)] = 1.0;
        std::vector<double> sph((size_t) (nCart * nSph));
        const double *result = CINTc2s_ket_sph(sph.data(), nCart, identity.data(), l);
        return Map<const MatrixXd>(result, nCart, nSph);
    }
    //
    double CartesianLeadingNorm2(const Shell &shell) {
        //A Cartesian shell is renormalised to this (see Basis). libcint gives s and p functions its common factor
        //(1/sqrt(4 pi) and sqrt(3/(4 pi))), so they have unit norm too. The Cartesian functions of a solid harmonic
        //shell of l >= 2 have no common factor: with the unit radial norm, |x^l R(r)|^2 = int cos^2l(theta) dOmega.
        if (!shell.pure || shell.l < 2)
            return 1.0;
        return 4.0 * std::numbers::pi / (2 * shell.l + 1);
    }
    //
    int MaxAngularMomentum() {
        return ANG_MAX;
    }
    //
    //
}
