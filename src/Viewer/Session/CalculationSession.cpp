#include "CalculationSession.h"
//
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
//
#include "Quantum/CC/CC.h"
#include "Quantum/CI/CI.h"
#include "Quantum/DFT/DFT.h"
#include "Quantum/ForceField/Minimiser.h"
#include "Quantum/F12/F12.h"
#include "Quantum/F12_QMC/F12_QMC.h"
#include "Quantum/CC/DiracCC.h"
#include "Quantum/HF/DHF.h"
#include "Quantum/HF/SpinorGrid.h"
#include "Quantum/Optimise/Gradients.h"
#include "Quantum/QMC/QMC.h"
#include "Utilities/Progress.h"
#include "Viewer/Scene/Elements.h"

namespace SCESS::Viewer {
    //
    // -- SyncStringBuf --
    //
    size_t SyncStringBuf::ReadFrom(size_t offset, std::string &out) const {
        std::lock_guard<std::mutex> lock(mMutex);
        if (offset < mData.size())
            out.append(mData, offset, std::string::npos);
        return mData.size();
    }

    void SyncStringBuf::Clear() {
        std::lock_guard<std::mutex> lock(mMutex);
        mData.clear();
    }

    SyncStringBuf::int_type SyncStringBuf::overflow(int_type ch) {
        if (!traits_type::eq_int_type(ch, traits_type::eof())) {
            std::lock_guard<std::mutex> lock(mMutex);
            mData.push_back(traits_type::to_char_type(ch));
        }
        return traits_type::not_eof(ch);
    }

    std::streamsize SyncStringBuf::xsputn(const char *s, std::streamsize n) {
        std::lock_guard<std::mutex> lock(mMutex);
        mData.append(s, static_cast<size_t>(n));
        return n;
    }

    const char *RecordStatusName(RecordStatus status) {
        switch (status) {
            default:
            case RecordStatus::Succeeded: return "Done";
            case RecordStatus::NotConverged: return "Not converged";
            case RecordStatus::Failed: return "Failed";
            case RecordStatus::Cancelled: return "Cancelled";
        }
    }

    namespace {
        //Orders the orbitals of one spin by energy; degenerate orbitals keep their relative order
        OrbitalSpin MakeOrbitalSpin(std::string label, const Eigen::VectorXd &energies,
                                    const Eigen::VectorXi &occupation, const Eigen::MatrixXd &coefficients) {
            std::vector<Eigen::Index> order(energies.size());
            std::iota(order.begin(), order.end(), 0);
            std::stable_sort(order.begin(), order.end(),
                             [&energies](Eigen::Index a, Eigen::Index b) { return energies[a] < energies[b]; });

            OrbitalSpin spin;
            spin.label = std::move(label);
            spin.energies.resize(energies.size());
            spin.occupation = Eigen::VectorXi::Zero(energies.size());
            spin.coefficients.resize(coefficients.rows(), coefficients.cols());
            for (Eigen::Index i = 0; i < energies.size(); i++) {
                spin.energies[i] = energies[order[i]];
                if (order[i] < occupation.size())
                    spin.occupation[i] = occupation[order[i]];
                spin.coefficients.col(i) = coefficients.col(order[i]);
            }
            return spin;
        }

        //log of the binomial coefficient
        double LogChoose(double n, double k) {
            return std::lgamma(n + 1.0) - std::lgamma(k + 1.0) - std::lgamma(n - k + 1.0);
        }

        //Discards everything written to it
        class NullBuffer : public std::streambuf {
        protected:
            int_type overflow(int_type ch) override { return traits_type::not_eof(ch); }
            std::streamsize xsputn(const char *, std::streamsize n) override { return n; }
        };

        //Points a stream at another buffer for its lifetime
        class ScopedRedirect {
        public:
            ScopedRedirect(std::ios &stream, std::streambuf *buffer) : mStream(stream),
                                                                       mPrevious(stream.rdbuf(buffer)) {
            }

            ~ScopedRedirect() { mStream.rdbuf(mPrevious); }

            ScopedRedirect(const ScopedRedirect &) = delete;
            ScopedRedirect &operator=(const ScopedRedirect &) = delete;

        private:
            std::ios &mStream;
            std::streambuf *mPrevious;
        };

        std::string CSVField(const std::string &s) {
            if (s.find_first_of(",\"\n") == std::string::npos)
                return s;
            std::string quoted = "\"";
            for (const char c: s) {
                if (c == '"')
                    quoted += '"';
                quoted += c;
            }
            return quoted + '"';
        }
    }

    //
    // -- CalculationSession --
    //
    CalculationSession::CalculationSession() {
        mConsole.std::ios::rdbuf(&mConsoleBuffer);
        mConsole << std::setprecision(10);
        UpdateDefaultCABS();
    }

    CalculationSession::~CalculationSession() {
        //The worker writes into members destroyed before mThread, so it must finish first
        mThread.RequestStop();
        mThread.Join();
    }

    void CalculationSession::Update() {
        if (mCollected || !mThread.HasFinished())
            return;

        mThread.Join();
        mCollected = true;
        mEndTime = std::chrono::steady_clock::now();

        if (mRHFCache)
            mRHFCacheKey = RHFCacheKey{mRHFCache->moleculeVersion, mRHFCache->basis, mRHFCache->convergence};
        else
            mRHFCacheKey.reset();

        if (mPendingRecord) {
            //A finished optimisation moves the molecule to its geometry, so the next calculation starts from there
            if (mPendingRecord->optimisation && mPendingRecord->geometry &&
                mPendingRecord->geometry != mMolecule &&
                (mPendingRecord->status == RecordStatus::Succeeded ||
                 mPendingRecord->status == RecordStatus::NotConverged)) {
                mMolecule = mPendingRecord->geometry;
                mMoleculeVersion++;
                mPendingRecord->moleculeVersion = mMoleculeVersion;
            }
            //Undo the intermediate geometries shown while it ran
            if (mPendingRecord->optimisation) {
                std::lock_guard<std::mutex> lock(mGeometryMutex);
                mGeometryUpdate = mMolecule;
            }
            mNewRecord = mPendingRecord->id;
            mHistory.push_back(std::move(*mPendingRecord));
            mPendingRecord.reset();
        }
    }

    void CalculationSession::SetMolecule(Molecule molecule, std::string name) {
        SetMolecule(std::make_shared<const Molecule>(std::move(molecule)), std::move(name));
    }

    void CalculationSession::SetMolecule(std::shared_ptr<const Molecule> molecule, std::string name) {
        if (IsRunning() || molecule == mMolecule)
            return;
        mMolecule = std::move(molecule);
        mMoleculeName = std::move(name);
        mMoleculeVersion++;
    }

    void CalculationSession::UpdateGeometry(std::shared_ptr<const Molecule> molecule) {
        if (IsRunning() || !molecule || molecule == mMolecule)
            return;
        //The basis set sizes depend only on the elements, so they still hold for the same atoms
        const bool sameAtoms = mMolecule && mMolecule->GetNoAtoms() == molecule->GetNoAtoms() &&
                               std::ranges::equal(mMolecule->GetAtoms(), molecule->GetAtoms(), {},
                                                  &Atom::GetAtomSymbol, &Atom::GetAtomSymbol);
        const bool basisSizesCurrent = mBasisSizesVersion == mMoleculeVersion;
        mMolecule = std::move(molecule);
        mMoleculeVersion++;
        if (sameAtoms && basisSizesCurrent)
            mBasisSizesVersion = mMoleculeVersion;
    }

    void CalculationSession::UpdateDefaultCABS() {
        if (!mSettings.cabsFollowsBasis)
            return;
        const std::string cabs = BasisLibrary::DefaultCABS(mSettings.basis);
        if (!cabs.empty())
            mSettings.cabs = cabs;
    }

    const CalculationSession::BasisSize &CalculationSession::GetBasisSize(const std::string &basis) const {
        if (mBasisSizesVersion != mMoleculeVersion) {
            mBasisSizes.clear();
            mBasisSizesVersion = mMoleculeVersion;
        }
        auto [it, inserted] = mBasisSizes.try_emplace(basis);
        if (inserted) {
            if (!mMolecule)
                it->second.error = "No molecule";
            else
                try {
                    const auto shells = BasisLibrary::LoadShells(basis, mMolecule->GetAtomsLibInt());
                    it->second.shells = shells.size();
                    for (const auto &shell: shells) {
                        it->second.functions += shell.size();
                        it->second.spinors += 4 * shell.contr[0].l + 2;
                    }
                } catch (const std::exception &e) {
                    it->second.error = e.what();
                }
        }
        return it->second;
    }

    std::vector<std::string> CalculationSession::Problems() const {
        std::vector<std::string> problems;
        if (!mMolecule) {
            problems.emplace_back("Load a molecule to run a calculation.");
            return problems;
        }

        const MethodInfo &method = GetInfo(mSettings.method);
        const Reference reference = EffectiveReference(mSettings.reference, mSettings.method);

        if (mSettings.basis.empty() || !BasisLibrary::Find(mSettings.basis))
            problems.emplace_back("Choose an orbital basis set.");
        else if (const BasisSize &size = GetBasisSize(mSettings.basis); !size.error.empty())
            problems.push_back(mSettings.basis + " cannot be used: " + size.error);

        if (method.isF12) {
            if (mSettings.cabs.empty() || !BasisLibrary::Find(mSettings.cabs))
                problems.push_back("Choose a complementary auxiliary basis set (CABS); " + mSettings.basis +
                                   " has no recommended one.");
            else if (const BasisSize &size = GetBasisSize(mSettings.cabs); !size.error.empty())
                problems.push_back(mSettings.cabs + " cannot be used as the CABS: " + size.error);
        }

        //UHF and the Kramers-unrestricted DHF occupy each orbital (spinor) separately
        if (reference != Reference::UHF && reference != Reference::DHF && mMolecule->GetNoElectrons() % 2 != 0)
            problems.push_back(std::string(GetInfo(reference).shortName) + " needs an even number of electrons (" +
                               std::to_string(mMolecule->GetNoElectrons()) + " here); use UHF instead.");

        if (reference == Reference::DHF)
            if (const BasisSize &size = GetBasisSize(mSettings.basis); size.error.empty()) {
                const double bytes = HF::DiracIntegralBytes(size.spinors, mSettings.dhfIncludeSSSS);
                if (bytes > HF::DiracIntegralMemoryLimit()) {
                    std::ostringstream ss;
                    ss << std::fixed << std::setprecision(1) << "The in-core DHF integrals would need "
                            << bytes / 1e9 << " GB (" << size.spinors << " spinor functions), more than the "
                            << HF::DiracIntegralMemoryLimit() / 1e9 << " GB limit (SCESS_DHF_MAX_GB). Choose a "
                            "smaller basis set" << (mSettings.dhfIncludeSSSS ? " or leave out (SS|SS)." : ".");
                    problems.push_back(ss.str());
                }
            }

        std::string reason;
        if (!IsCompatible(reference, mSettings.method, &reason))
            problems.push_back(reason);

        if (mSettings.optimiseGeometry && method.isStochastic)
            problems.push_back(std::string(method.name) + " is stochastic, so its energy cannot be differentiated "
                               "to optimise the geometry.");
        return problems;
    }

    std::vector<std::string> CalculationSession::Warnings() const {
        std::vector<std::string> warnings;
        if (!mMolecule)
            return warnings;
        const Reference reference = EffectiveReference(mSettings.reference, mSettings.method);
        if (mSettings.optimiseGeometry && !GetInfo(mSettings.method).isStochastic &&
            !HasAnalyticGradient(reference, mSettings.method)) {
            std::ostringstream ss;
            ss << CalculationName(reference, mSettings.method) << " has no analytic gradient, so each geometry of "
                    "the optimisation takes " << 6 * mMolecule->GetNoAtoms() + 1 << " energy calculations (central "
                    "finite differences).";
            warnings.push_back(ss.str());
        }
        if (reference == Reference::DHF)
            if (const BasisSize &size = GetBasisSize(mSettings.basis); size.error.empty()) {
                const double bytes = HF::DiracIntegralBytes(size.spinors, mSettings.dhfIncludeSSSS);
                if (bytes > 2e9) {
                    std::ostringstream ss;
                    ss << std::fixed << std::setprecision(1) << "The in-core DHF integrals need " << bytes / 1e9
                            << " GB of memory.";
                    warnings.push_back(ss.str());
                }
            }
        if (mSettings.method != Method::FCI)
            return warnings;
        const BasisSize &size = GetBasisSize(mSettings.basis);
        if (!size.error.empty())
            return warnings;
        //Number of determinants of the full CI space with equal alpha and beta electrons
        const double nOrbitals = (double) size.functions;
        const double nAlpha = (double) (mMolecule->GetNoElectrons() / 2);
        const double logDeterminants = 2.0 * LogChoose(nOrbitals, nAlpha);
        if (logDeterminants > std::log(5e6)) {
            std::ostringstream ss;
            ss << "The full CI space has about " << std::setprecision(2) << std::exp(logDeterminants)
                    << " determinants; this may take a very long time or run out of memory.";
            warnings.push_back(ss.str());
        }
        return warnings;
    }

    bool CalculationSession::WillReuseSCF() const {
        return mSettings.reuseSCF && !mSettings.optimiseGeometry && mSettings.method != Method::None &&
               !GetInfo(mSettings.method).isF12 && !IsDiracCoulomb(mSettings.method) &&
               mRHFCacheKey && mRHFCacheKey->moleculeVersion == mMoleculeVersion &&
               mRHFCacheKey->basis == mSettings.basis && mRHFCacheKey->convergence == mSettings.scfConvergence;
    }

    double CalculationSession::ElapsedSeconds() const {
        const auto end = IsRunning() || !mCollected ? std::chrono::steady_clock::now() : mEndTime;
        return std::chrono::duration<double>(end - mStartTime).count();
    }

    void CalculationSession::Start() {
        UpdateDefaultCABS();
        if (!CanStart())
            return;

        CalculationSettings settings = mSettings;
        //Correlated methods are built on an RHF reference, or DHF for the Dirac-Coulomb ones
        settings.reference = EffectiveReference(settings.reference, settings.method);
        const MethodInfo &method = GetInfo(settings.method);

        CalculationRecord record;
        record.id = mNextRecordId++;
        record.moleculeName = mMoleculeName;
        record.formula = Elements::Formula(*mMolecule);
        record.geometry = mMolecule;
        record.moleculeVersion = mMoleculeVersion;
        record.reference = settings.reference;
        record.method = settings.method;
        record.basis = settings.basis;
        if (method.isF12)
            record.cabs = settings.cabs;
        if (method.isStochastic && settings.fixedSeed)
            record.seed = settings.seed;
        if (settings.optimiseGeometry) {
            record.optimisation.emplace();
            record.optimisation->analyticGradient = HasAnalyticGradient(settings.reference, settings.method);
            record.optimisation->convergence = settings.optConvergence;
            record.optimisation->initialGeometry = mMolecule;
        }

        mRunningDescription = record.Name() + " / " + record.basis + " on " + mMoleculeName;

        mConsole.clear();
        mConsoleBuffer.Clear();
        mConsoleGeneration++; {
            std::lock_guard<std::mutex> lock(mSeriesMutex);
            mSeries.clear();
            mLiveDescription = mRunningDescription;
        }
        mSeriesVersion++;

        mPendingRecord.reset();
        mCollected = false;
        mStartTime = std::chrono::steady_clock::now();

        //The worker keeps its own reference to the molecule so it may be replaced in the UI meanwhile
        mThread.Start([this, settings, molecule = mMolecule, record = std::move(record)]() mutable {
            Run(settings, molecule, std::move(record));
        });
    }

    void CalculationSession::RequestStop() {
        mThread.RequestStop();
    }

    void CalculationSession::Run(CalculationSettings settings, std::shared_ptr<const Molecule> molecule,
                                 CalculationRecord record) {
        Progress::ScopedSink sink([this](const Progress::Point &p) { OnProgress(p.plot, p.series, p.x, p.y); });
        const auto start = std::chrono::steady_clock::now();

        mConsole << "=== " << mRunningDescription << " ===\n";
        //Exceptions must not escape the worker thread
        try {
            if (settings.optimiseGeometry)
                RunOptimisation(settings, *molecule, record);
            else if (GetInfo(settings.method).isF12)
                RunF12(settings, *molecule, record);
            else
                RunConventional(settings, *molecule, record);
        } catch (const std::exception &e) {
            record.status = RecordStatus::Failed;
            record.message = e.what();
            mConsole << "Calculation failed: " << e.what() << '\n';
        }

        if (mThread.ShouldStop()) {
            record.status = RecordStatus::Cancelled;
            record.total.reset();
            record.message.clear();
            mConsole << "Calculation cancelled\n";
        } else if (record.status == RecordStatus::Succeeded && (!record.total || !std::isfinite(*record.total))) {
            record.status = RecordStatus::Failed;
            record.total.reset();
            if (record.message.empty())
                record.message = "The calculation did not produce an energy";
        }

        record.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        record.finishedAt = std::chrono::system_clock::now();
        if (record.total)
            mConsole << std::setprecision(10) << "E(Total) = " << *record.total << " hartrees ("
                    << record.seconds << " s)\n";

        //Mirror the output to the terminal the viewer was started from
        std::string text;
        mConsoleBuffer.ReadFrom(0, text);
        std::cout << text << std::flush;

        mPendingRecord = std::move(record);
        mThread.MarkAsFinished();
    }

    const HF::HF_Wfn &CalculationSession::RunRHF(const CalculationSettings &settings, const Molecule &molecule,
                                                 const BasisSet &basis, uint64_t moleculeVersion,
                                                 const Integrals::MolInts *&mints) {
        const bool reuse = settings.reuseSCF && settings.method != Method::None && mRHFCache &&
                           mRHFCache->moleculeVersion == moleculeVersion && mRHFCache->basis == settings.basis &&
                           mRHFCache->convergence == settings.scfConvergence;
        if (reuse) {
            mConsole << "Reusing the RHF solution of the previous calculation (E(RHF) = " << mRHFCache->wfn.E_HF
                    << " hartrees)\n";
        } else {
            //Discard the old solution first; it is not valid for this calculation and its integrals may be large
            mRHFCache.reset();
            auto cache = std::make_unique<RHFCache>();
            cache->wfn = HF::RHF(molecule, basis, settings.scfConvergence, (size_t) settings.scfMaxIterations,
                                 &cache->mints, &mThread, &mConsole);
            cache->moleculeVersion = moleculeVersion;
            cache->basis = settings.basis;
            cache->convergence = settings.scfConvergence;
            //A cancelled solution is incomplete and must not be reused
            if (!mThread.ShouldStop())
                mRHFCache = std::move(cache);
            else {
                static const HF::HF_Wfn EMPTY;
                mints = nullptr;
                return EMPTY;
            }
        }
        mints = &mRHFCache->mints;
        return mRHFCache->wfn;
    }

    void CalculationSession::RunConventional(const CalculationSettings &settings, const Molecule &molecule,
                                             CalculationRecord &record, HF::HF_Wfn *scfOut) {
        const BasisSet basis(settings.basis, molecule);
        auto SetOrbitals = [&record, &basis](std::vector<OrbitalSpin> spins) {
            auto set = std::make_shared<OrbitalSet>();
            set->spins = std::move(spins);
            set->basis = basis;
            record.orbitals = std::move(set);
        };
        const std::optional<uint64_t> seed = record.seed;

        switch (settings.reference) {
            case Reference::KS_DFT: {
                const DFT::KS_Wfn ks = DFT::KS_DFT(molecule, basis, DFTGridResToRes(settings.dftGrid), &mThread,
                                                   &mConsole);
                if (mThread.ShouldStop())
                    return;
                record.components.push_back({"E(KS-DFT)", ks.E_KS});
                record.total = record.referenceEnergy = ks.E_KS;
                SetOrbitals({MakeOrbitalSpin("", ks.Ep, ks.Occ, ks.C)});
                return;
            }
            case Reference::UHF: {
                const HF::HF_Wfn uhf = HF::UHF(molecule, basis, settings.scfConvergence,
                                               (size_t) settings.scfMaxIterations, nullptr, &mThread, &mConsole);
                if (mThread.ShouldStop())
                    return;
                if (scfOut)
                    *scfOut = uhf;
                record.components.push_back({"E(UHF)", uhf.E_HF});
                record.total = record.referenceEnergy = uhf.E_HF;
                SetOrbitals({
                    MakeOrbitalSpin("Alpha", uhf.Ep_Alpha, uhf.Occ_Alpha, uhf.C_Alpha),
                    MakeOrbitalSpin("Beta", uhf.Ep_Beta, uhf.Occ_Beta, uhf.C_Beta)
                });
                return;
            }
            case Reference::DHF: {
                HF::DHFOptions options;
                options.includeSSSS = settings.dhfIncludeSSSS;
                options.nuclearModel = settings.dhfGaussianNucleus
                                           ? Integrals::LibCint::NuclearModel::Gaussian
                                           : Integrals::LibCint::NuclearModel::Point;
                options.convergeLimit = settings.scfConvergence;
                options.maxIterations = (size_t) settings.scfMaxIterations;
                const bool correlated = IsDiracCoulomb(settings.method);
                HF::DiracInts ints;
                const HF::DHF_Wfn dhf = HF::DHF(molecule, basis, options, &mThread, &mConsole,
                                                correlated ? &ints : nullptr);
                if (mThread.ShouldStop())
                    return;
                record.components.push_back({"E(DHF)", dhf.E_DHF});
                record.total = record.referenceEnergy = dhf.E_DHF;
                if (!dhf.converged)
                    record.status = RecordStatus::NotConverged;

                if (correlated) {
                    DC::ActiveSpace active;
                    active.frozenCore = (size_t) std::max(settings.dcFrozenCore, 0);
                    if (settings.dcUseVirtualCutoff)
                        active.virtualCutoff = settings.dcVirtualCutoff;
                    const DC::SpinorIntegrals spinorInts = DC::MakeSpinorIntegrals(ints, dhf, active, &mThread,
                                                                                   &mConsole);
                    ints = {};
                    if (mThread.ShouldStop())
                        return;
                    const double mp2 = DC::MP2(spinorInts);
                    mConsole << std::setprecision(12) << "E(DC-MP2 correlation) = " << mp2 << " hartrees\n";
                    if (settings.method == Method::DC_MP2) {
                        record.components.push_back({"E(DC-MP2 correlation)", mp2});
                        record.total = dhf.E_DHF + mp2;
                    } else {
                        const DC::CCSDResult cc = DC::CCSD(spinorInts, 1e-10, 100, &mThread, &mConsole);
                        if (mThread.ShouldStop())
                            return;
                        record.components.push_back({"E(DC-CCSD correlation)", cc.E_CCSD});
                        record.total = dhf.E_DHF + cc.E_CCSD;
                        if (!cc.converged)
                            record.status = RecordStatus::NotConverged;
                        if (settings.method == Method::DC_CCSD_T) {
                            const double triples = DC::TriplesCorrection(spinorInts, cc.t1, cc.t2, &mThread);
                            if (mThread.ShouldStop())
                                return;
                            record.components.push_back({"E(DC-(T))", triples});
                            *record.total += triples;
                        }
                    }
                }

                //Only the positive energy (electronic) spinors are listed and plotted
                const Eigen::Index nPositive = dhf.energies.size() - dhf.nNegative;
                OrbitalSpin spin;
                spin.label = "Spinors";
                spin.energies = dhf.energies.tail(nPositive);
                spin.occupation = dhf.occupation.tail(nPositive);
                auto spinors = std::make_shared<SpinorOrbitals>();
                spinors->evaluator = std::make_shared<const HF::SpinorEvaluator>(dhf.basis);
                spinors->coefficients = dhf.C.rightCols(nPositive);
                auto set = std::make_shared<OrbitalSet>();
                set->spins.push_back(std::move(spin));
                set->basis = basis;
                set->spinors = std::move(spinors);
                record.orbitals = std::move(set);
                return;
            }
            case Reference::RHF:
                break;
        }

        const Integrals::MolInts *mints = nullptr;
        const HF::HF_Wfn &rhf = RunRHF(settings, molecule, basis, record.moleculeVersion, mints);
        if (mThread.ShouldStop() || !mints)
            return;
        if (scfOut)
            *scfOut = rhf;

        record.components.push_back({"E(RHF)", rhf.E_HF});
        record.referenceEnergy = rhf.E_HF;
        //Occ_Alpha counts the alpha electron of each doubly occupied orbital
        SetOrbitals({MakeOrbitalSpin("", rhf.Ep_Alpha, Eigen::VectorXi(2 * rhf.Occ_Alpha), rhf.C_Alpha)});

        const double Vnn = molecule.CalculateVnn();
        auto AddCorrelation = [&record, &rhf](const std::string &label, double correlation) {
            record.components.push_back({label, correlation});
            record.total = rhf.E_HF + correlation;
        };

        switch (settings.method) {
            case Method::None:
                record.total = rhf.E_HF;
                break;
            case Method::MP2:
                AddCorrelation("E(MP2 correlation)", HF::MP2_RHF_ClosedShellAO(rhf, mints->eri, &mThread, &mConsole));
                break;
            case Method::CCSD: {
                const CC::RCCSD_Wfn ccsd = CC::RCCSD_DIIS(rhf, *mints, &mThread, &mConsole);
                AddCorrelation("E(CCSD correlation)", ccsd.E_CCSD);
                if (!ccsd.converged)
                    record.status = RecordStatus::NotConverged;
                break;
            }
            case Method::CCSD_T: {
                const CC::RCCSD_Wfn ccsd = CC::RCCSD_T(rhf, *mints, &mThread, &mConsole);
                record.components.push_back({"E(CCSD correlation)", ccsd.E_CCSD});
                record.components.push_back({"E(T)", ccsd.E_T});
                record.total = rhf.E_HF + ccsd.E_CCSD + ccsd.E_T;
                if (!ccsd.converged)
                    record.status = RecordStatus::NotConverged;
                break;
            }
            case Method::FCI: {
                const CI::CI_Wfn ci = CI::CI(rhf, *mints, Vnn, -1, &mThread, &mConsole);
                if (ci.E_CI.size() == 0)
                    break;
                AddCorrelation("E(FCI correlation)", ci.E_CI(0) - rhf.E_HF);
                break;
            }
            case Method::FCIQMC:
                AddCorrelation("E(FCIQMC correlation)",
                               QMC::FCI::FCIQMC(rhf, *mints, Vnn, &mThread, &mConsole, {}, seed) - rhf.E_HF);
                record.message = "Stochastic estimate (average of the projected energy)";
                break;
            case Method::CCQMC:
                AddCorrelation("E(CCQMC correlation)", QMC::CC::CCQMC(rhf, *mints, &mThread, {}, seed) - rhf.E_HF);
                record.message = "Stochastic estimate (average of the projected energy)";
                break;
            default:
                throw std::logic_error("Not a conventional method");
        }
    }

    void CalculationSession::RunF12(const CalculationSettings &settings, const Molecule &molecule,
                                    CalculationRecord &record) {
        const bool qmc = settings.method == Method::CCSD_QMC_MP2_F12;
        const F12::F12Calculation calc = F12::PrepareF12Calculation(settings.basis, settings.cabs, molecule,
                                                                    &mThread, &mConsole, qmc);
        if (mThread.ShouldStop())
            return;

        const double E_HF = calc.hfWfn.E_HF;
        record.components.push_back({"E(HF)", E_HF});
        record.components.push_back({"E(CABS singles)", calc.E_CABSSingles});
        record.referenceEnergy = E_HF + calc.E_CABSSingles;

        switch (settings.method) {
            case Method::MP2_F12_Fixed:
            case Method::MP2_F12_Opt: {
                const F12::MP2F12Result mp2 = settings.method == Method::MP2_F12_Fixed
                                                  ? F12::MP2_F12_Fixed(calc.hfWfn, calc.ints, calc.idxs)
                                                  : F12::MP2_F12_Optimise(calc.hfWfn, calc.ints, calc.idxs);
                record.components.push_back({"E(MP2 correlation)", mp2.E_MP2});
                record.components.push_back({"E(F12 correction)", mp2.E_F12_MP2});
                record.total = *record.referenceEnergy + mp2.E_MP2 + mp2.E_F12_MP2;
                mConsole << "E(MP2) = " << mp2.E_MP2 << " hartrees\nE(F12 MP2) = " << mp2.E_F12_MP2 << " hartrees\n";
                break;
            }
            case Method::CCSD_F12b: {
                const F12::CCSD_F12bResult ccsd = F12::CCSD_F12b(calc, &mThread, &mConsole);
                record.components.push_back({"E(CCSD correlation, with coupling)", ccsd.E_CCSD});
                record.components.push_back({"    of which geminal coupling", ccsd.E_Coupling, false});
                record.components.push_back({"E(F12 geminals)", ccsd.E_F12});
                record.components.push_back({"E(MP2 correlation), for reference", ccsd.E_MP2, false});
                record.total = *record.referenceEnergy + ccsd.CorrelationEnergy();
                if (!ccsd.converged)
                    record.status = RecordStatus::NotConverged;
                break;
            }
            case Method::CCSD_QMC_MP2_F12: {
                const double E = F12_QMC::CCSD_QMC_MP2_F12(calc.hfWfn, calc.ints, calc.idxs, record.seed, &mThread,
                                                           &mConsole);
                if (!std::isfinite(E)) {
                    if (!mThread.ShouldStop())
                        record.message = "The excip population never reached the target, so no projected energies "
                                "were averaged";
                    break;
                }
                record.components.push_back({"E(CCSD-QMC[MP2-F12] correlation)", E - E_HF});
                record.total = *record.referenceEnergy + (E - E_HF);
                record.message = "Stochastic estimate (average of the projected energy)";
                break;
            }
            default:
                throw std::logic_error("Not an F12 method");
        }
    }

    void CalculationSession::RunOptimisation(CalculationSettings settings, const Molecule &start,
                                             CalculationRecord &record) {
        //Every geometry is a new molecule, so nothing can be reused (the cache is keyed by the molecule version)
        settings.reuseSCF = false;
        const MethodInfo &method = GetInfo(settings.method);
        const bool analytic = HasAnalyticGradient(settings.reference, settings.method);

        //The calculation at the latest geometry, which becomes the record
        std::optional<CalculationRecord> latest;
        NullBuffer discard;

        //The full calculation at a geometry, its output discarded if quiet (the finite-difference displacements).
        //Nothing if it was stopped or did not succeed.
        auto Calculate = [&](const Molecule &molecule, bool quiet, HF::HF_Wfn *scf) -> std::optional<CalculationRecord> {
            CalculationRecord r = record;
            r.components.clear();
            r.total.reset();
            r.referenceEnergy.reset();
            r.orbitals.reset();
            r.message.clear();
            r.status = RecordStatus::Succeeded;
            //The plots show the optimisation rather than every SCF
            Progress::ScopedSink mute{Progress::Sink{}};
            std::optional<ScopedRedirect> redirect;
            if (quiet)
                redirect.emplace(mConsole, &discard);

            if (method.isF12)
                RunF12(settings, molecule, r);
            else
                RunConventional(settings, molecule, r, scf);

            if (mThread.ShouldStop() || r.status != RecordStatus::Succeeded || !r.total || !std::isfinite(*r.total))
                return std::nullopt;
            return r;
        };

        auto Evaluate = [&](const Molecule &molecule) -> std::optional<Optimise::Point> {
            HF::HF_Wfn scf;
            std::optional<CalculationRecord> r = Calculate(molecule, false, analytic ? &scf : nullptr);
            if (!r)
                return std::nullopt;

            std::optional<Gradients::Gradient> gradient;
            if (analytic)
                gradient = Gradients::SCF(molecule, BasisSet(settings.basis, molecule), scf, &mThread);
            else {
                mConsole << "Finite-difference gradient (" << 6 * molecule.GetNoAtoms() << " displaced "
                        "geometries)...\n";
                gradient = Gradients::FiniteDifference(molecule, [&](const Molecule &displaced) {
                    const std::optional<CalculationRecord> d = Calculate(displaced, true, nullptr);
                    return d ? d->total : std::nullopt;
                }, Gradients::FINITE_DIFFERENCE_STEP, &mThread);
            }
            if (!gradient)
                return std::nullopt;

            const double energy = *r->total;
            latest = std::move(r);
            return Optimise::Point{energy, *gradient};
        };

        auto OnStep = [&](const Molecule &molecule, const Optimise::Step &step) {
            const auto x = (double) step.iteration;
            Progress::Report(Progress::ENERGY_PLOT, "E(geometry)", x, step.energy);
            Progress::Report(Progress::CONVERGENCE_PLOT, "max force", x, step.maxForce);
            Progress::Report(Progress::CONVERGENCE_PLOT, "RMS force", x, step.rmsForce);
            if (!step.converged)
                Progress::Report(Progress::CONVERGENCE_PLOT, "max step", x, step.maxStep);
            std::lock_guard<std::mutex> lock(mGeometryMutex);
            mGeometryUpdate = std::make_shared<const Molecule>(molecule);
        };

        //Start the quantum optimisation from the UFF minimum, which costs milliseconds and usually saves geometries
        Molecule initial = start;
        if (settings.preOptimiseUFF) {
            try {
                const ForceField::MinimiseResult relaxed = ForceField::MinimiseUFF(start, {}, &mConsole, &mThread);
                if (mThread.ShouldStop())
                    return;
                initial = relaxed.geometry;
                record.optimisation->forceFieldGeometry = std::make_shared<const Molecule>(initial);
                record.optimisation->forceFieldIterations = relaxed.iterations;
                record.optimisation->forceFieldConverged = relaxed.Converged();
                mConsole << '\n';
                std::lock_guard<std::mutex> lock(mGeometryMutex);
                mGeometryUpdate = record.optimisation->forceFieldGeometry;
            } catch (const std::exception &e) {
                mConsole << "The UFF pre-optimisation was skipped: " << e.what() << "\n\n";
            }
        }

        Optimise::Settings optimiser;
        optimiser.criteria = Optimise::GetCriteria(settings.optConvergence);
        optimiser.maxIterations = settings.optMaxGeometries;
        const Optimise::Result result = Optimise::GDIIS(initial, Evaluate, optimiser, &mThread, &mConsole, OnStep);

        //The cached RHF solution is of some geometry of the optimisation but keyed by the starting molecule
        mRHFCache.reset();

        if (mThread.ShouldStop())
            return;
        if (!latest || result.history.empty()) {
            record.status = RecordStatus::Failed;
            record.message = "The first geometry could not be calculated";
            return;
        }

        OptimisationSummary summary = std::move(*record.optimisation);
        summary.converged = result.Converged();
        summary.steps = result.history;

        record = std::move(*latest);
        record.geometry = std::make_shared<const Molecule>(result.geometry);
        record.optimisation = std::move(summary);

        const std::string geometries = std::to_string(result.history.size()) + " geometries";
        const std::string gradients = std::string(analytic ? "analytic gradients" : "finite-difference gradients") +
                                      (record.optimisation->forceFieldGeometry ? ", from the UFF geometry" : "");
        switch (result.status) {
            case Optimise::Status::Converged:
                record.message = "Geometry converged after " + geometries + " (GDIIS, " + gradients + ")";
                break;
            case Optimise::Status::MaxIterations:
                record.status = RecordStatus::NotConverged;
                record.message = "The geometry did not converge in " + geometries + "; the energy is of the last one";
                break;
            case Optimise::Status::Failed:
                record.status = RecordStatus::Failed;
                record.message = "A geometry could not be calculated after " + geometries + " (e.g. its SCF or "
                                 "coupled cluster equations did not converge)";
                break;
        }
    }

    std::shared_ptr<const Molecule> CalculationSession::TakeGeometryUpdate() {
        std::lock_guard<std::mutex> lock(mGeometryMutex);
        return std::exchange(mGeometryUpdate, nullptr);
    }

    void CalculationSession::OnProgress(std::string_view plot, std::string_view series, double x, double y) {
        {
            std::lock_guard<std::mutex> lock(mSeriesMutex);
            auto it = std::ranges::find_if(mSeries, [&](const LiveSeries &s) {
                return s.plot == plot && s.name == series;
            });
            if (it == mSeries.end()) {
                mSeries.push_back({std::string(plot), std::string(series), {}, {}});
                it = std::prev(mSeries.end());
            }
            it->x.push_back(x);
            it->y.push_back(y);
        }
        mSeriesVersion++;
    }

    bool CalculationSession::CopyLiveSeries(uint64_t &version, std::vector<LiveSeries> &out) const {
        const uint64_t current = mSeriesVersion.load();
        if (current == version)
            return false;
        std::lock_guard<std::mutex> lock(mSeriesMutex);
        out = mSeries;
        version = current;
        return true;
    }

    const CalculationRecord *CalculationSession::FindRecord(uint32_t id) const {
        const auto it = std::ranges::find(mHistory, id, &CalculationRecord::id);
        return it == mHistory.end() ? nullptr : &*it;
    }

    void CalculationSession::RemoveRecord(uint32_t id) {
        std::erase_if(mHistory, [id](const CalculationRecord &r) { return r.id == id; });
    }

    void CalculationSession::ClearHistory() {
        mHistory.clear();
    }

    bool CalculationSession::ExportCSV(const std::string &path, std::string &error) const {
        std::ofstream out(path);
        if (!out.is_open()) {
            error = "Cannot open " + path + " for writing";
            return false;
        }
        out << std::setprecision(12);
        out << "id,molecule,formula,method,reference,basis,cabs,seed,status,total_Eh,correlation_Eh,seconds,"
                "components,message\n";
        for (const CalculationRecord &r: mHistory) {
            std::ostringstream components;
            components << std::setprecision(12);
            for (size_t i = 0; i < r.components.size(); i++)
                components << (i ? "; " : "") << r.components[i].label << " = " << r.components[i].value;

            out << r.id << ',' << CSVField(r.moleculeName) << ',' << CSVField(r.formula) << ','
                    << CSVField(r.Name()) << ',' << GetInfo(r.reference).shortName << ',' << CSVField(r.basis) << ','
                    << CSVField(r.cabs) << ',' << (r.seed ? std::to_string(*r.seed) : "") << ','
                    << RecordStatusName(r.status) << ',';
            if (r.total)
                out << *r.total;
            out << ',';
            if (const auto corr = r.CorrelationEnergy())
                out << *corr;
            out << ',' << r.seconds << ',' << CSVField(components.str()) << ',' << CSVField(r.message) << '\n';
        }
        if (!out) {
            error = "Failed writing " + path;
            return false;
        }
        return true;
    }

    bool CalculationSession::UpdateConsole(std::string &text) const {
        const size_t before = text.size();
        mConsoleBuffer.ReadFrom(before, text);
        return text.size() != before;
    }

    void CalculationSession::ClearConsole() {
        if (IsRunning())
            return;
        mConsoleBuffer.Clear();
        mConsoleGeneration++;
    }
}
