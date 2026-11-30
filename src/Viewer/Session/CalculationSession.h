#pragma once
//
#include <atomic>
#include <chrono>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <sstream>
#include <streambuf>
#include <string>
#include <vector>
//
#include "Dahlia/Tools/Threading.h"
//
#include "Quantum/Basis/BasisSet.h"
#include "Quantum/HF/HF.h"
#include "Quantum/HF/QED/QED.h"
#include "Quantum/Integrals/Integrals.h"
#include "Quantum/Molecule.h"
#include "Viewer/Session/CalculationRecord.h"
#include "Viewer/Session/Methods.h"

namespace SCESS::Viewer {
    //
    //
    //A string buffer which may be written to by the calculation thread while the UI thread reads it. It has no put
    //area so that every write goes through the locked overflow/xsputn.
    class SyncStringBuf : public std::streambuf {
    public:
        //Appends the text written since `offset` (a size previously returned) and returns the new size. The text
        //before offset is assumed unchanged, so the UI thread only copies what is new.
        size_t ReadFrom(size_t offset, std::string &out) const;

        void Clear();

    protected:
        int_type overflow(int_type ch) override;
        std::streamsize xsputn(const char *s, std::streamsize n) override;

    private:
        mutable std::mutex mMutex;
        std::string mData;
    };
    //
    //DH::Thread::Stop() blocks until the worker joins. This lets the UI request a stop and keep rendering; the
    //worker still reports completion with MarkAsFinished() and is joined by the next Start() or the destructor.
    class CalculationThread : public DH::Thread {
    public:
        void RequestStop() { mThreadRequestStop.store(true); }

        [[nodiscard]] bool IsStopping() const { return IsRunning() && ShouldStop(); }
    };
    //
    //What to calculate; edited by the setup panel
    struct CalculationSettings {
        Reference reference = Reference::RHF;
        Method method = Method::None;
        std::string basis = "STO-3G";
        //The complementary auxiliary basis set of the F12 methods
        std::string cabs;
        //Until the user picks a CABS, it follows the recommended CABS of the orbital basis set
        bool cabsFollowsBasis = true;
        DFTGridRes dftGrid = DFTGridRes::Medium;
        //Dirac-Hartree-Fock: include the (SS|SS) integrals, and the Gaussian (rather than point) nuclear model
        bool dhfIncludeSSSS = true;
        bool dhfGaussianNucleus = false;
        //Dirac-Hartree-Fock QED corrections: the vacuum polarisation and self-energy potentials, and whether the
        //spinors are relaxed with them (otherwise first order only)
        HF::QEDVacuumPolarisation qedVacuumPolarisation = HF::QEDVacuumPolarisation::None;
        HF::QEDSelfEnergy qedSelfEnergy = HF::QEDSelfEnergy::None;
        bool qedRelax = true;
        //Dirac-Coulomb correlated methods: frozen core electrons (spinors), and whether to leave out the virtual
        //spinors above dcVirtualCutoff (hartrees)
        int dcFrozenCore = 0;
        bool dcUseVirtualCutoff = false;
        double dcVirtualCutoff = 10.0;
        //Reuse the last RHF solution (and its integrals) when it is for the same molecule and basis set
        bool reuseSCF = true;
        double scfConvergence = 1E-10;
        int scfMaxIterations = 100;
        //CC(n): the excitation level and the perturbative (n+1) correction
        int ccLevel = 4;
        bool ccPerturbative = false;
        //Net charge and multiplicity (0 = the lowest) of the molecule. A multiplicity applies to UHF and the CAS
        //methods only.
        int charge = 0;
        int multiplicity = 0;
        //CASCI / CASSCF: the active space, the state, the active orbitals ("" for those after the inactive ones, or
        //1-based numbers of the starting orbitals, e.g. "5,6,7,8") and the CASSCF convergence
        //One-particle densities: natural orbitals and density isosurfaces (the Lambda equations for CCSD)
        bool densities = false;
        //Excited states: the number of each spin (0 for none) and/or every state up to excitedEmax eV (0 for no
        //limit), of the spins of excitedSpin (0 singlets, 1 triplets, 2 both; the CAS methods use the multiplicity)
        int excitedRoots = 0;
        double excitedEmax = 0.0;
        int excitedSpin = 0;
        int casElectrons = 2;
        int casOrbitals = 2;
        int casRoot = 0;
        std::string casActiveOrbitals;
        double mcscfConvergence = 1e-8;
        int mcscfMaxIterations = 100;
        bool mcscfStabilityCheck = true;
        //QMC methods: a fixed seed gives a reproducible result
        bool fixedSeed = false;
        uint64_t seed = 1;
        //Optimise the geometry (GDIIS) rather than calculate the energy of the current one
        bool optimiseGeometry = false;
        //Relax the geometry with the UFF force field before the quantum optimisation
        bool preOptimiseUFF = false;
        Optimise::Convergence optConvergence = Optimise::Convergence::Normal;
        //Most geometries evaluated
        int optMaxGeometries = 50;
    };
    //
    //A line of a live plot, e.g. "E(RHF)" on the "Energy" plot (see Utilities/Progress.h)
    struct LiveSeries {
        std::string plot;
        std::string name;
        std::vector<double> x, y;
    };
    //
    //
    //The state of the viewer that is not drawing: the molecule, the calculation settings, the calculation thread and
    //everything it produces (the console output, the live plots and the results history)
    class CalculationSession {
    public:
        CalculationSession();
        ~CalculationSession();

        CalculationSession(const CalculationSession &) = delete;
        CalculationSession &operator=(const CalculationSession &) = delete;

        //Called once per frame on the UI thread; collects a finished calculation into the history
        void Update();

        // -- Molecule --
        //Replaces the molecule (not while a calculation is running)
        void SetMolecule(Molecule molecule, std::string name);
        //As above, sharing an existing molecule (e.g. the geometry of a record); the same molecule is not replaced
        void SetMolecule(std::shared_ptr<const Molecule> molecule, std::string name);
        //Moves the atoms of the molecule (e.g. as the force field relaxes it), keeping its name; the molecule
        //should have the same atoms (not while a calculation is running)
        void UpdateGeometry(std::shared_ptr<const Molecule> molecule);
        [[nodiscard]] const Molecule *GetMolecule() const { return mMolecule.get(); }
        [[nodiscard]] std::shared_ptr<const Molecule> GetMoleculePtr() const { return mMolecule; }
        [[nodiscard]] const std::string &GetMoleculeName() const { return mMoleculeName; }
        //Changes whenever the molecule is replaced
        [[nodiscard]] uint64_t GetMoleculeVersion() const { return mMoleculeVersion; }

        // -- Settings --
        [[nodiscard]] CalculationSettings &Settings() { return mSettings; }
        [[nodiscard]] const CalculationSettings &Settings() const { return mSettings; }
        //Selects the recommended CABS of the orbital basis set if the CABS follows it and there is one
        void UpdateDefaultCABS();
        //The number of (spherical or Cartesian) basis functions of a basis set on the molecule, or an error
        //message if the basis set does not cover every element. Cached per molecule.
        struct BasisSize {
            size_t functions = 0;
            size_t shells = 0;
            //Spinor functions (per component) of Dirac-Hartree-Fock: 4l + 2 for every shell
            size_t spinors = 0;
            std::string error;
        };
        [[nodiscard]] const BasisSize &GetBasisSize(const std::string &basis) const;
        //Problems which prevent the current settings from being run
        [[nodiscard]] std::vector<std::string> Problems() const;
        //Things worth knowing before running the current settings (e.g. a very large CI space)
        [[nodiscard]] std::vector<std::string> Warnings() const;
        //Whether the next calculation will reuse the cached RHF solution
        [[nodiscard]] bool WillReuseSCF() const;
        //Electrons of the molecule with the charge of the settings, and the multiplicity in use (that of the
        //settings, or the lowest)
        [[nodiscard]] long Electrons() const;
        [[nodiscard]] int Multiplicity() const;

        // -- Running --
        [[nodiscard]] bool CanStart() const { return !IsRunning() && Problems().empty(); }
        void Start();
        void RequestStop();
        [[nodiscard]] bool IsRunning() const { return mThread.IsRunning(); }
        [[nodiscard]] bool IsStopping() const { return mThread.IsStopping(); }
        //Seconds since the running (or last) calculation started
        [[nodiscard]] double ElapsedSeconds() const;
        //e.g. "CCSD(T) / cc-pVDZ on Water"
        [[nodiscard]] const std::string &RunningDescription() const { return mRunningDescription; }

        //The geometry to show while an optimisation runs (each new geometry) and once it finishes (the session's
        //molecule, which an optimisation replaces with its optimised geometry). Null when there is no new one.
        [[nodiscard]] std::shared_ptr<const Molecule> TakeGeometryUpdate();

        // -- Results --
        [[nodiscard]] const std::vector<CalculationRecord> &History() const { return mHistory; }
        [[nodiscard]] const CalculationRecord *FindRecord(uint32_t id) const;
        void RemoveRecord(uint32_t id);
        void ClearHistory();
        //Set when a calculation is added to the history; the results panel selects it
        [[nodiscard]] std::optional<uint32_t> TakeNewRecord() { return std::exchange(mNewRecord, std::nullopt); }
        //Writes the history as CSV. Returns false and sets error on failure.
        bool ExportCSV(const std::string &path, std::string &error) const;

        // -- Console --
        //Appends the console output written since `text` was last brought up to date (text must hold everything
        //before that, i.e. be reset whenever GetConsoleGeneration() changes); returns true if anything was added
        bool UpdateConsole(std::string &text) const;
        void ClearConsole();
        //Changes when the console is cleared, so readers know to start again
        [[nodiscard]] uint64_t GetConsoleGeneration() const { return mConsoleGeneration; }

        // -- Live plots --
        //Copies the live series if they changed since `version`; returns true if they were copied
        bool CopyLiveSeries(uint64_t &version, std::vector<LiveSeries> &out) const;
        //The calculation the live series belong to
        [[nodiscard]] const std::string &LiveSeriesDescription() const { return mLiveDescription; }

    private:
        //The RHF solution of the last RHF calculation, reused by correlated calculations on the same molecule and
        //basis set. Only the calculation thread touches it while a calculation runs.
        struct RHFCache {
            uint64_t moleculeVersion = 0;
            std::string basis;
            double convergence = 0.0;
            int charge = 0;
            HF::HF_Wfn wfn;
            Integrals::MolInts mints;
        };

        void Run(CalculationSettings settings, std::shared_ptr<const Molecule> molecule, CalculationRecord record);
        //Fills the record with the calculation's energies and orbitals; scfOut receives the RHF or UHF wavefunction
        void RunConventional(const CalculationSettings &settings, const Molecule &molecule, CalculationRecord &record,
                             HF::HF_Wfn *scfOut = nullptr);
        void RunF12(const CalculationSettings &settings, const Molecule &molecule, CalculationRecord &record);
        void RunMCSCF(const CalculationSettings &settings, const Molecule &molecule, CalculationRecord &record);
        //GDIIS geometry optimisation with the settings' method, leaving the calculation at the last geometry in record
        void RunOptimisation(CalculationSettings settings, const Molecule &start, CalculationRecord &record);
        const HF::HF_Wfn &RunRHF(const CalculationSettings &settings, const Molecule &molecule,
                                 const BasisSet &basis, uint64_t moleculeVersion, const Integrals::MolInts *&mints);
        void OnProgress(std::string_view plot, std::string_view series, double x, double y);

        std::shared_ptr<const Molecule> mMolecule;
        std::string mMoleculeName;
        uint64_t mMoleculeVersion = 0;

        CalculationSettings mSettings;
        mutable std::map<std::string, BasisSize> mBasisSizes;
        mutable uint64_t mBasisSizesVersion = ~0ull;

        CalculationThread mThread;
        std::chrono::steady_clock::time_point mStartTime, mEndTime;
        std::string mRunningDescription;
        //Written by the calculation thread before it finishes, collected by Update()
        std::optional<CalculationRecord> mPendingRecord;
        bool mCollected = true;

        std::mutex mGeometryMutex;
        std::shared_ptr<const Molecule> mGeometryUpdate;

        std::unique_ptr<RHFCache> mRHFCache;
        //A copy of the cache's key for the UI thread, updated when a calculation is collected
        struct RHFCacheKey {
            uint64_t moleculeVersion = 0;
            std::string basis;
            double convergence = 0.0;
            int charge = 0;
        };
        std::optional<RHFCacheKey> mRHFCacheKey;

        std::vector<CalculationRecord> mHistory;
        uint32_t mNextRecordId = 1;
        std::optional<uint32_t> mNewRecord;

        SyncStringBuf mConsoleBuffer;
        std::stringstream mConsole;
        uint64_t mConsoleGeneration = 0;

        mutable std::mutex mSeriesMutex;
        std::vector<LiveSeries> mSeries;
        std::atomic<uint64_t> mSeriesVersion = 0;
        std::string mLiveDescription;
    };
    //
    //
}
