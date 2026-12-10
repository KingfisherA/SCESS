#pragma once

#ifndef EIGEN_USE_THREADS
#error "EIGEN_USE_THREADS must be defined (in every translation unit) to evaluate tensor expressions in parallel"
#endif

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdlib>
#include <exception>
#include <mutex>
#include <vector>
#include <thread>
#include <type_traits>
#include <unsupported/Eigen/CXX11/Tensor>
#ifdef _MSC_VER
#include <intrin.h>
#endif

//Multithreaded evaluation of Eigen tensor expressions on a process-wide pool:
//  Tensor4 t = Evaluate(a + b.shuffle(...));     evaluate into a new tensor
//  Parallel(t) += 2.0 * u;                       evaluate into an existing tensor of the right size
//and loops over independent items on the same pool (ParallelForDynamic). Do not use these from inside other worker
//threads; the pool already uses every hardware thread.
namespace SCESS {
    //
    //
    //Every hardware thread, or the number in the SCESS_NUM_THREADS environment variable when it is set (to run
    //several calculations side by side). The BLAS has its own threads (VECLIB_MAXIMUM_THREADS for Accelerate,
    //OPENBLAS_NUM_THREADS or OMP_NUM_THREADS for others).
    inline int NumComputeThreads() {
        static const int nThreads = [] {
            if (const char *value = std::getenv("SCESS_NUM_THREADS"))
                if (const int n = std::atoi(value); n > 0)
                    return n;
            return static_cast<int>(std::max(1u, std::thread::hardware_concurrency()));
        }();
        return nThreads;
    }
    //
    //The persistent worker threads shared by the tensor evaluations and ParallelForDynamic, so that a parallel loop
    //does not pay for creating threads (the QMC methods run one per cycle)
    inline Eigen::ThreadPool &ComputePool() {
        static Eigen::ThreadPool pool(NumComputeThreads());
        return pool;
    }
    //
    inline const Eigen::ThreadPoolDevice &ParallelDevice() {
        static const Eigen::ThreadPoolDevice device(&ComputePool(), NumComputeThreads());
        return device;
    }
    //
    //Assignments to the returned object (=, +=, -=) are evaluated on the thread pool. The tensor must already have
    //the dimensions of the expression.
    template<class TensorType>
    auto Parallel(TensorType &t) {
        return t.device(ParallelDevice());
    }
    //
    //Evaluates a tensor expression into a new tensor on the thread pool
    template<class Expr>
    auto Evaluate(const Expr &expr) {
        using Traits = Eigen::internal::traits<Expr>;
        using Scalar = std::remove_const_t<typename Traits::Scalar>;
        constexpr int rank = Traits::NumDimensions;
        constexpr int layout = Traits::Layout;

        const Eigen::TensorEvaluator<const Expr, Eigen::ThreadPoolDevice> evaluator(expr, ParallelDevice());
        Eigen::Tensor<Scalar, rank, layout> result(evaluator.dimensions());
        result.device(ParallelDevice()) = expr;
        return result;
    }
    //
    //An already evaluated temporary (such as the result of a contraction) is returned without a copy
    template<class Scalar, int rank, int options, class IndexType>
    Eigen::Tensor<Scalar, rank, options, IndexType> Evaluate(Eigen::Tensor<Scalar, rank, options, IndexType> &&t) {
        return std::move(t);
    }
    //
    //Calls fn(item, threadIndex) for every item in [0, nItems) on the compute pool and the calling thread, handing
    //the items out in order. threadIndex is in [0, NumComputeThreads()) so it can index per-thread buffers. The
    //first exception thrown by fn stops the loop and is rethrown. Called from a pool thread (a nested loop) the
    //items run in order on that thread alone, with threadIndex 0.
    template<class Fn>
    void ParallelForDynamic(size_t nItems, Fn &&fn) {
        Eigen::ThreadPool &pool = ComputePool();
        const int nThreads = (int) std::min<size_t>(NumComputeThreads(), nItems);
        if (nThreads <= 1 || pool.CurrentThreadId() != -1) {
            for (size_t item = 0; item < nItems; item++)
                fn(item, 0);
            return;
        }

        std::atomic<size_t> next{0};
        std::exception_ptr error;
        std::mutex errorMutex;

        auto worker = [&](int thread) {
            try {
                for (size_t item; (item = next.fetch_add(1, std::memory_order_relaxed)) < nItems;)
                    fn(item, thread);
            } catch (...) {
                std::lock_guard lock(errorMutex);
                if (!error)
                    error = std::current_exception();
                next = nItems;
            }
        };

        Eigen::Barrier finished(nThreads - 1);
        for (int t = 1; t < nThreads; t++)
            pool.Schedule([&worker, &finished, t] {
                worker(t);
                finished.Notify();
            });
        worker(0);
        finished.Wait();

        if (error)
            std::rethrow_exception(error);
    }
    //
    //Threads which wait for work by spinning rather than sleeping, for a long sequence of parallel loops that are each
    //too short (a fraction of a millisecond, like a QMC cycle) for ParallelForDynamic: waking sleeping pool threads
    //costs tens of microseconds per loop. The workers start with the first loop of more than one item, and go to
    //sleep after a couple of milliseconds without work, so a team costs nothing while its loops are serial.
    class SpinningTeam {
    public:
        explicit SpinningTeam(int nThreads = NumComputeThreads()) : mThreads(std::max(nThreads, 1)) {
        }

        ~SpinningTeam() {
            mStop.store(true);
            mEpoch.fetch_add(1);
            {
                std::lock_guard lock(mSleepMutex);
                mWake.notify_all();
            }
            for (std::thread &worker: mWorkers)
                worker.join();
        }

        SpinningTeam(const SpinningTeam &) = delete;
        SpinningTeam &operator=(const SpinningTeam &) = delete;

        [[nodiscard]] int NumThreads() const { return mThreads; }

        //As ParallelForDynamic: fn(item, threadIndex) for every item, threadIndex in [0, NumThreads()). Not
        //reentrant.
        template<class Fn>
        void ParallelFor(size_t nItems, Fn &&fn) {
            if (mThreads == 1 || nItems <= 1) {
                for (size_t item = 0; item < nItems; item++)
                    fn(item, 0);
                return;
            }

            if (mWorkers.empty()) {
                //The workers start from the epoch before this loop's, however late they start running
                const uint64_t epoch = mEpoch.load();
                mWorkers.reserve(mThreads - 1);
                for (int t = 1; t < mThreads; t++)
                    mWorkers.emplace_back([this, t, epoch] { WorkerLoop(t, epoch); });
            }

            using Function = std::remove_reference_t<Fn>;
            mContext = (void *) &fn;
            mInvoke = [](void *context, size_t item, int thread) { (*static_cast<Function *>(context))(item, thread); };
            mItems = nItems;
            mError = nullptr;
            mNext.store(0, std::memory_order_relaxed);
            mRunning.store(mThreads - 1, std::memory_order_relaxed);
            //Sequentially consistent with the sleepers' count, so a worker going to sleep either sees the new epoch
            //or is counted (and woken) here
            mEpoch.fetch_add(1);
            if (mSleepers.load() > 0) {
                std::lock_guard lock(mSleepMutex);
                mWake.notify_all();
            }

            Work(0);
            while (mRunning.load(std::memory_order_acquire) != 0)
                Pause();

            if (mError)
                std::rethrow_exception(mError);
        }

    private:
        static void Pause() {
#if defined(_MSC_VER) && defined(_M_ARM64)
            __yield();
#elif defined(_MSC_VER) && defined(_M_X64)
            _mm_pause();
#elif defined(__aarch64__)
            asm volatile("yield");
#elif defined(__x86_64__)
            __builtin_ia32_pause();
#endif
        }

        void Work(int thread) {
            try {
                for (size_t item; (item = mNext.fetch_add(1, std::memory_order_relaxed)) < mItems;)
                    mInvoke(mContext, item, thread);
            } catch (...) {
                std::lock_guard lock(mErrorMutex);
                if (!mError)
                    mError = std::current_exception();
                mNext.store(mItems, std::memory_order_relaxed);
            }
        }

        void WorkerLoop(int thread, uint64_t seen) {
            //Between loops a worker spins for this many pauses, then yields its core on each check until the loop has
            //been waited for for SLEEP_AFTER, then sleeps until it is woken
            constexpr int SPINS_BEFORE_YIELD = 1 << 14;
            constexpr auto SLEEP_AFTER = std::chrono::milliseconds(2);
            while (true) {
                uint64_t epoch;
                int spins = 0;
                std::chrono::steady_clock::time_point yieldStart;
                while ((epoch = mEpoch.load(std::memory_order_acquire)) == seen) {
                    if (spins < SPINS_BEFORE_YIELD) {
                        Pause();
                        if (++spins == SPINS_BEFORE_YIELD)
                            yieldStart = std::chrono::steady_clock::now();
                        continue;
                    }
                    if (std::chrono::steady_clock::now() - yieldStart < SLEEP_AFTER) {
                        std::this_thread::yield();
                        continue;
                    }
                    std::unique_lock lock(mSleepMutex);
                    mSleepers.fetch_add(1);
                    mWake.wait(lock, [&] { return mEpoch.load() != seen; });
                    mSleepers.fetch_sub(1);
                }
                seen = epoch;
                if (mStop.load())
                    return;
                Work(thread);
                mRunning.fetch_sub(1, std::memory_order_acq_rel);
            }
        }

        const int mThreads;
        std::vector<std::thread> mWorkers;
        //The current loop, published to the workers by incrementing mEpoch
        void *mContext = nullptr;
        void (*mInvoke)(void *, size_t, int) = nullptr;
        size_t mItems = 0;
        std::atomic<size_t> mNext{0};
        std::atomic<int> mRunning{0};
        std::atomic<uint64_t> mEpoch{0};
        std::atomic<bool> mStop{false};
        std::exception_ptr mError;
        std::mutex mErrorMutex;
        //Workers that are asleep waiting for the next loop
        std::atomic<int> mSleepers{0};
        std::mutex mSleepMutex;
        std::condition_variable mWake;
    };
    //
    //
}
