#pragma once

#include <chrono>
#include <string>

//Wall-clock timing of named regions, accumulated over the whole process:
//  { SCESS_PROFILE_SCOPE("RCCSD/T2 ladder"); ... }
//Regions are only timed while profiling is enabled, so a disabled region costs a single load. Nested regions are
//timed inclusively. A region should be coarse enough that two clock reads are negligible against it (a whole cycle
//of a QMC calculation, not a single spawning attempt).
namespace SCESS::Profile {
    //
    //
    void SetEnabled(bool enabled);
    bool IsEnabled();
    //
    //Adds one call of the region, thread-safe
    void Record(const char *name, double seconds);
    void Reset();
    //
    //Every region in the order it was first recorded with its number of calls, total and mean time, followed by the
    //peak resident memory of the process
    std::string Report();
    //
    //Peak resident memory of the process in bytes
    size_t PeakResidentBytes();
    //
    //
    class ScopedTimer {
    public:
        explicit ScopedTimer(const char *name) : mName(IsEnabled() ? name : nullptr) {
            if (mName)
                mStart = std::chrono::steady_clock::now();
        }

        ~ScopedTimer() {
            if (mName)
                Record(mName, std::chrono::duration<double>(std::chrono::steady_clock::now() - mStart).count());
        }

        ScopedTimer(const ScopedTimer &) = delete;
        ScopedTimer &operator=(const ScopedTimer &) = delete;

    private:
        const char *mName;
        std::chrono::steady_clock::time_point mStart;
    };
    //
    //Times consecutive stages of a long function: each Next ends the current stage and starts the next, and the
    //destructor ends the last one
    //  Profile::Sections sections;
    //  sections.Next("Method/Stage 1"); ...
    //  sections.Next("Method/Stage 2"); ...
    class Sections {
    public:
        Sections() = default;

        ~Sections() { Stop(); }

        void Next(const char *name) {
            if (!IsEnabled())
                return;
            const auto now = std::chrono::steady_clock::now();
            if (mName)
                Record(mName, std::chrono::duration<double>(now - mStart).count());
            mName = name;
            mStart = now;
        }

        void Stop() {
            if (mName)
                Record(mName, std::chrono::duration<double>(std::chrono::steady_clock::now() - mStart).count());
            mName = nullptr;
        }

        Sections(const Sections &) = delete;
        Sections &operator=(const Sections &) = delete;

    private:
        const char *mName = nullptr;
        std::chrono::steady_clock::time_point mStart;
    };
    //
    //
}

#define SCESS_PROFILE_CONCAT_IMPL(a, b) a##b
#define SCESS_PROFILE_CONCAT(a, b) SCESS_PROFILE_CONCAT_IMPL(a, b)
#define SCESS_PROFILE_SCOPE(name) \
    const ::SCESS::Profile::ScopedTimer SCESS_PROFILE_CONCAT(scessProfileTimer_, __LINE__)(name)
