#include "Profiler.h"
//
#include <atomic>
#include <fmt/format.h>
#include <mutex>
#include <unordered_map>
#ifdef _WIN32
#include <windows.h>
#include <psapi.h>
#else
#include <sys/resource.h>
#endif
#include <vector>

//
//
namespace SCESS::Profile {
    //
    //
    namespace {
        struct Region {
            std::string name;
            size_t calls = 0;
            double seconds = 0.0;
        };

        struct Registry {
            std::mutex mutex;
            std::vector<Region> regions;
            std::unordered_map<std::string, size_t> indices;
        };

        Registry &GetRegistry() {
            static Registry registry;
            return registry;
        }

        std::atomic<bool> gEnabled{false};
    }
    //
    //
    void SetEnabled(bool enabled) {
        gEnabled.store(enabled, std::memory_order_relaxed);
    }
    //
    bool IsEnabled() {
        return gEnabled.load(std::memory_order_relaxed);
    }
    //
    void Record(const char *name, double seconds) {
        Registry &registry = GetRegistry();
        std::lock_guard lock(registry.mutex);
        auto [it, inserted] = registry.indices.try_emplace(name, registry.regions.size());
        if (inserted)
            registry.regions.push_back({name});
        Region &region = registry.regions[it->second];
        region.calls++;
        region.seconds += seconds;
    }
    //
    void Reset() {
        Registry &registry = GetRegistry();
        std::lock_guard lock(registry.mutex);
        registry.regions.clear();
        registry.indices.clear();
    }
    //
    size_t PeakResidentBytes() {
#ifdef _WIN32
        //The peak working set: the process's peak resident memory
        PROCESS_MEMORY_COUNTERS counters{};
        if (!GetProcessMemoryInfo(GetCurrentProcess(), &counters, sizeof(counters)))
            return 0;
        return (size_t) counters.PeakWorkingSetSize;
#else
        rusage usage{};
        if (getrusage(RUSAGE_SELF, &usage) != 0)
            return 0;
#ifdef __APPLE__
        return (size_t) usage.ru_maxrss;
#else
        //Linux reports kilobytes
        return (size_t) usage.ru_maxrss * 1024;
#endif
#endif
    }
    //
    std::string Report() {
        Registry &registry = GetRegistry();
        std::lock_guard lock(registry.mutex);

        size_t width = 6;
        for (const Region &region: registry.regions)
            width = std::max(width, region.name.size());

        std::string report = fmt::format("--- Timings (wall clock, nested regions are inclusive) ---\n"
                                         "  {:<{}}  {:>9}  {:>12}  {:>12}\n",
                                         "Region", width, "Calls", "Total / s", "Mean / ms");
        for (const Region &region: registry.regions)
            report += fmt::format("  {:<{}}  {:>9}  {:>12.4f}  {:>12.4f}\n", region.name, width, region.calls,
                                  region.seconds, 1000.0 * region.seconds / (double) region.calls);
        report += fmt::format("  Peak resident memory: {:.2f} GiB\n",
                              (double) PeakResidentBytes() / (1024.0 * 1024.0 * 1024.0));
        return report;
    }
    //
    //
}
