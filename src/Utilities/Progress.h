#pragma once

#include <functional>
#include <string_view>

//Live progress of a calculation, e.g. for the viewer's convergence plots:
//  Progress::Report("Energy", "E(RHF)", iteration, energy);
//Reports go to the sink installed on the calling thread with a ScopedSink, so the iterative methods need no extra
//parameters and cost a single thread-local load when nothing is listening (the command line driver). Reports must be
//made from the thread running the calculation, not from its worker threads.
namespace SCESS::Progress {
    //
    //
    struct Point {
        //The plot the point belongs to; points of different series on one plot share its axes
        std::string_view plot;
        //The series (line) on that plot
        std::string_view series;
        double x = 0.0;
        double y = 0.0;
    };
    //
    using Sink = std::function<void(const Point &)>;
    //
    //Plot names shared by the methods and the viewer
    inline constexpr std::string_view ENERGY_PLOT = "Energy";
    //Positive quantities which should fall to zero (|dE|, residual norms); plotted on a log scale
    inline constexpr std::string_view CONVERGENCE_PLOT = "Convergence";
    //Projected energies of the QMC methods against the report cycle
    inline constexpr std::string_view QMC_PLOT = "QMC";
    //Explicitly correlated (F12) contributions to the QMC energies against the report cycle
    inline constexpr std::string_view F12_PLOT = "F12";
    //Excip/walker populations of the QMC methods against the report cycle
    inline constexpr std::string_view POPULATION_PLOT = "Population";
    //
    //Whether a sink is installed on the calling thread
    bool IsListening();
    //
    void Report(const Point &point);
    //
    inline void Report(std::string_view plot, std::string_view series, double x, double y) {
        if (IsListening())
            Report(Point{plot, series, x, y});
    }
    //
    //Installs a sink on the calling thread for its lifetime, restoring the previous one afterwards
    class ScopedSink {
    public:
        explicit ScopedSink(Sink sink);
        ~ScopedSink();

        ScopedSink(const ScopedSink &) = delete;
        ScopedSink &operator=(const ScopedSink &) = delete;

    private:
        Sink mPrevious;
    };
    //
    //
}
