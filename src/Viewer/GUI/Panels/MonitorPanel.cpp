#include "Panels.h"
//
#include <algorithm>
#include <ImGui/imgui.h>
#include <implot.h>
//
#include "Utilities/Progress.h"
#include "Viewer/GUI/Theme.h"
#include "Viewer/GUI/Widgets.h"

namespace SCESS::Viewer {
    namespace {
        struct PlotDescription {
            std::string_view name;
            const char *title;
            const char *xLabel;
            const char *yLabel;
            bool logY;
        };

        //The plots have no titles (to leave room for the data); the y axis label says what they show
        constexpr PlotDescription PLOTS[] = {
            {Progress::ENERGY_PLOT, "##energy", "Iteration", "Energy / Eh", false},
            {Progress::CONVERGENCE_PLOT, "##convergence", "Iteration", "Convergence", true},
            {Progress::QMC_PLOT, "##qmc", "Report cycle", "Energy / Eh", false},
            {Progress::F12_PLOT, "##f12", "Report cycle", "F12 energy / Eh", false},
            {Progress::POPULATION_PLOT, "##population", "Report cycle", "Population", true},
        };
    }

    void MonitorPanel::Draw(ViewerContext &ctx) {
        if (!ctx.showMonitor)
            return;
        SetNextPanelClass();
        if (!ImGui::Begin(PanelName::MONITOR, &ctx.showMonitor)) {
            ImGui::End();
            return;
        }

        CalculationSession &session = ctx.session;
        session.CopyLiveSeries(mVersion, mSeries);

        if (mSeries.empty()) {
            Widgets::ColouredWrappedText(Theme::Colour::Muted,
                                         session.IsRunning()
                                             ? "Waiting for the first iteration..."
                                             : "Convergence and QMC plots of the running calculation appear here.");
            ImGui::End();
            return;
        }

        ImGui::Checkbox("Follow", &mFollow);
        Widgets::ItemTooltip("Keep every point in view as new ones arrive; turn off to pan and zoom freely");
        ImGui::SameLine();
        ImGui::AlignTextToFramePadding();
        ImGui::TextDisabled("%s%s", session.LiveSeriesDescription().c_str(), session.IsRunning() ? " (running)" : "");

        //One plot for each kind of series received, in a fixed order
        std::vector<const PlotDescription *> plots;
        for (const PlotDescription &plot: PLOTS)
            if (std::ranges::any_of(mSeries, [&plot](const LiveSeries &s) { return s.plot == plot.name; }))
                plots.push_back(&plot);
        if (plots.empty()) {
            ImGui::End();
            return;
        }

        const float spacing = ImGui::GetStyle().ItemSpacing.y;
        const float height = std::max((ImGui::GetContentRegionAvail().y - spacing * (float) (plots.size() - 1)) /
                                      (float) plots.size(), ImGui::GetFontSize() * 8.0f);
        const ImPlotAxisFlags fit = mFollow ? ImPlotAxisFlags_AutoFit : ImPlotAxisFlags_None;

        for (const PlotDescription *plot: plots) {
            if (!ImPlot::BeginPlot(plot->title, {-1.0f, height}, ImPlotFlags_NoTitle))
                continue;
            ImPlot::SetupAxes(plot->xLabel, plot->yLabel, fit, fit);
            if (plot->logY)
                ImPlot::SetupAxisScale(ImAxis_Y1, ImPlotScale_Log10);
            ImPlot::SetupLegend(ImPlotLocation_North, ImPlotLegendFlags_Outside | ImPlotLegendFlags_Horizontal);

            for (const LiveSeries &s: mSeries) {
                if (s.plot != plot->name || s.x.empty())
                    continue;
                //Log axes cannot show zero or negative values
                if (plot->logY) {
                    std::vector<double> x, y;
                    for (size_t i = 0; i < s.y.size(); i++)
                        if (s.y[i] > 0.0) {
                            x.push_back(s.x[i]);
                            y.push_back(s.y[i]);
                        }
                    ImPlot::PlotLine(s.name.c_str(), x.data(), y.data(), (int) x.size());
                } else
                    ImPlot::PlotLine(s.name.c_str(), s.x.data(), s.y.data(), (int) s.x.size());
            }
            ImPlot::EndPlot();
        }

        ImGui::End();
    }
}
