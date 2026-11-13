#pragma once
//
#include <optional>
#include <string>
#include <ImGui/imgui.h>

//Small building blocks shared by the panels
namespace SCESS::Viewer::Widgets {
    //
    //
    //A "(?)" marker showing text in a tooltip when hovered
    void HelpMarker(const char *text);
    //Shows text in a tooltip when the last item is hovered (also when it is disabled)
    void ItemTooltip(const char *text);
    //
    //Text in a colour, wrapped to the window
    void ColouredWrappedText(const ImVec4 &colour, const char *text);
    //
    //A two column label | widget table. Each row starts with PropertyRow(), after which the widget fills the
    //second column.
    bool BeginProperties(const char *id, float labelWidth = 0.0f);
    void PropertyRow(const char *label, const char *tooltip = nullptr);
    void EndProperties();
    //
    //A full-width coloured button
    bool ColouredButton(const char *label, const ImVec4 &colour, const ImVec2 &size = {-FLT_MIN, 0.0f});
    //
    //Selectable text of a number in the monospaced font; right click (or the context menu) copies it at full
    //precision
    void EnergyText(const char *id, double hartrees, const char *format = "%.10f");
    //
    void CopyToClipboard(const std::string &text);
    //Text of a double at full precision
    std::string FullPrecision(double value);
    //
    //"12.3 s", "2 min 05 s"...
    std::string FormatDuration(double seconds);
    //
    //Units for energy differences
    struct EnergyUnit {
        const char *name;
        //Value of one hartree in the unit
        double perHartree;
        const char *format;
    };
    const EnergyUnit *EnergyUnits(int &count);
    //
    //The native file dialogs (blocking); return nothing if cancelled
    std::optional<std::string> OpenFileDialog(const char *filterList);
    std::optional<std::string> SaveFileDialog(const char *filterList, const char *defaultExtension);
    //
    //
}
