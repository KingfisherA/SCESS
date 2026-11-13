#include "Widgets.h"
//
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <nfd.h>
//
#include "Viewer/GUI/Theme.h"

namespace SCESS::Viewer::Widgets {
    void HelpMarker(const char *text) {
        ImGui::SameLine();
        ImGui::TextDisabled("(?)");
        ItemTooltip(text);
    }

    void ItemTooltip(const char *text) {
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled | ImGuiHoveredFlags_DelayShort) &&
            ImGui::BeginTooltip()) {
            ImGui::PushTextWrapPos(ImGui::GetFontSize() * 28.0f);
            ImGui::TextUnformatted(text);
            ImGui::PopTextWrapPos();
            ImGui::EndTooltip();
        }
    }

    void ColouredWrappedText(const ImVec4 &colour, const char *text) {
        ImGui::PushStyleColor(ImGuiCol_Text, colour);
        ImGui::TextWrapped("%s", text);
        ImGui::PopStyleColor();
    }

    bool BeginProperties(const char *id, float labelWidth) {
        if (!ImGui::BeginTable(id, 2, ImGuiTableFlags_SizingStretchProp))
            return false;
        if (labelWidth <= 0.0f)
            labelWidth = ImGui::GetFontSize() * 8.5f;
        ImGui::TableSetupColumn("label", ImGuiTableColumnFlags_WidthFixed, labelWidth);
        ImGui::TableSetupColumn("value", ImGuiTableColumnFlags_WidthStretch);
        return true;
    }

    void PropertyRow(const char *label, const char *tooltip) {
        ImGui::TableNextRow();
        ImGui::TableSetColumnIndex(0);
        ImGui::AlignTextToFramePadding();
        ImGui::TextUnformatted(label);
        if (tooltip)
            ItemTooltip(tooltip);
        ImGui::TableSetColumnIndex(1);
        ImGui::SetNextItemWidth(-FLT_MIN);
    }

    void EndProperties() {
        ImGui::EndTable();
    }

    bool ColouredButton(const char *label, const ImVec4 &colour, const ImVec2 &size) {
        ImGui::PushStyleColor(ImGuiCol_Button, colour);
        ImGui::PushStyleColor(ImGuiCol_ButtonHovered, Theme::Lighten(colour, 0.15f));
        ImGui::PushStyleColor(ImGuiCol_ButtonActive, Theme::Lighten(colour, 0.25f));
        const bool pressed = ImGui::Button(label, size);
        ImGui::PopStyleColor(3);
        return pressed;
    }

    void EnergyText(const char *id, double hartrees, const char *format) {
        char text[64];
        std::snprintf(text, sizeof(text), format, hartrees);
        ImGui::PushID(id);
        ImGui::PushFont(Theme::MonoFont(), 0.0f);
        ImGui::TextUnformatted(text);
        ImGui::PopFont();
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayNormal))
            ImGui::SetTooltip("%s (right click to copy)", FullPrecision(hartrees).c_str());
        if (ImGui::BeginPopupContextItem("copy")) {
            if (ImGui::MenuItem("Copy"))
                CopyToClipboard(FullPrecision(hartrees));
            ImGui::EndPopup();
        }
        ImGui::PopID();
    }

    void CopyToClipboard(const std::string &text) {
        ImGui::SetClipboardText(text.c_str());
    }

    std::string FullPrecision(double value) {
        char text[64];
        std::snprintf(text, sizeof(text), "%.15g", value);
        return text;
    }

    std::string FormatDuration(double seconds) {
        char text[64];
        if (seconds < 60.0)
            std::snprintf(text, sizeof(text), "%.1f s", seconds);
        else if (seconds < 3600.0)
            std::snprintf(text, sizeof(text), "%d min %02d s", (int) seconds / 60, (int) seconds % 60);
        else
            std::snprintf(text, sizeof(text), "%d h %02d min", (int) seconds / 3600, ((int) seconds / 60) % 60);
        return text;
    }

    const EnergyUnit *EnergyUnits(int &count) {
        static const EnergyUnit UNITS[] = {
            {"hartree", 1.0, "%.8f"},
            {"kcal/mol", 627.509474, "%.4f"},
            {"kJ/mol", 2625.499639, "%.3f"},
            {"eV", 27.211386246, "%.5f"},
            {"cm^-1", 219474.6313632, "%.1f"},
        };
        count = (int) (sizeof(UNITS) / sizeof(UNITS[0]));
        return UNITS;
    }

    std::optional<std::string> OpenFileDialog(const char *filterList) {
        nfdchar_t *outPath = nullptr;
        if (NFD_OpenDialog(filterList, nullptr, &outPath) != NFD_OKAY || !outPath)
            return std::nullopt;
        std::string path = outPath;
        std::free(outPath);
        return path;
    }

    std::optional<std::string> SaveFileDialog(const char *filterList, const char *defaultExtension) {
        nfdchar_t *outPath = nullptr;
        if (NFD_SaveDialog(filterList, nullptr, &outPath) != NFD_OKAY || !outPath)
            return std::nullopt;
        std::string path = outPath;
        std::free(outPath);
        //Not every platform's dialog adds the extension of the filter
        const std::string extension = std::string(".") + defaultExtension;
        if (path.size() < extension.size() || path.compare(path.size() - extension.size(), extension.size(),
                                                           extension) != 0)
            path += extension;
        return path;
    }
}
