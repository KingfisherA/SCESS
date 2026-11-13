#include "Panels.h"
//
#include <algorithm>
#include <cctype>
#include <fstream>
#include <ImGui/imgui.h>
//
#include "Viewer/GUI/Theme.h"
#include "Viewer/GUI/Widgets.h"

namespace SCESS::Viewer {
    namespace {
        bool LineContains(std::string_view line, std::string_view filter) {
            const auto it = std::search(line.begin(), line.end(), filter.begin(), filter.end(), [](char a, char b) {
                return std::tolower((unsigned char) a) == std::tolower((unsigned char) b);
            });
            return it != line.end();
        }
    }

    void ConsolePanel::Refresh(ViewerContext &ctx) {
        CalculationSession &session = ctx.session;
        if (mGeneration != session.GetConsoleGeneration()) {
            mGeneration = session.GetConsoleGeneration();
            mText.clear();
            mLineStarts.assign(1, 0);
            mFilteredLines.clear();
            mFilteredUpTo = 0;
        }

        const size_t before = mText.size();
        if (!session.UpdateConsole(mText))
            return;
        for (size_t i = before; i < mText.size(); i++)
            if (mText[i] == '\n')
                mLineStarts.push_back(i + 1);
        if (mAutoScroll)
            mScrollToBottom = true;
    }

    bool ConsolePanel::Save(const std::string &path, std::string &error) const {
        std::ofstream out(path);
        if (!out.is_open()) {
            error = "Cannot open " + path + " for writing";
            return false;
        }
        out << mText;
        if (!out) {
            error = "Failed writing " + path;
            return false;
        }
        return true;
    }

    void ConsolePanel::Draw(ViewerContext &ctx) {
        //Keep up with the output even while hidden so it is complete when shown
        Refresh(ctx);

        if (!ctx.showConsole)
            return;
        SetNextPanelClass();
        if (!ImGui::Begin(PanelName::CONSOLE, &ctx.showConsole)) {
            ImGui::End();
            return;
        }

        // -- Toolbar --
        ImGui::Checkbox("Auto-scroll", &mAutoScroll);
        ImGui::SameLine();
        ImGui::SetNextItemWidth(ImGui::GetFontSize() * 12.0f);
        ImGui::InputTextWithHint("##filter", "Filter lines", mFilter, sizeof(mFilter));
        ImGui::SameLine();
        if (ImGui::Button("Copy"))
            Widgets::CopyToClipboard(mText);
        ImGui::SameLine();
        if (ImGui::Button("Save..."))
            if (const auto path = Widgets::SaveFileDialog("txt,log", "txt")) {
                std::string error;
                mMessage = Save(*path, error) ? "Saved " + *path : error;
            }
        ImGui::SameLine();
        ImGui::BeginDisabled(ctx.session.IsRunning());
        if (ImGui::Button("Clear"))
            ctx.session.ClearConsole();
        ImGui::EndDisabled();
        if (!mMessage.empty()) {
            ImGui::SameLine();
            ImGui::TextDisabled("%s", mMessage.c_str());
        }

        // -- Lines --
        //The last line start is the end of the text (or the start of an unterminated line)
        const size_t lineCount = mLineStarts.size();
        auto Line = [this, lineCount](size_t i) -> std::string_view {
            const size_t start = mLineStarts[i];
            const size_t end = i + 1 < lineCount ? mLineStarts[i + 1] - 1 : mText.size();
            return std::string_view(mText).substr(start, end - start);
        };

        const std::string_view filter = mFilter;
        if (filter != mLastFilter) {
            mLastFilter = filter;
            mFilteredLines.clear();
            mFilteredUpTo = 0;
        }
        if (!filter.empty()) {
            //Only the lines added since the last frame need checking, and the last line, which may have grown.
            //mFilteredUpTo is the number of complete lines already checked.
            while (!mFilteredLines.empty() && mFilteredLines.back() >= mFilteredUpTo)
                mFilteredLines.pop_back();
            for (size_t i = mFilteredUpTo; i < lineCount; i++)
                if (LineContains(Line(i), filter))
                    mFilteredLines.push_back(i);
            mFilteredUpTo = lineCount > 0 ? lineCount - 1 : 0;
        }

        ImGui::PushStyleColor(ImGuiCol_ChildBg, {0.075f, 0.08f, 0.09f, 1.0f});
        if (ImGui::BeginChild("##consoleText", {0, 0}, ImGuiChildFlags_Borders,
                              ImGuiWindowFlags_HorizontalScrollbar)) {
            ImGui::PushFont(Theme::MonoFont(), 0.0f);
            ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, {ImGui::GetStyle().ItemSpacing.x, 1.0f});
            const int shown = filter.empty() ? (int) lineCount : (int) mFilteredLines.size();
            ImGuiListClipper clipper;
            clipper.Begin(shown);
            while (clipper.Step())
                for (int row = clipper.DisplayStart; row < clipper.DisplayEnd; row++) {
                    const std::string_view line = Line(filter.empty() ? (size_t) row : mFilteredLines[row]);
                    //Highlight warnings and failures
                    const bool bad = line.find("!!!") != std::string_view::npos ||
                                     line.find("failed") != std::string_view::npos ||
                                     line.find("Failed") != std::string_view::npos;
                    if (bad)
                        ImGui::PushStyleColor(ImGuiCol_Text, Theme::Colour::Error);
                    ImGui::TextUnformatted(line.data(), line.data() + line.size());
                    if (bad)
                        ImGui::PopStyleColor();
                }
            ImGui::PopStyleVar();
            ImGui::PopFont();

            //Stop following when the user scrolls up, resume at the bottom
            if (ImGui::GetScrollY() < ImGui::GetScrollMaxY() - 1.0f && ImGui::IsWindowHovered() &&
                ImGui::GetIO().MouseWheel > 0.0f)
                mAutoScroll = false;
            if (mScrollToBottom) {
                ImGui::SetScrollHereY(1.0f);
                mScrollToBottom = false;
            }
        }
        ImGui::EndChild();
        ImGui::PopStyleColor();

        ImGui::End();
    }
}
