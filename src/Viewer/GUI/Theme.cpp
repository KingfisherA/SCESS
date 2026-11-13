#include "Theme.h"
//
#include <algorithm>
#include <boost/filesystem.hpp>
//
#include "Resources/AssetFolder.h"

namespace SCESS::Viewer::Theme {
    namespace Colour {
        const ImVec4 Accent{0.33f, 0.62f, 0.90f, 1.0f};
        const ImVec4 Success{0.42f, 0.82f, 0.50f, 1.0f};
        const ImVec4 Warning{0.96f, 0.76f, 0.34f, 1.0f};
        const ImVec4 Error{0.96f, 0.42f, 0.40f, 1.0f};
        const ImVec4 Muted{0.58f, 0.61f, 0.66f, 1.0f};
        const ImVec4 Run{0.16f, 0.50f, 0.30f, 1.0f};
        const ImVec4 Stop{0.68f, 0.20f, 0.18f, 1.0f};
    }

    namespace {
        //Body text height in logical pixels at a text scale of 1
        constexpr float BASE_TEXT_SIZE = 14.5f;

        ImFont *sMonoFont = nullptr;
        float sTextScale = 1.0f;
        float sLogicalScale = 1.0f;

        ImVec4 Mix(const ImVec4 &a, const ImVec4 &b, float t) {
            return {a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t, a.z + (b.z - a.z) * t, a.w + (b.w - a.w) * t};
        }

        void ApplyFontScale() {
            const ImFont *font = ImGui::GetIO().FontDefault ? ImGui::GetIO().FontDefault : ImGui::GetIO().Fonts->Fonts[0];
            const float legacySize = font && font->LegacySize > 0.0f ? font->LegacySize : 13.0f;
            ImGui::GetStyle().FontScaleMain = BASE_TEXT_SIZE * sLogicalScale * sTextScale / legacySize;
        }

        void ApplyColours() {
            ImVec4 *c = ImGui::GetStyle().Colors;
            const ImVec4 bg{0.105f, 0.112f, 0.125f, 1.0f};
            const ImVec4 panel{0.135f, 0.143f, 0.158f, 1.0f};
            const ImVec4 frame{0.180f, 0.190f, 0.210f, 1.0f};
            const ImVec4 text{0.90f, 0.91f, 0.93f, 1.0f};
            const ImVec4 &accent = Colour::Accent;

            c[ImGuiCol_Text] = text;
            c[ImGuiCol_TextDisabled] = {0.48f, 0.50f, 0.54f, 1.0f};
            c[ImGuiCol_WindowBg] = panel;
            c[ImGuiCol_ChildBg] = {0, 0, 0, 0};
            c[ImGuiCol_PopupBg] = {0.12f, 0.128f, 0.142f, 0.98f};
            c[ImGuiCol_Border] = {0.24f, 0.25f, 0.28f, 0.60f};
            c[ImGuiCol_BorderShadow] = {0, 0, 0, 0};
            c[ImGuiCol_FrameBg] = frame;
            c[ImGuiCol_FrameBgHovered] = Mix(frame, accent, 0.18f);
            c[ImGuiCol_FrameBgActive] = Mix(frame, accent, 0.30f);
            c[ImGuiCol_TitleBg] = bg;
            c[ImGuiCol_TitleBgActive] = bg;
            c[ImGuiCol_TitleBgCollapsed] = bg;
            c[ImGuiCol_MenuBarBg] = bg;
            c[ImGuiCol_ScrollbarBg] = {0, 0, 0, 0};
            c[ImGuiCol_ScrollbarGrab] = {0.28f, 0.29f, 0.32f, 1.0f};
            c[ImGuiCol_ScrollbarGrabHovered] = {0.36f, 0.37f, 0.40f, 1.0f};
            c[ImGuiCol_ScrollbarGrabActive] = {0.44f, 0.45f, 0.48f, 1.0f};
            c[ImGuiCol_CheckMark] = accent;
            c[ImGuiCol_SliderGrab] = Mix(frame, accent, 0.75f);
            c[ImGuiCol_SliderGrabActive] = accent;
            c[ImGuiCol_Button] = {0.215f, 0.228f, 0.252f, 1.0f};
            c[ImGuiCol_ButtonHovered] = Mix(c[ImGuiCol_Button], accent, 0.35f);
            c[ImGuiCol_ButtonActive] = Mix(c[ImGuiCol_Button], accent, 0.55f);
            c[ImGuiCol_Header] = Mix(frame, accent, 0.22f);
            c[ImGuiCol_HeaderHovered] = Mix(frame, accent, 0.36f);
            c[ImGuiCol_HeaderActive] = Mix(frame, accent, 0.50f);
            c[ImGuiCol_Separator] = {0.25f, 0.26f, 0.29f, 1.0f};
            c[ImGuiCol_SeparatorHovered] = Mix(c[ImGuiCol_Separator], accent, 0.6f);
            c[ImGuiCol_SeparatorActive] = accent;
            c[ImGuiCol_ResizeGrip] = {0, 0, 0, 0};
            c[ImGuiCol_ResizeGripHovered] = Mix(frame, accent, 0.6f);
            c[ImGuiCol_ResizeGripActive] = accent;
            c[ImGuiCol_Tab] = bg;
            c[ImGuiCol_TabHovered] = Mix(panel, accent, 0.30f);
            c[ImGuiCol_TabSelected] = panel;
            c[ImGuiCol_TabSelectedOverline] = accent;
            c[ImGuiCol_TabDimmed] = bg;
            c[ImGuiCol_TabDimmedSelected] = panel;
            c[ImGuiCol_TabDimmedSelectedOverline] = {0, 0, 0, 0};
            c[ImGuiCol_DockingPreview] = Mix(panel, accent, 0.6f);
            c[ImGuiCol_DockingEmptyBg] = bg;
            c[ImGuiCol_TableHeaderBg] = {0.16f, 0.17f, 0.19f, 1.0f};
            c[ImGuiCol_TableBorderStrong] = {0.24f, 0.25f, 0.28f, 1.0f};
            c[ImGuiCol_TableBorderLight] = {0.20f, 0.21f, 0.23f, 1.0f};
            c[ImGuiCol_TableRowBg] = {0, 0, 0, 0};
            c[ImGuiCol_TableRowBgAlt] = {1, 1, 1, 0.025f};
            c[ImGuiCol_TextSelectedBg] = Mix(panel, accent, 0.45f);
            c[ImGuiCol_NavCursor] = accent;
            c[ImGuiCol_ModalWindowDimBg] = {0, 0, 0, 0.5f};
            c[ImGuiCol_PlotLines] = accent;
            c[ImGuiCol_PlotHistogram] = accent;
        }
    }

    void Apply(float logicalScale) {
        sLogicalScale = std::max(logicalScale, 0.5f);

        ImGuiStyle &style = ImGui::GetStyle();
        //Start from the default sizes so applying twice does not compound the scaling
        ImGuiStyle fresh;
        fresh.FontScaleMain = style.FontScaleMain;
        fresh.FontScaleDpi = style.FontScaleDpi;
        fresh.FontSizeBase = style.FontSizeBase;
        style = fresh;

        style.WindowPadding = {10, 10};
        style.FramePadding = {8, 5};
        style.CellPadding = {6, 4};
        style.ItemSpacing = {8, 6};
        style.ItemInnerSpacing = {6, 4};
        style.IndentSpacing = 16;
        style.ScrollbarSize = 12;
        style.GrabMinSize = 10;
        style.WindowBorderSize = 1;
        style.ChildBorderSize = 1;
        style.PopupBorderSize = 1;
        style.FrameBorderSize = 0;
        style.TabBorderSize = 0;
        style.WindowRounding = 0;
        style.ChildRounding = 4;
        style.FrameRounding = 4;
        style.PopupRounding = 4;
        style.ScrollbarRounding = 6;
        style.GrabRounding = 3;
        style.TabRounding = 4;
        style.WindowTitleAlign = {0.0f, 0.5f};
        style.SeparatorTextBorderSize = 1;
        style.SeparatorTextPadding = {0, 4};
        style.DockingSeparatorSize = 2;
        style.ScaleAllSizes(sLogicalScale);
        ApplyColours();

        //The console and numbers use a monospaced font when it is available
        ImGuiIO &io = ImGui::GetIO();
        if (!sMonoFont) {
            const boost::filesystem::path monoPath =
                    Res::AssetsFolder::Get().GetResourcePath("Fonts/Cousine-Regular.ttf");
            boost::system::error_code ec;
            if (boost::filesystem::exists(monoPath, ec)) {
                const ImFont *main = io.FontDefault ? io.FontDefault : io.Fonts->Fonts[0];
                sMonoFont = io.Fonts->AddFontFromFileTTF(monoPath.string().c_str(),
                                                         main ? main->LegacySize : 13.0f);
            }
        }
        ApplyFontScale();
    }

    void SetTextScale(float scale) {
        sTextScale = std::clamp(scale, 0.6f, 2.0f);
        ApplyFontScale();
    }

    float GetTextScale() {
        return sTextScale;
    }

    ImFont *MonoFont() {
        return sMonoFont ? sMonoFont : ImGui::GetFont();
    }

    void PushHeadingFont() {
        ImGui::PushFont(nullptr, ImGui::GetStyle().FontSizeBase * 1.35f);
    }

    void PopHeadingFont() {
        ImGui::PopFont();
    }

    ImVec4 Lighten(const ImVec4 &colour, float amount) {
        return Mix(colour, {1, 1, 1, colour.w}, amount);
    }
}
