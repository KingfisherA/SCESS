#pragma once
//
#include <ImGui/imgui.h>

//The viewer's look: style, palette and fonts, and the colours with a meaning (success, warning...) used by the panels
namespace SCESS::Viewer::Theme {
    //
    //
    //Applies the style and loads the fonts. logicalScale is the content scale of the display in ImGui coordinates
    //(e.g. 1 on a Retina Mac, where ImGui works in points, and 1.5 on a 150% Windows display).
    void Apply(float logicalScale);
    //
    //Scales the text (and so the layout) by a user factor, e.g. 1.0 (default), 0.9 (small) or 1.2 (large)
    void SetTextScale(float scale);
    float GetTextScale();
    //
    //The monospaced font for the console and numbers (the default font if it could not be loaded)
    ImFont *MonoFont();
    //The default font at twice the size, for headings
    void PushHeadingFont();
    void PopHeadingFont();
    //
    namespace Colour {
        extern const ImVec4 Accent;
        extern const ImVec4 Success;
        extern const ImVec4 Warning;
        extern const ImVec4 Error;
        extern const ImVec4 Muted;
        extern const ImVec4 Run;
        extern const ImVec4 Stop;
    }
    //
    //Hovered and active versions of a button colour
    ImVec4 Lighten(const ImVec4 &colour, float amount);
    //
    //
}
