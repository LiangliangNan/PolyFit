/* ---------------------------------------------------------------------------
 * Copyright (C) 2017 Liangliang Nan <liangliang.nan@gmail.com>
 * https://3d.bk.tudelft.nl/liangliang/
 *
 * This file is part of PolyFit. If it is useful in your research/work,
 * I would be grateful if you show your appreciation by citing it:
 *
 *     Liangliang Nan and Peter Wonka.
 *     PolyFit: Polygonal Surface Reconstruction from Point Clouds.
 *     ICCV 2017.
 *
 *  For more information:
 *  https://3d.bk.tudelft.nl/liangliang/publications/2017/polyfit/polyfit.html
 * ---------------------------------------------------------------------------
 */

#include "weight_panel.h"

#include <cmath>
#include <cstdio>

#include <imgui.h>

namespace {

    float triangle_area(const ImVec2& a, const ImVec2& b, const ImVec2& c) {
        return 0.5f * std::abs((b.x - a.x) * (c.y - a.y) - (c.x - a.x) * (b.y - a.y));
    }

    bool point_in_triangle(const ImVec2& p, const ImVec2& a, const ImVec2& b, const ImVec2& c) {
        const float d1 = (p.x - b.x) * (a.y - b.y) - (a.x - b.x) * (p.y - b.y);
        const float d2 = (p.x - c.x) * (b.y - c.y) - (b.x - c.x) * (p.y - c.y);
        const float d3 = (p.x - a.x) * (c.y - a.y) - (c.x - a.x) * (p.y - a.y);
        const bool has_negative = (d1 < 0.0f) || (d2 < 0.0f) || (d3 < 0.0f);
        const bool has_positive = (d1 > 0.0f) || (d2 > 0.0f) || (d3 > 0.0f);
        return !(has_negative && has_positive);
    }

} // namespace


bool draw_weight_triangle(float& fitting, float& coverage, float& complexity) {
    const ImVec2 size(280.0f, 190.0f);
    const ImVec2 origin = ImGui::GetCursorScreenPos();
    ImGui::InvisibleButton("##weight_triangle", size);
    const bool active = ImGui::IsItemActive();

    // the three corners of the triangle
    const ImVec2 a(origin.x + 140.0f, origin.y + 18.0f);    // fitting
    const ImVec2 b(origin.x + 60.0f, origin.y + 172.0f);    // coverage
    const ImVec2 c(origin.x + 230.0f, origin.y + 172.0f);   // complexity

    ImDrawList* draw_list = ImGui::GetWindowDrawList();
    draw_list->AddTriangleFilled(a, b, c, IM_COL32(140, 210, 140, 170));
    draw_list->AddTriangle(a, b, c, IM_COL32(60, 60, 60, 255), 1.0f);

    // the position of the current weights
    const float sum = fitting + coverage + complexity;
    const float w_fitting = (sum > 0.0f) ? fitting / sum : 1.0f / 3.0f;
    const float w_coverage = (sum > 0.0f) ? coverage / sum : 1.0f / 3.0f;
    const float w_complexity = (sum > 0.0f) ? complexity / sum : 1.0f / 3.0f;
    ImVec2 dot(a.x * w_fitting + b.x * w_coverage + c.x * w_complexity,
               a.y * w_fitting + b.y * w_coverage + c.y * w_complexity);

    bool changed = false;
    if (active) {
        const ImVec2 mouse = ImGui::GetIO().MousePos;
        if (point_in_triangle(mouse, a, b, c)) {
            const float total = triangle_area(a, b, c);
            if (total > 0.0f) {
                // the weight of a corner is the area of the opposite triangle
                fitting = triangle_area(c, b, mouse) / total;
                coverage = triangle_area(c, a, mouse) / total;
                complexity = triangle_area(a, b, mouse) / total;
                dot = mouse;
                changed = true;
            }
        }
    }

    const ImU32 text_color = ImGui::GetColorU32(ImGuiCol_Text);
    char text[64];

    std::snprintf(text, sizeof(text), "Fitting (%.3f)", fitting);
    draw_list->AddText(ImVec2(a.x - 30.0f, a.y - 18.0f), text_color, text);

    std::snprintf(text, sizeof(text), "Coverage (%.3f)", coverage);
    draw_list->AddText(ImVec2(b.x - 40.0f, b.y + 4.0f), text_color, text);

    std::snprintf(text, sizeof(text), "Complexity (%.3f)", complexity);
    draw_list->AddText(ImVec2(c.x - 60.0f, c.y + 4.0f), text_color, text);

    draw_list->AddCircleFilled(dot, 5.0f, IM_COL32(220, 0, 0, 255));

    return changed;
}
