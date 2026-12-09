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

// The user interface of PolyFit. It has the same parts as the original Qt
// application: a tool bar, a side panel with the weights, the scene controls,
// the rendering settings and the log, and a status bar.

#include "polyfit_viewer.h"

#include <algorithm>
#include <cstdio>
#include <vector>

#include <imgui.h>

#include <easy3d/core/point_cloud.h>
#include <easy3d/core/surface_mesh.h>
#include <easy3d/viewer/camera.h>
#include <easy3d/viewer/drawable.h>
#include <easy3d/viewer/model.h>

#include <3rd_party/glfw/include/GLFW/glfw3.h>

#include <method/method_global.h>

#include "weight_panel.h"


namespace {

    const ImGuiWindowFlags kFixedWindowFlags =
        ImGuiWindowFlags_NoTitleBar | ImGuiWindowFlags_NoResize | ImGuiWindowFlags_NoMove |
        ImGuiWindowFlags_NoScrollbar | ImGuiWindowFlags_NoSavedSettings |
        ImGuiWindowFlags_NoBringToFrontOnFocus;

    // A vertical line between the groups of the tool bar buttons.
    void toolbar_separator() {
        ImGui::SameLine();
        const ImVec2 pos = ImGui::GetCursorScreenPos();
        ImGui::GetWindowDrawList()->AddLine(ImVec2(pos.x + 6.0f, pos.y + 8.0f),
                                            ImVec2(pos.x + 6.0f, pos.y + 38.0f),
                                            IM_COL32(150, 150, 150, 255));
        ImGui::Dummy(ImVec2(12.0f, 46.0f));
        ImGui::SameLine();  // the buttons after the separator stay on the same line
    }

    bool color_button(const char* id, easy3d::vec3& color) {
        return ImGui::ColorEdit3(id, &color.x, ImGuiColorEditFlags_NoInputs | ImGuiColorEditFlags_NoLabel);
    }

} // namespace


void PolyFitViewer::draw_ui() {
    // No input while a computation runs.
    if (busy_)
        ImGui::BeginDisabled();

    draw_toolbar();
    draw_side_panel();
    draw_status_bar();
    draw_hint_text();
    draw_axes_widget();

    if (busy_)
        ImGui::EndDisabled();

    if (show_about_)
        draw_about_window();
}


void PolyFitViewer::draw_toolbar() {
    const ImVec2 display = ImGui::GetIO().DisplaySize;

    ImGui::SetNextWindowPos(ImVec2(0.0f, 0.0f));
    ImGui::SetNextWindowSize(ImVec2(display.x, kToolbarHeight));
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(6.0f, 6.0f));
    ImGui::Begin("##toolbar", nullptr, kFixedWindowFlags);

    const float top = ImGui::GetCursorScreenPos().y;

    if (icons::button("##open", icon_open_, "Open", true))
        open_file_dialog();

    ImGui::SameLine();
    if (icons::button("##snapshot", icon_snapshot_, "Snapshot", true))
        snapshot_screen();

    ImGui::SameLine();
    if (icons::button("##save", icon_save_, "Save", true))
        ImGui::OpenPopup("save_menu");
    if (ImGui::BeginPopup("save_menu")) {
        if (ImGui::MenuItem("Save reconstruction"))
            save_reconstruction();
        ImGui::Separator();
        if (ImGui::MenuItem("Save candidate faces"))
            save_candidate_faces();
        ImGui::EndPopup();
    }

    toolbar_separator();

    // the solver: the combo with its label below, as the buttons
    std::vector<const char*> solvers;
#ifdef HAS_GUROBI
    solvers.push_back("GUROBI");
#endif
    solvers.push_back("SCIP");

    ImGui::SetCursorScreenPos(ImVec2(ImGui::GetCursorScreenPos().x, top + 8.0f));
    ImGui::PushItemWidth(90.0f);
    ImGui::Combo("##solver", &solver_index_, solvers.data(), static_cast<int>(solvers.size()));
    ImGui::PopItemWidth();

    const ImVec2 combo_min = ImGui::GetItemRectMin();
    const ImVec2 combo_max = ImGui::GetItemRectMax();
    const float label_width = ImGui::CalcTextSize("Solver").x;
    ImGui::GetWindowDrawList()->AddText(
        ImVec2(combo_min.x + (combo_max.x - combo_min.x - label_width) * 0.5f, combo_max.y + 5.0f),
        ImGui::GetColorU32(ImGuiCol_Text), "Solver");

    ImGui::SameLine();
    ImGui::SetCursorScreenPos(ImVec2(ImGui::GetCursorScreenPos().x, top));

    toolbar_separator();

    // the steps of the reconstruction
    const bool has_groups = point_set_ && !point_set_->groups().empty();

    // The steps can take long: they run after the frame is drawn, so that they can show
    // their progress.
    if (icons::button("##refine", icon_refine_, "Refine", has_groups))
        pending_action_ = [this] { refine_planes(); };

    ImGui::SameLine();
    if (icons::button("##hypothesis", icon_hypothesis_, "Hypothesis", hypothesis_ != nullptr))
        pending_action_ = [this] { generate_hypothesis(); };

    ImGui::SameLine();
    if (icons::button("##confidences", icon_confidences_, "Confidences", hypothesis_mesh_ != nullptr))
        pending_action_ = [this] { compute_confidences(); };

    ImGui::SameLine();
    if (icons::button("##optimization", icon_optimization_, "Optimization", optimization_ready_))
        pending_action_ = [this] { optimize(); };

    toolbar_separator();

    if (icons::button("##about", icon_about_, "About", true))
        show_about_ = true;

    ImGui::End();
    ImGui::PopStyleVar();
}


void PolyFitViewer::draw_side_panel() {
    const ImVec2 display = ImGui::GetIO().DisplaySize;

    ImGui::SetNextWindowPos(ImVec2(0.0f, kToolbarHeight));
    ImGui::SetNextWindowSize(ImVec2(kPanelWidth, display.y - kToolbarHeight - kStatusBarHeight));
    ImGui::Begin("##side_panel", nullptr, kFixedWindowFlags);

    draw_weights_panel();

    ImGui::Separator();

    // ---- the scene and its rendering ----
    draw_render_panel();

    // ---- the log ----
    draw_log_panel();

    ImGui::End();
}


void PolyFitViewer::draw_weights_panel() {
    ImGui::TextWrapped("Click inside the triangle to tune the weights.");
    ImGui::TextWrapped("Check 'Manual' to specify weights manually.");

    if (ImGui::Button("Default", ImVec2(90.0f, 0.0f)))
        reset_weights();
    ImGui::SameLine();
    ImGui::Checkbox("Manual", &manual_weights_);

    bool weights_changed = false;
    if (manual_weights_) {
        ImGui::PushItemWidth(110.0f);
        weights_changed |= ImGui::InputFloat("Fitting", &weight_fitting_, 0.0f, 0.0f, "%.3f");
        weights_changed |= ImGui::InputFloat("Coverage", &weight_coverage_, 0.0f, 0.0f, "%.3f");
        weights_changed |= ImGui::InputFloat("Complexity", &weight_complexity_, 0.0f, 0.0f, "%.3f");
        ImGui::PopItemWidth();
    }
    else {
        weights_changed = draw_weight_triangle(weight_fitting_, weight_coverage_, weight_complexity_);
    }
    if (weights_changed) {
        Method::weight_data_fitting = weight_fitting_;
        Method::weight_model_coverage = weight_coverage_;
        Method::weight_model_complexity = weight_complexity_;
    }
}


void PolyFitViewer::draw_render_panel() {
    bool rebuild_points = false;
    bool rebuild_meshes = false;
    bool changed = false;

    // ---- the input point cloud ----
    // The point set and the segments are the same points in two styles. Only one of
    // them is drawn, so the switches are exclusive.
    ImGui::SeparatorText("Input points");

    const bool point_set_mode = render_.show_point_set;
    const bool segments_mode = render_.show_segments;

    if (ImGui::RadioButton("Point set", point_set_mode)) {
        render_.show_point_set = true;
        render_.show_segments = false;
        update_point_drawables();
        changed = true;
    }
    ImGui::SameLine();
    if (ImGui::RadioButton("Segments", segments_mode)) {
        render_.show_point_set = false;
        render_.show_segments = true;
        update_point_drawables();
        changed = true;
    }
    ImGui::SameLine();
    if (ImGui::RadioButton("None", !point_set_mode && !segments_mode)) {
        render_.show_point_set = false;
        render_.show_segments = false;
        update_point_drawables();
        changed = true;
    }

    // The color and the per-point colors are only used by the point set. The segments
    // have the color of their group.
    ImGui::AlignTextToFramePadding();
    ImGui::TextUnformatted("Color");
    ImGui::SameLine();
    ImGui::BeginDisabled(!point_set_mode);
    if (color_button("##point_color", render_.point_color))
        rebuild_points = true;
    ImGui::EndDisabled();
    if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled))
        ImGui::SetTooltip("The segments have the color of their group.");

    ImGui::SameLine();
    ImGui::AlignTextToFramePadding();
    ImGui::TextUnformatted("Size");
    ImGui::SameLine();
    ImGui::SetNextItemWidth(80.0f);
    if (ImGui::SliderFloat("##point_size", &render_.point_size, 0.5f, 20.0f, "%.1f")) {
        update_point_drawables();
        changed = true;
    }

    ImGui::BeginDisabled(!point_set_mode);
    if (ImGui::Checkbox("Per-point color", &render_.per_point_color))
        rebuild_points = true;
    ImGui::EndDisabled();

    // ---- the meshes ----
    ImGui::SeparatorText("Meshes");

    if (ImGui::Checkbox("Candidates", &render_.show_candidates)) {
        if (hypothesis_model_)
            hypothesis_model_->set_visible(render_.show_candidates);
        changed = true;
    }
    ImGui::SameLine();
    if (ImGui::Checkbox("Result", &render_.show_result)) {
        if (result_model_)
            result_model_->set_visible(render_.show_result);
        changed = true;
    }

    if (ImGui::Checkbox("Surface", &render_.show_surface)) {
        for (auto m : models_) {
            for (auto d : m->triangles_drawables())
                d->set_visible(render_.show_surface);
        }
        changed = true;
    }
    ImGui::SameLine();
    if (color_button("##surface_color", render_.surface_color))
        rebuild_meshes = true;

    if (ImGui::Checkbox("Per-face color", &render_.per_face_color))
        rebuild_meshes = true;

    if (ImGui::Checkbox("Sharp edges", &render_.show_sharp_edges)) {
        for (auto m : models_) {
            for (auto d : m->lines_drawables())
                d->set_visible(render_.show_sharp_edges);
        }
        changed = true;
    }
    ImGui::SameLine();
    if (color_button("##edge_color", render_.sharp_edge_color))
        rebuild_meshes = true;

    if (rebuild_points)
        update_point_cloud_model();
    if (rebuild_meshes)
        update_mesh_models();

    // The viewer waits for events: it must be asked to draw the scene again.
    if (changed || rebuild_points || rebuild_meshes)
        update();
}


void PolyFitViewer::draw_log_panel() {
    ImGui::Separator();
    ImGui::Text("Log");

    // the log takes the space that is left in the panel
    const float log_height = std::max(60.0f, ImGui::GetContentRegionAvail().y);
    ImGui::BeginChild("##log", ImVec2(0.0f, log_height), true);
    ImGui::PushTextWrapPos(0.0f);
    ImGui::TextUnformatted(log_text_.c_str());
    ImGui::PopTextWrapPos();
    if (log_scroll_to_bottom_) {
        ImGui::SetScrollHereY(1.0f);
        log_scroll_to_bottom_ = false;
    }
    ImGui::EndChild();
}


void PolyFitViewer::draw_status_bar() {
    const ImVec2 display = ImGui::GetIO().DisplaySize;

    ImGui::SetNextWindowPos(ImVec2(0.0f, display.y - kStatusBarHeight));
    ImGui::SetNextWindowSize(ImVec2(display.x, kStatusBarHeight));
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(6.0f, 4.0f));
    ImGui::Begin("##status", nullptr, kFixedWindowFlags);

    // the status message disappears after a few seconds
    if (status_time_ > 0.0 && glfwGetTime() > status_time_)
        status_message_.clear();

    // The counts and the progress bar are placed from the right end of the status bar.
    char points[32], candidates[48], finals[32];
    std::snprintf(points, sizeof(points), "#points: %d", num_points_);
    std::snprintf(candidates, sizeof(candidates), "#faces(candidates): %d", num_candidate_faces_);
    std::snprintf(finals, sizeof(finals), "#faces(final): %d", num_final_faces_);

    const float bar_width = 300.0f;
    const float bar_x = display.x - 8.0f - bar_width;
    const float finals_x = bar_x - 16.0f - ImGui::CalcTextSize(finals).x;
    const float candidates_x = finals_x - 16.0f - ImGui::CalcTextSize(candidates).x;
    const float points_x = candidates_x - 16.0f - ImGui::CalcTextSize(points).x;

    // the message does not cover the counts
    const ImVec2 start = ImGui::GetCursorScreenPos();
    ImGui::PushClipRect(start, ImVec2(points_x - 10.0f, start.y + ImGui::GetTextLineHeight() + 4.0f), true);
    if (busy_)
        ImGui::TextUnformatted("Computing, please wait...");
    else
        ImGui::TextUnformatted(status_message_.c_str());
    ImGui::PopClipRect();

    ImGui::SameLine(points_x);
    ImGui::TextUnformatted(points);
    ImGui::SameLine(candidates_x);
    ImGui::TextUnformatted(candidates);
    ImGui::SameLine(finals_x);
    ImGui::TextUnformatted(finals);

    // Like in the original application, the percent value is hidden while nothing is
    // computed.
    char percent[16] = "";
    if (progress_ > 0.0f)
        std::snprintf(percent, sizeof(percent), "%.0f%%", progress_ * 100.0f);
    ImGui::SameLine(bar_x);
    ImGui::ProgressBar(progress_, ImVec2(bar_width, 16.0f), progress_ > 0.0f ? percent : "");

    ImGui::End();
    ImGui::PopStyleVar();
}


void PolyFitViewer::draw_hint_text() {
    if (hint_text_.empty() && hint_text_2nd_.empty() && !show_mouse_hint_)
        return;

    // The hints are drawn over the scene, without a window. The draw list works in screen
    // coordinates, so the text starts below the tool bar.
    ImDrawList* draw_list = ImGui::GetBackgroundDrawList();
    const float x = kPanelWidth + 30.0f;
    const float y = kToolbarHeight + 12.0f;
    if (!hint_text_.empty())
        draw_list->AddText(ImVec2(x, y), IM_COL32(0, 0, 180, 255), hint_text_.c_str());
    if (!hint_text_2nd_.empty())
        draw_list->AddText(ImVec2(x, y + 20.0f), IM_COL32(0, 0, 180, 255), hint_text_2nd_.c_str());

    if (show_mouse_hint_) {
        draw_list->AddText(ImVec2(x, y + 60.0f), IM_COL32(0, 0, 0, 255), "Mouse Operations:");
        draw_list->AddText(ImVec2(x + 20.0f, y + 80.0f), IM_COL32(0, 0, 0, 255), "- Orbit: left button");
        draw_list->AddText(ImVec2(x + 20.0f, y + 100.0f), IM_COL32(0, 0, 0, 255), "- Pan:   right button");
        draw_list->AddText(ImVec2(x + 20.0f, y + 120.0f), IM_COL32(0, 0, 0, 255), "- Zoom:  wheel");
    }
}


void PolyFitViewer::draw_axes_widget() {
    // The directions of the axes of the world, in the lower left corner of the scene.
    const ImVec2 display = ImGui::GetIO().DisplaySize;
    const float radius = 26.0f;
    const ImVec2 center(kPanelWidth + 24.0f + radius,
                        display.y - kStatusBarHeight - 24.0f - radius);

    const easy3d::mat4& MV = camera()->modelViewMatrix();
    const easy3d::vec3 axes[3] = {easy3d::vec3(1.0f, 0.0f, 0.0f),
                                  easy3d::vec3(0.0f, 1.0f, 0.0f),
                                  easy3d::vec3(0.0f, 0.0f, 1.0f)};
    const ImU32 colors[3] = {IM_COL32(200, 40, 40, 255), IM_COL32(40, 150, 40, 255),
                             IM_COL32(40, 80, 200, 255)};
    const char* labels[3] = {"x", "y", "z"};

    ImDrawList* draw_list = ImGui::GetBackgroundDrawList();
    for (int i = 0; i < 3; ++i) {
        // the direction of the axis in the camera, and then on the screen
        const easy3d::vec4 dir = MV * easy3d::vec4(axes[i], 0.0f);
        const ImVec2 end(center.x + dir.x * radius, center.y - dir.y * radius);
        draw_list->AddLine(center, end, colors[i], 2.0f);
        draw_list->AddText(ImVec2(end.x + 3.0f, end.y - 7.0f), colors[i], labels[i]);
    }
}


void PolyFitViewer::draw_about_window() {
    const ImVec2 display = ImGui::GetIO().DisplaySize;
    ImGui::SetNextWindowPos(ImVec2(display.x * 0.5f, display.y * 0.5f), ImGuiCond_Always, ImVec2(0.5f, 0.5f));
    ImGui::SetNextWindowSize(ImVec2(560.0f, 0.0f));
    ImGui::Begin("About PolyFit", &show_about_, ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_AlwaysAutoResize);

    ImGui::TextWrapped(
        "PolyFit implements the hypothesis and selection based surface reconstruction "
        "method described in the following paper:");
    ImGui::Spacing();
    ImGui::TextWrapped("Liangliang Nan and Peter Wonka.");
    ImGui::TextWrapped("PolyFit: Polygonal Surface Reconstruction from Point Clouds. ICCV 2017.");
    ImGui::Spacing();
    ImGui::TextWrapped(
        "Extract planes? You can use the Mapple program for plane extraction. "
        "Please refer to the ReadMe files for more details.");
    ImGui::Spacing();
    ImGui::TextWrapped("For comments, suggestions, or any issues, please contact "
                       "liangliang.nan@gmail.com.");
    ImGui::Spacing();
    ImGui::TextWrapped("Liangliang Nan, https://3d.bk.tudelft.nl/liangliang/");

    ImGui::Spacing();
    if (ImGui::Button("Close", ImVec2(90.0f, 0.0f)))
        show_about_ = false;

    ImGui::End();
}
