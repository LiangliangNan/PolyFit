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
// application: a tool bar, a side panel with the weights, the show/hide switches,
// the rendering settings and the log, and a status bar.

#include "polyfit_viewer.h"

#include <cstdio>
#include <string>
#include <vector>

#include <imgui.h>

#include <easy3d/core/point_cloud.h>
#include <easy3d/core/surface_mesh.h>
#include <easy3d/viewer/drawable.h>
#include <easy3d/viewer/model.h>
#include <easy3d/viewer/opengl.h>

#include <3rd_party/glfw/include/GLFW/glfw3.h>

#include <method/method_global.h>

#include "weight_panel.h"


namespace {

    const float kPanelWidth = 310.0f;
    const float kToolbarHeight = 64.0f;
    const float kStatusBarHeight = 26.0f;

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
    draw_toolbar();
    draw_side_panel();
    draw_status_bar();
    draw_hint_text();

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
    const bool has_point_set = point_set_ != nullptr;
    const bool has_groups = has_point_set && !point_set_->groups().empty();

    if (icons::button("##refine", icon_refine_, "Refine", has_groups))
        refine_planes();

    ImGui::SameLine();
    if (icons::button("##hypothesis", icon_hypothesis_, "Hypothesis", hypothesis_ != nullptr))
        generate_hypothesis();

    ImGui::SameLine();
    if (icons::button("##confidences", icon_confidences_, "Confidences", hypothesis_mesh_ != nullptr))
        compute_confidences();

    ImGui::SameLine();
    if (icons::button("##optimization", icon_optimization_, "Optimization", optimization_ready_))
        optimize();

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

    // ---- the weights ----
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

    ImGui::Separator();

    // ---- show / hide ----
    ImGui::Text("Show/Hide");
    if (ImGui::Checkbox("Show Input", &render_.show_input) && point_cloud_model_)
        point_cloud_model_->set_visible(render_.show_input);
    if (ImGui::Checkbox("Show Candidates", &render_.show_candidates) && hypothesis_model_)
        hypothesis_model_->set_visible(render_.show_candidates);
    if (ImGui::Checkbox("Show Result", &render_.show_result) && result_model_)
        result_model_->set_visible(render_.show_result);

    // ---- the rendering settings ----
    draw_render_panel();

    // ---- the log ----
    draw_log_panel();

    ImGui::End();
}


void PolyFitViewer::draw_render_panel() {
    ImGui::Separator();

    bool rebuild_points = false;
    bool rebuild_meshes = false;

    ImGui::Text("Point Cloud");

    if (ImGui::Checkbox("Point Set", &render_.show_point_set) && point_cloud_model_) {
        if (auto d = point_cloud_model_->points_drawable("point_set"))
            d->set_visible(render_.show_point_set);
    }
    ImGui::SameLine();
    if (color_button("##point_color", render_.point_color))
        rebuild_points = true;
    ImGui::SameLine();
    ImGui::PushItemWidth(70.0f);
    const bool point_size_changed = ImGui::SliderFloat("##point_size", &render_.point_size, 0.1f, 50.0f, "%.1f");
    ImGui::PopItemWidth();
    if (point_size_changed && point_cloud_model_) {
        if (auto d = point_cloud_model_->points_drawable("point_set"))
            d->set_point_size(render_.point_size);
    }

    if (ImGui::Checkbox("Segments", &render_.show_segments) && point_cloud_model_) {
        if (auto d = point_cloud_model_->points_drawable("segments"))
            d->set_visible(render_.show_segments);
    }
    ImGui::SameLine();
    ImGui::PushItemWidth(70.0f);
    const bool segment_size_changed = ImGui::SliderFloat("##segment_size", &render_.segment_point_size, 0.1f, 50.0f, "%.1f");
    ImGui::PopItemWidth();
    if (segment_size_changed && point_cloud_model_) {
        if (auto d = point_cloud_model_->points_drawable("segments"))
            d->set_point_size(render_.segment_point_size);
    }

    if (ImGui::Checkbox("Per-point Color", &render_.per_point_color))
        rebuild_points = true;

    ImGui::Separator();
    ImGui::Text("Mesh");

    if (ImGui::Checkbox("Surface", &render_.show_surface)) {
        for (auto m : models_) {
            for (auto d : m->triangles_drawables())
                d->set_visible(render_.show_surface);
        }
    }
    ImGui::SameLine();
    if (color_button("##surface_color", render_.surface_color))
        rebuild_meshes = true;

    if (ImGui::Checkbox("Per-face Color", &render_.per_face_color))
        rebuild_meshes = true;

    if (ImGui::Checkbox("Sharp Edges", &render_.show_sharp_edges)) {
        for (auto m : models_) {
            for (auto d : m->lines_drawables())
                d->set_visible(render_.show_sharp_edges);
        }
    }
    ImGui::SameLine();
    if (color_button("##edge_color", render_.sharp_edge_color))
        rebuild_meshes = true;
    ImGui::SameLine();
    ImGui::PushItemWidth(70.0f);
    const bool edge_width_changed = ImGui::SliderFloat("##edge_width", &render_.sharp_edge_width, 0.1f, 10.0f, "%.1f");
    ImGui::PopItemWidth();
    if (edge_width_changed) {
        // the line width is an OpenGL state, so it is applied while drawing
        glLineWidth(render_.sharp_edge_width);
    }

    if (rebuild_points)
        update_point_cloud_model();
    if (rebuild_meshes)
        update_mesh_models();
}


void PolyFitViewer::draw_log_panel() {
    ImGui::Separator();
    ImGui::Text("Log");

    ImGui::BeginChild("##log", ImVec2(0.0f, 110.0f), true);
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
    ImGui::TextUnformatted(status_message_.c_str());

    ImGui::SameLine(display.x - 700.0f);
    ImGui::Text("#points: %d", num_points_);
    ImGui::SameLine(display.x - 560.0f);
    ImGui::Text("#faces(candidates): %d", num_candidate_faces_);
    ImGui::SameLine(display.x - 370.0f);
    ImGui::Text("#faces(final): %d", num_final_faces_);

    ImGui::SameLine(display.x - 200.0f);
    ImGui::ProgressBar(progress_, ImVec2(180.0f, 16.0f), "");

    ImGui::End();
    ImGui::PopStyleVar();
}


void PolyFitViewer::draw_hint_text() {
    if (hint_text_.empty() && hint_text_2nd_.empty() && !show_mouse_hint_)
        return;

    const ImVec2 display = ImGui::GetIO().DisplaySize;
    const float x = kPanelWidth + 30.0f;

    // a transparent window over the 3D view, for the text hints
    ImGui::SetNextWindowPos(ImVec2(kPanelWidth, kToolbarHeight));
    ImGui::SetNextWindowSize(ImVec2(display.x - kPanelWidth, display.y - kToolbarHeight - kStatusBarHeight));
    ImGui::PushStyleColor(ImGuiCol_WindowBg, ImVec4(0.0f, 0.0f, 0.0f, 0.0f));
    ImGui::Begin("##hints", nullptr, kFixedWindowFlags | ImGuiWindowFlags_NoInputs | ImGuiWindowFlags_NoBackground);

    // the draw list works in screen coordinates, so the text starts below the tool bar
    const float y = kToolbarHeight + 12.0f;
    ImDrawList* draw_list = ImGui::GetWindowDrawList();
    if (!hint_text_.empty())
        draw_list->AddText(ImVec2(x, y), IM_COL32(0, 0, 180, 255), hint_text_.c_str());
    if (!hint_text_2nd_.empty())
        draw_list->AddText(ImVec2(x, y + 30.0f), IM_COL32(0, 0, 180, 255), hint_text_2nd_.c_str());

    if (show_mouse_hint_) {
        draw_list->AddText(ImVec2(x, y + 60.0f), IM_COL32(0, 0, 0, 255), "Mouse Operations:");
        draw_list->AddText(ImVec2(x + 20.0f, y + 90.0f), IM_COL32(0, 0, 0, 255), "- Orbit: left button");
        draw_list->AddText(ImVec2(x + 20.0f, y + 120.0f), IM_COL32(0, 0, 0, 255), "- Pan:   right button");
        draw_list->AddText(ImVec2(x + 20.0f, y + 150.0f), IM_COL32(0, 0, 0, 255), "- Zoom:  wheel");
    }

    ImGui::End();
    ImGui::PopStyleColor();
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
