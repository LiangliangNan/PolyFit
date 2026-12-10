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

#ifndef POLYFIT_VIEWER_H
#define POLYFIT_VIEWER_H

#include <fstream>
#include <functional>
#include <memory>
#include <string>
#include <streambuf>
#include <vector>

#include <easy3d/viewer/viewer.h>
#include <easy3d/core/types.h>

#include <solver/linear_program_solver.h>

#include "icons.h"

class HypothesisGenerator;

namespace easy3d {
    class PointCloud;
    class SurfaceMesh;
}

// The PolyFit application: an Easy3D viewer with an ImGui user interface.
//
// The interface has the same parts as the original Qt application:
//  - a tool bar with the actions (open, snapshot, save, refine, hypothesis,
//    confidences, optimization) and the solver;
//  - a side panel with the weights, the scene controls, the rendering settings
//    and the log output;
//  - a status bar with the numbers of points and faces and the progress.
class PolyFitViewer : public easy3d::Viewer {
public:
    // The log messages of the run also go to 'log_file'. The working directory is the Resources
    // folder of the application bundle when the viewer starts, so the caller passes the name.
    explicit PolyFitViewer(const std::string& log_file);
    ~PolyFitViewer();

    // ---- easy3d::Viewer ----
    void init() override;
    void cleanup() override;
    void draw() override;
    void post_draw() override;

    bool drop_event(const std::vector<std::string>& filenames) override;

    // ---- the file ----
    bool open_file(const std::string& file_name);

protected:
    bool mouse_press_event(int x, int y, int button, int modifiers) override;
    bool mouse_release_event(int x, int y, int button, int modifiers) override;
    bool mouse_drag_event(int x, int y, int dx, int dy, int button, int modifiers) override;
    bool mouse_scroll_event(int x, int y, int dx, int dy) override;
    bool key_press_event(int key, int modifiers) override;
    bool char_input_event(unsigned int codepoint) override;

private:
    // ---- the actions ----
    void open_file_dialog();
    void save_reconstruction();
    void save_candidate_faces();

    // Asks for a file name and saves the mesh there.
    void save_mesh(easy3d::SurfaceMesh* mesh, std::string& file_name, const char* what);
    void snapshot_screen();
    void refine_planes();
    void generate_hypothesis();
    void compute_confidences();
    void optimize();
    void fit_screen();
    void reset_weights();

    // the user interface
    void draw_ui();
    void draw_toolbar();
    void draw_side_panel();
    void draw_weights_panel();
    void draw_render_panel();
    void draw_log_panel();
    void draw_status_bar();
    void draw_hint_text();
    void draw_about_window();

    // the scene
    void draw_scene();
    void pump_frame();

    // The progress of a long computation. Its value is shown in the status bar, and the window
    // is redrawn so that the user sees the progress bar and the application stays responsive.
    static void progress_changed(float progress);
    static PolyFitViewer* progress_viewer_;
    void update_point_cloud_model();
    void update_point_drawables();
    void update_mesh_models();
    void clear_data();

    void update_status();
    void set_status(const std::string& msg, double seconds = 2.0);
    void add_log(const std::string& msg);

    void load_icons();
    void release_icons();

    // The areas of the user interface, in logical pixels. The scene is drawn in the area
    // that is left, so the user interface never covers it.
    static constexpr float kToolbarHeight = 64.0f;
    static constexpr float kPanelWidth = 310.0f;
    static constexpr float kStatusBarHeight = 26.0f;

    // The mouse position relative to the scene area. The user interface is not included.
    static int scene_x(int x) { return x - static_cast<int>(kPanelWidth); }
    static int scene_y(int y) { return y - static_cast<int>(kToolbarHeight); }

    LinearProgramSolver::SolverName active_solver() const;

    // the rendering settings of the original application
    struct RenderSettings {
        RenderSettings()
            : show_candidates(true)
            , show_result(true)
            , per_face_color(true)
            , show_surface(true)
            , show_sharp_edges(true)
            , surface_color(1.0f, 1.0f, 0.0f)
            , sharp_edge_color(0.8f, 0.35f, 0.0f)
            , show_point_set(true)
            , show_segments(false)
            , per_point_color(false)
            , point_size(3.0f)
            , point_color(85.0f / 255.0f, 170.0f / 255.0f, 1.0f)
        {}

        bool show_candidates;
        bool show_result;

        bool per_face_color;
        bool show_surface;
        bool show_sharp_edges;
        easy3d::vec3 surface_color;
        easy3d::vec3 sharp_edge_color;

        // the point set and the segments are the same points: only one of them is drawn
        bool show_point_set;
        bool show_segments;
        bool per_point_color;
        float point_size;
        easy3d::vec3 point_color;
    };

    // the data
    std::shared_ptr<easy3d::PointCloud> point_cloud_;     // the input point cloud
    easy3d::SurfaceMesh* hypothesis_mesh_;                // the candidate faces (owned)
    easy3d::SurfaceMesh* optimized_mesh_;                 // the result (owned)
    HypothesisGenerator* hypothesis_;

    // the models of the viewer (owned by the viewer)
    easy3d::PointCloud* point_cloud_model_;
    easy3d::SurfaceMesh* hypothesis_model_;
    easy3d::SurfaceMesh* result_model_;

    // the saved file names
    std::string hypothesis_mesh_file_;
    std::string optimized_mesh_file_;

    // the state of the interface
    RenderSettings render_;
    bool manual_weights_;
    float weight_fitting_;
    float weight_coverage_;
    float weight_complexity_;
    float default_fitting_;
    float default_coverage_;
    float default_complexity_;
    int solver_index_;
    bool optimization_ready_;
    bool show_about_;

    int num_points_;
    int num_candidate_faces_;
    int num_final_faces_;

    std::string status_message_;
    double status_time_;
    std::string log_text_;
    bool log_scroll_to_bottom_;
    float progress_;

    std::string hint_text_;
    std::string hint_text_2nd_;
    bool show_mouse_hint_;

    // the image to write in the next frame
    std::string snapshot_file_;

    // A long action runs after the frame is drawn, so that it can draw new frames while it
    // works. This shows the progress to the user.
    std::function<void()> pending_action_;
    bool busy_;
    double last_pump_;

    // The log panel also writes this file, so that the details of a run can be read after it.
    const std::string log_file_name_;
    std::ofstream log_file_;

    // The messages of the algorithms are written to the standard output or to the standard
    // error. This buffer collects them, so that the log panel and the log file show them.
    std::streambuf* log_capture_;
    std::streambuf* old_cout_buffer_;
    std::streambuf* old_cerr_buffer_;

    // the icons of the tool bar
    Icon icon_open_;
    Icon icon_snapshot_;
    Icon icon_save_;
    Icon icon_refine_;
    Icon icon_hypothesis_;
    Icon icon_confidences_;
    Icon icon_optimization_;
    Icon icon_about_;

    bool imgui_initialized_;
};

#endif // POLYFIT_VIEWER_H
