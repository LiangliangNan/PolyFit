/** \cond LICENSE
 * Copyright (C) 2017 Liangliang Nan <liangliang.nan@gmail.com>
 * https://3d.bk.tudelft.nl/liangliang/
 *
 * This file is part of PolyFit. If it is useful in your research/work,
 * I would be grateful if you show your appreciation by citing it:
 * ------------------------------------------------------------------
 *      Liangliang Nan and Peter Wonka.
 *      PolyFit: Polygonal Surface Reconstruction from Point Clouds.
 *      ICCV 2017.
 *      https://3d.bk.tudelft.nl/liangliang/publications/2017/polyfit/polyfit.html
 * ------------------------------------------------------------------
 \endcond */


#ifndef POLYFIT_VIEWER_H
#define POLYFIT_VIEWER_H

#include <functional>
#include <memory>
#include <string>
#include <vector>

#include <easy3d/viewer/viewer.h>
#include <easy3d/core/types.h>

#include <solver/linear_program_solver.h>

#include "icons.h"
#include "polyfit_logging.h"

class HypothesisGenerator;

namespace easy3d {
    class PointCloud;
    class SurfaceMesh;
}

// The PolyFit application: an Easy3D viewer with an ImGui user interface.
//
// The interface has the same parts as the original Qt application:
//  - a toolbar with the actions (open, snapshot, save, refine, hypothesis,
//    confidences, optimization) and the solver;
//  - a side panel with the weights, the scene controls, the rendering settings
//    and the log output;
//  - a status bar with the numbers of points and faces and the progress.
//
// The log of the run is the private base class PolyFitLog: it is ready before the window of the
// Easy3D viewer exists, so the messages of the start-up reach the log too.
class PolyFitViewer : private PolyFitLog, public easy3d::Viewer {
public:
    /**
     * @brief Creates the viewer and opens the log file.
     * @param log_file The name of the log file. The messages that the viewer writes while it
     *      creates the window reach the log too.
     */
    explicit PolyFitViewer(const std::string& log_file);
    ~PolyFitViewer();

    // ---- easy3d::Viewer ----

    /** @brief Opens the window and loads the images of the toolbar icons. */
    void init() override;

    /** @brief Releases the resources of the viewer: the user interface, the models and the icons. */
    void cleanup() override;

    /** @brief Draws the scene: the point cloud, the candidate faces and the result. */
    void draw() override;

    /** @brief Draws the user interface, the log and the status bar after the scene. */
    void post_draw() override;

    /**
     * @brief Handles the files that the user drops on the window.
     * @param filenames The names of the dropped files.
     * @return True if a file was opened.
     */
    bool drop_event(const std::vector<std::string>& filenames) override;

    // ---- the file ----

    /**
     * @brief Opens a point cloud file and clears the previous reconstruction.
     * @param file_name The name of the file.
     * @return True if the file was read.
     */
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

    /** @brief Asks for a point cloud file and opens it. */
    void open_file_dialog();

    /**
     * @brief Asks for a file name and saves the result there, with the faces of the same plane
     *      merged into one polygonal face (the Polygonalizer).
     */
    void save_reconstruction();

    /** @brief Asks for a file name and saves the candidate faces there. */
    void save_candidate_faces();

    // Asks for a file name and saves the mesh there.
    void save_mesh(easy3d::SurfaceMesh* mesh, std::string& file_name, const char* what);

    /** @brief Writes an image of the window into a file. */
    void snapshot_screen();

    /** @brief Refines the planes of the vertex groups. */
    void refine_planes();

    /** @brief Generates the candidate faces from the planes. */
    void generate_hypothesis();

    /** @brief Computes the confidence of the candidate faces. */
    void compute_confidences();

    /** @brief Selects the faces of the result with the linear program. */
    void optimize();

    /** @brief Moves the camera so that the model fills the window. */
    void fit_screen();

    /** @brief Puts the three weights back to their default values. */
    void reset_weights();

    // the user interface

    /** @brief Draws all the parts of the user interface. */
    void draw_ui();

    /** @brief Draws the toolbar with the actions and the solver. */
    void draw_toolbar();

    /** @brief Draws the side panel with the weights and the settings. */
    void draw_side_panel();

    /** @brief Draws the panel with the three weights. */
    void draw_weights_panel();

    /** @brief Draws the panel with the rendering settings. */
    void draw_render_panel();

    /** @brief Draws the panel with the log messages. */
    void draw_log_panel();

    /** @brief Draws the status bar with the numbers of points and faces. */
    void draw_status_bar();

    /** @brief Draws the hints at the bottom of the scene. */
    void draw_hint_text();

    /** @brief Draws the window with the information about PolyFit. */
    void draw_about_window();

    // the scene

    /** @brief Draws the scene: the model and the camera. */
    void draw_scene();

    /** @brief Marks a frame for drawing, so that the window shows the progress. */
    void pump_frame();

    // The progress of a long computation. Its value is shown in the status bar, and the window
    // is redrawn so that the user sees the progress bar and the application stays responsive.
    static void progress_changed(float progress);
    static PolyFitViewer* progress_viewer_;
    /** @brief Creates the viewer model of the point cloud. */
    void update_point_cloud_model();

    /** @brief Updates the drawables of the point cloud (colors, sizes, visibility). */
    void update_point_drawables();

    /** @brief Creates the viewer models of the candidate faces and of the result. */
    void update_mesh_models();

    /** @brief Deletes all the data of the reconstruction. */
    void clear_data();

    /** @brief Updates the numbers in the status bar. */
    void update_status();

    /**
     * @brief Shows a message in the status bar for a short time.
     * @param msg The message.
     * @param seconds The time in seconds. A negative value keeps the message.
     */
    void set_status(const std::string& msg, double seconds = 2.0);

    /** @brief Loads the images of the toolbar icons. */
    void load_icons();

    /** @brief Deletes the textures of the toolbar icons. */
    void release_icons();

    // The areas of the user interface, in logical pixels. The scene is drawn in the area
    // that is left, so the user interface never covers it.
    static constexpr float kToolbarHeight = 64.0f;
    static constexpr float kPanelWidth = 310.0f;
    static constexpr float kStatusBarHeight = 26.0f;

    // The mouse position relative to the scene area. The user interface is not included.
    static int scene_x(int x) { return x - static_cast<int>(kPanelWidth); }
    static int scene_y(int y) { return y - static_cast<int>(kToolbarHeight); }

    /** @brief Returns the solver that the user chose in the toolbar. */
    LinearProgramSolver::SolverName active_solver() const;

    /**
     * @brief The solvers that the user can choose, in the order of the combo box of the toolbar.
     * @details Gurobi is in the list only when this machine can use it. The first item is the
     *      solver of the start.
     */
    static std::vector<LinearProgramSolver::SolverName> solver_choices();

    /** @brief Returns the name of a solver, as the combo box shows it. */
    static const char* solver_name(LinearProgramSolver::SolverName solver);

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
    bool show_about_;

    int num_points_;
    int num_candidate_faces_;
    int num_final_faces_;

    std::string status_message_;
    double status_time_;
    float progress_;

    struct TextLine {
        std::string text;
        easy3d::ivec3 color;
    };
    TextLine hint_text_;
    TextLine hint_text_2nd_;
    bool show_mouse_hint_;

    // the image to write in the next frame
    std::string snapshot_file_;

    // A long action runs after the frame is drawn, so that it can draw new frames while it
    // works. This shows the progress to the user.
    std::function<void()> pending_action_;
    bool busy_;
    double last_pump_;

    // the icons of the toolbar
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
