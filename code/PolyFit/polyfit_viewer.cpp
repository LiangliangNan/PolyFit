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

#include "polyfit_viewer.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <random>
#include <sstream>
#include <stack>

#include <imgui.h>
#include <backends/imgui_impl_glfw.h>
#include <backends/imgui_impl_opengl3.h>

#include <easy3d/core/point_cloud.h>
#include <easy3d/core/surface_mesh.h>
#include <easy3d/fileio/point_cloud_io.h>
#include <easy3d/fileio/surface_mesh_io.h>
#include <easy3d/util/color.h>
#include <easy3d/util/dialogs.h>
#include <easy3d/util/file_system.h>
#include <easy3d/util/stop_watch.h>
#include <easy3d/viewer/camera.h>
#include <easy3d/viewer/drawable.h>
#include <easy3d/viewer/opengl.h>
#include <easy3d/viewer/setting.h>
#include <easy3d/viewer/shader_manager.h>
#include <easy3d/viewer/shader_program.h>

#include <3rd_party/glfw/include/GLFW/glfw3.h>

#include <method/face_selection.h>
#include <method/geometry.h>
#include <method/hypothesis_generator.h>
#include <method/method_global.h>
#include <method/vertex_group.h>

#include "render_utils.h"


namespace {

    std::string lowercase_extension(const std::string& file_name) {
        return easy3d::file_system::extension(file_name, true);
    }

    std::string base_name(const std::string& file_name) {
        const std::size_t pos = file_name.find_last_of('.');
        return (pos == std::string::npos) ? file_name : file_name.substr(0, pos);
    }

    std::string simple_name(const std::string& file_name) {
        const std::size_t pos = file_name.find_last_of("/\\");
        return (pos == std::string::npos) ? file_name : file_name.substr(pos + 1);
    }

    bool imgui_wants_mouse() {
        return ImGui::GetCurrentContext() != nullptr && ImGui::GetIO().WantCaptureMouse;
    }

    bool imgui_wants_keyboard() {
        return ImGui::GetCurrentContext() != nullptr && ImGui::GetIO().WantCaptureKeyboard;
    }

    // a text of a value, as a stream would write it
    template <typename T>
    std::string text(const T& value) {
        std::ostringstream stream;
        stream << value;
        return stream.str();
    }

    template <typename T>
    T truncate_digits(const T& value, int num_digits) {
        const T factor = static_cast<T>(std::pow(10.0, num_digits));
        const long long digits = static_cast<long long>((value < 0) ? (value * factor - 0.5) : (value * factor + 0.5));
        return static_cast<T>(digits) / factor;
    }

    easy3d::vec3 random_color() {
        static std::mt19937 generator(std::random_device{}());
        std::uniform_real_distribution<float> distribution(0.3f, 1.0f);
        return easy3d::vec3(distribution(generator), distribution(generator), distribution(generator));
    }

    // The number of the planar regions of a model: the faces of a region lie on one plane and
    // are connected to each other.
    int count_planar_components(const easy3d::SurfaceMesh* mesh) {
        if (!mesh)
            return 0;

        std::vector<int> component(mesh->faces_size(), -1);
        int current = 0;
        for (auto f : mesh->faces()) {
            if (component[f.idx()] != -1)
                continue;

            std::stack<easy3d::SurfaceMesh::Face> stack;
            stack.push(f);
            while (!stack.empty()) {
                const easy3d::SurfaceMesh::Face top = stack.top();
                stack.pop();
                if (component[top.idx()] != -1)
                    continue;
                component[top.idx()] = current;

                const easy3d::vec3 n_top = Geom::facet_normal(mesh, top);
                for (auto h : mesh->halfedges(top)) {
                    const easy3d::SurfaceMesh::Face neighbour = mesh->face(mesh->opposite_halfedge(h));
                    if (!neighbour.is_valid() || component[neighbour.idx()] != -1)
                        continue;
                    const easy3d::vec3 n_neighbour = Geom::facet_normal(mesh, neighbour);
                    const float error = std::abs(easy3d::dot(n_top, n_neighbour)) - 1.0f;
                    if (std::abs(error) < 1e-5f)
                        stack.push(neighbour);
                }
            }
            ++current;
        }
        return current;
    }

    // The algorithms write their messages to the standard output or to the standard error.
    // This buffer collects them, so that the log panel shows them, as the original
    // application did.
    class LogCapture : public std::streambuf {
    public:
        LogCapture(std::string& text, bool& scroll, std::ostream& log_file)
            : text_(text), scroll_(scroll), log_file_(log_file) {}

    protected:
        int_type overflow(int_type c) override {
            if (c == traits_type::eof())
                return traits_type::not_eof(c);
            const char ch = static_cast<char>(c);
            if (ch == '\n')
                flush_line();
            else
                line_ += ch;
            return c;
        }

        int sync() override {
            flush_line();
            return 0;
        }

    private:
        void flush_line() {
            if (line_.empty())
                return;
            text_ += line_ + "\n";
            log_file_ << line_ << "\n" << std::flush;
            line_.clear();

            // keep the log short
            const std::size_t max_length = 20000;
            if (text_.size() > max_length)
                text_ = text_.substr(text_.size() - max_length);
            scroll_ = true;
        }

        std::string& text_;
        bool& scroll_;
        std::ostream& log_file_;
        std::string line_;
    };

} // namespace


PolyFitViewer* PolyFitViewer::progress_viewer_ = nullptr;


PolyFitViewer::PolyFitViewer(const std::string& log_file)
    : hypothesis_mesh_(nullptr)
    , optimized_mesh_(nullptr)
    , hypothesis_(nullptr)
    , point_cloud_model_(nullptr)
    , hypothesis_model_(nullptr)
    , result_model_(nullptr)
    , manual_weights_(false)
    , weight_fitting_(0.0f)
    , weight_coverage_(0.0f)
    , weight_complexity_(0.0f)
    , default_fitting_(0.0f)
    , default_coverage_(0.0f)
    , default_complexity_(0.0f)
#ifdef HAS_GUROBI
    , solver_index_(1)      // SCIP is the default: Gurobi needs a license
#else
    , solver_index_(0)
#endif
    , optimization_ready_(false)
    , show_about_(false)
    , num_points_(0)
    , num_candidate_faces_(0)
    , num_final_faces_(0)
    , status_time_(0.0)
    , log_scroll_to_bottom_(false)
    , progress_(0.0f)
    , show_mouse_hint_(false)
    , busy_(false)
    , last_pump_(0.0)
    , log_file_name_(log_file)
    , log_capture_(nullptr)
    , old_cout_buffer_(nullptr)
    , old_cerr_buffer_(nullptr)
    , imgui_initialized_(false)
{
    set_title("PolyFit");
    set_background_color(easy3d::vec4(1.0f, 1.0f, 1.0f, 1.0f));

    // The side panel covers the left part of the window and the status bar its bottom: the
    // corner axes of the viewer are drawn to the right of the panel and above the status bar.
    const float dpi = dpi_scaling();
    set_axes_offset(static_cast<int>(kPanelWidth * dpi), static_cast<int>(kStatusBarHeight * dpi));

    // The method reports the progress of a long computation to this viewer.
    progress_viewer_ = this;
    Method::set_progress_callback(&PolyFitViewer::progress_changed);

    camera()->setType(easy3d::Camera::PERSPECTIVE);
    camera()->setViewDirection(easy3d::vec3(0.0f, 1.0f, 0.0f));

    default_fitting_ = truncate_digits(Method::weight_data_fitting, 3);
    default_coverage_ = truncate_digits(Method::weight_model_coverage, 3);
    default_complexity_ = truncate_digits(Method::weight_model_complexity, 3);
    reset_weights();

    hint_text_ = "To start, click 'Open' to load a point cloud.";

    // The log of this run goes to the log panel and to the log file. A new run starts a new file.
    log_file_.open(log_file_name_, std::ios::out | std::ios::trunc);

    // The algorithms report their messages on the standard output and on the standard error.
    // The log panel shows them.
    log_capture_ = new LogCapture(log_text_, log_scroll_to_bottom_, log_file_);
    old_cout_buffer_ = std::cout.rdbuf(log_capture_);
    old_cerr_buffer_ = std::cerr.rdbuf(log_capture_);
}


PolyFitViewer::~PolyFitViewer() {
    // the standard streams are the standard streams again, in case cleanup() was not called
    if (log_capture_) {
        std::cout.rdbuf(old_cout_buffer_);
        std::cerr.rdbuf(old_cerr_buffer_);
        delete log_capture_;
        log_capture_ = nullptr;
        old_cout_buffer_ = nullptr;
        old_cerr_buffer_ = nullptr;
    }
}


void PolyFitViewer::init() {
    Viewer::init();

    // ---- the user interface ----
    IMGUI_CHECKVERSION();
    ImGui::CreateContext();
    ImGuiIO& io = ImGui::GetIO();
    io.IniFilename = nullptr;   // do not write an imgui.ini file

    // A system font, drawn at the resolution of the screen. The font of ImGui is a small
    // bitmap font, which looks poor on a high resolution screen.
    float xscale = 1.0f, yscale = 1.0f;
    glfwGetWindowContentScale(window_, &xscale, &yscale);
    const float scale = std::max(1.0f, xscale);
    const char* fonts[] = {
        "/System/Library/Fonts/Supplemental/Arial.ttf",     // macOS
        "C:/Windows/Fonts/segoeui.ttf",                     // Windows
        "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",  // Linux
        "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf"
    };
    for (const char* path : fonts) {
        std::ifstream file(path);
        if (!file.good())
            continue;
        if (io.Fonts->AddFontFromFileTTF(path, 15.0f * scale)) {
            io.FontGlobalScale = 1.0f / scale;
            break;
        }
    }

    ImGui::StyleColorsLight();
    ImGuiStyle& style = ImGui::GetStyle();
    style.FrameRounding = 3.0f;
    style.GrabRounding = 3.0f;
    style.FramePadding = ImVec2(6.0f, 4.0f);
    style.ItemSpacing = ImVec2(8.0f, 6.0f);
    // The windows are opaque: they must hide what is behind them.
    style.Colors[ImGuiCol_WindowBg].w = 1.0f;

    ImGui_ImplGlfw_InitForOpenGL(window_, true);
    ImGui_ImplOpenGL3_Init("#version 150");
    imgui_initialized_ = true;

    load_icons();
}


void PolyFitViewer::cleanup() {
    if (!window_)    // already cleaned up
        return;

    if (imgui_initialized_) {
        ImGui_ImplOpenGL3_Shutdown();
        ImGui_ImplGlfw_Shutdown();
        ImGui::DestroyContext();
        imgui_initialized_ = false;
    }

    release_icons();

    clear_data();

    Viewer::cleanup();

    // the models were deleted by the viewer
    point_cloud_model_ = nullptr;
    hypothesis_model_ = nullptr;
    result_model_ = nullptr;

    // the standard streams are the standard streams again
    if (log_capture_) {
        std::cout.rdbuf(old_cout_buffer_);
        std::cerr.rdbuf(old_cerr_buffer_);
        delete log_capture_;
        log_capture_ = nullptr;
        old_cout_buffer_ = nullptr;
        old_cerr_buffer_ = nullptr;
    }
}


void PolyFitViewer::clear_data() {
    if (point_cloud_model_) {
        delete_model(point_cloud_model_);
        point_cloud_model_ = nullptr;
    }
    if (hypothesis_model_) {
        delete_model(hypothesis_model_);
        hypothesis_model_ = nullptr;
    }
    if (result_model_) {
        delete_model(result_model_);
        result_model_ = nullptr;
    }

    if (point_cloud_) {
        // the vertex groups belong to the point cloud
        std::vector<VertexGroup*>& groups = vertex_groups(point_cloud_.get());
        for (auto g : groups)
            delete g;
        groups.clear();
        point_cloud_.reset();
    }

    if (hypothesis_mesh_) {
        delete hypothesis_mesh_;
        hypothesis_mesh_ = nullptr;
    }
    if (optimized_mesh_) {
        delete optimized_mesh_;
        optimized_mesh_ = nullptr;
    }

    if (hypothesis_) {
        delete hypothesis_;
        hypothesis_ = nullptr;
    }

    optimization_ready_ = false;
    num_points_ = 0;
    num_candidate_faces_ = 0;
    num_final_faces_ = 0;
}


void PolyFitViewer::draw() {
    // The tool bar, the side panel and the status bar cover a part of the window. The scene
    // is drawn only in the area that is left.
    int win_w = 0, win_h = 0;
    glfwGetWindowSize(window_, &win_w, &win_h);
    int fb_w = 0, fb_h = 0;
    glfwGetFramebufferSize(window_, &fb_w, &fb_h);
    const float scale_x = win_w > 0 ? static_cast<float>(fb_w) / static_cast<float>(win_w) : 1.0f;
    const float scale_y = win_h > 0 ? static_cast<float>(fb_h) / static_cast<float>(win_h) : 1.0f;

    const int x = static_cast<int>(kPanelWidth * scale_x);
    const int y = static_cast<int>(kStatusBarHeight * scale_y);
    const int w = std::max(1, fb_w - x);
    const int h = std::max(1, fb_h - y - static_cast<int>(kToolbarHeight * scale_y));

    // the camera needs the aspect ratio of the scene area, not of the whole window
    camera()->setScreenWidthAndHeight(std::max(1, win_w - static_cast<int>(kPanelWidth)),
                                      std::max(1, win_h - static_cast<int>(kStatusBarHeight + kToolbarHeight)));

    glViewport(x, y, w, h);
    draw_scene();

    // The snapshot is written here, before the user interface is drawn.
    if (!snapshot_file_.empty()) {
        if (render_utils::save_framebuffer(snapshot_file_, x, y, w, h))
            set_status("Snapshot saved");
        else
            set_status("Saving the snapshot failed");
        snapshot_file_.clear();
    }

    // back to the whole window, for the clearing of the next frame and the user interface
    glViewport(0, 0, fb_w, fb_h);
}


void PolyFitViewer::draw_scene() {
    const easy3d::mat4& MVP = camera()->modelViewProjectionMatrix();
    const easy3d::vec3& wCamPos = camera()->position();
    const easy3d::mat4& MV = camera()->modelViewMatrix();
    const easy3d::vec4& wLightPos = inverse(MV) * easy3d::setting::light_position;

    // ---- the points ----
    easy3d::ShaderProgram* program = easy3d::ShaderManager::get_program("points_color");
    if (!program) {
        std::vector<easy3d::ShaderProgram::Attribute> attributes;
        attributes.push_back(easy3d::ShaderProgram::Attribute(easy3d::ShaderProgram::POSITION, "vtx_position"));
        attributes.push_back(easy3d::ShaderProgram::Attribute(easy3d::ShaderProgram::COLOR, "vtx_color"));
        attributes.push_back(easy3d::ShaderProgram::Attribute(easy3d::ShaderProgram::NORMAL, "vtx_normal"));
        program = easy3d::ShaderManager::create_program_from_files("points_color", attributes);
    }
    if (program) {
        program->bind();
        program->set_uniform("MVP", MVP);
        program->set_uniform("wLightPos", wLightPos);
        program->set_uniform("wCamPos", wCamPos);
        for (auto m : models_) {
            if (!m->is_visible())
                continue;
            for (auto d : m->points_drawables()) {
                if (!d->is_visible())
                    continue;
                program->set_uniform("lighting", d->normal_buffer());
                program->set_uniform("per_vertex_color", d->per_vertex_color() && d->color_buffer());
                program->set_uniform("default_color", d->default_color());
                d->draw(false);
            }
        }
        program->release();
    }

    // ---- the lines ----
    program = easy3d::ShaderManager::get_program("lines_color");
    if (!program) {
        std::vector<easy3d::ShaderProgram::Attribute> attributes;
        attributes.push_back(easy3d::ShaderProgram::Attribute(easy3d::ShaderProgram::POSITION, "vtx_position"));
        attributes.push_back(easy3d::ShaderProgram::Attribute(easy3d::ShaderProgram::COLOR, "vtx_color"));
        program = easy3d::ShaderManager::create_program_from_files("lines_color", attributes);
    }
    if (program) {
        program->bind();
        program->set_uniform("MVP", MVP);
        for (auto m : models_) {
            if (!m->is_visible())
                continue;
            for (auto d : m->lines_drawables()) {
                if (!d->is_visible())
                    continue;
                program->set_uniform("per_vertex_color", d->per_vertex_color() && d->color_buffer());
                program->set_uniform("default_color", d->default_color());
                d->draw(false);
            }
        }
        program->release();
    }

    // ---- the triangles ----
    program = easy3d::ShaderManager::get_program("surface_color");
    if (!program) {
        std::vector<easy3d::ShaderProgram::Attribute> attributes;
        attributes.push_back(easy3d::ShaderProgram::Attribute(easy3d::ShaderProgram::POSITION, "vtx_position"));
        attributes.push_back(easy3d::ShaderProgram::Attribute(easy3d::ShaderProgram::COLOR, "vtx_color"));
        attributes.push_back(easy3d::ShaderProgram::Attribute(easy3d::ShaderProgram::NORMAL, "vtx_normal"));
        program = easy3d::ShaderManager::create_program_from_files("surface_color", attributes);
    }
    if (program) {
        program->bind();
        program->set_uniform("MVP", MVP);
        program->set_uniform("wLightPos", wLightPos);
        program->set_uniform("wCamPos", wCamPos);
        program->set_uniform("Alpha", 1.0f);
        for (auto m : models_) {
            if (!m->is_visible())
                continue;
            for (auto d : m->triangles_drawables()) {
                if (!d->is_visible())
                    continue;
                program->set_uniform("per_vertex_color", d->per_vertex_color() && d->color_buffer());
                program->set_uniform("default_color", d->default_color());
                d->draw(false);
            }
        }
        program->release();
    }
}


void PolyFitViewer::post_draw() {
    // the corner axes and the pivot point of Easy3D
    Viewer::post_draw();

    if (!imgui_initialized_)
        return;

    ImGui_ImplOpenGL3_NewFrame();
    ImGui_ImplGlfw_NewFrame();
    ImGui::NewFrame();

    draw_ui();

    ImGui::Render();
    ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());



    // A long action starts here, after the user interface is drawn: it can then draw new
    // frames while it works.
    if (pending_action_ && !busy_) {
        auto action = pending_action_;
        pending_action_ = nullptr;
        busy_ = true;

        // draw one frame at once: it shows that the application is busy
        last_pump_ = 0.0;
        pump_frame();

        action();
        busy_ = false;
        progress_ = 0.0f;
        update();
    }
}


void PolyFitViewer::load_icons() {
    const std::string directory = easy3d::file_system::executable_directory() + "/resources/icons/";
    icon_open_ = icons::load(directory + "fileopen.png");
    icon_snapshot_ = icons::load(directory + "snap_shot.png");
    icon_save_ = icons::load(directory + "filesave.png");
    icon_refine_ = icons::load(directory + "step1.png");
    icon_hypothesis_ = icons::load(directory + "step2.png");
    icon_confidences_ = icons::load(directory + "step3.png");
    icon_optimization_ = icons::load(directory + "step4.png");
    icon_about_ = icons::load(directory + "about.png");
}


void PolyFitViewer::release_icons() {
    icons::release(icon_open_);
    icons::release(icon_snapshot_);
    icons::release(icon_save_);
    icons::release(icon_refine_);
    icons::release(icon_hypothesis_);
    icons::release(icon_confidences_);
    icons::release(icon_optimization_);
    icons::release(icon_about_);
}


void PolyFitViewer::update_point_cloud_model() {
    if (point_cloud_model_) {
        delete_model(point_cloud_model_);
        point_cloud_model_ = nullptr;
    }

    if (!point_cloud_)
        return;

    point_cloud_model_ = render_utils::create_point_cloud(point_cloud_.get(), render_.per_point_color, render_.point_color);
    if (!point_cloud_model_)
        return;

    add_model(point_cloud_model_);
    update_point_drawables();
}


void PolyFitViewer::update_point_drawables() {
    if (!point_cloud_model_)
        return;

    if (auto d = point_cloud_model_->points_drawable("point_set")) {
        d->set_visible(render_.show_point_set);
        d->set_point_size(render_.point_size);
    }
    if (auto d = point_cloud_model_->points_drawable("segments")) {
        d->set_visible(render_.show_segments);
        d->set_point_size(render_.point_size);
    }
}


void PolyFitViewer::update_mesh_models() {
    if (hypothesis_model_) {
        delete_model(hypothesis_model_);
        hypothesis_model_ = nullptr;
    }
    if (result_model_) {
        delete_model(result_model_);
        result_model_ = nullptr;
    }

    // the candidates and the result are drawn in the same way
    auto add_mesh = [this](easy3d::SurfaceMesh* mesh, bool visible) -> easy3d::SurfaceMesh* {
        easy3d::SurfaceMesh* model = render_utils::create_surface_mesh(mesh, render_.per_face_color,
                                                                      render_.surface_color,
                                                                      render_.sharp_edge_color);
        if (!model)
            return nullptr;

        add_model(model);
        model->set_visible(visible);
        for (auto d : model->triangles_drawables())
            d->set_visible(render_.show_surface);
        for (auto d : model->lines_drawables())
            d->set_visible(render_.show_sharp_edges);
        return model;
    };

    if (hypothesis_mesh_)
        hypothesis_model_ = add_mesh(hypothesis_mesh_, render_.show_candidates);
    if (optimized_mesh_)
        result_model_ = add_mesh(optimized_mesh_, render_.show_result);
}


void PolyFitViewer::update_status() {
    num_points_ = point_cloud_ ? static_cast<int>(point_cloud_->n_vertices()) : 0;
    num_candidate_faces_ = hypothesis_mesh_ ? static_cast<int>(hypothesis_mesh_->n_faces()) : 0;

    // the number of planar faces, not the number of the original face candidates
    num_final_faces_ = optimized_mesh_ ? count_planar_components(optimized_mesh_) : 0;
}


void PolyFitViewer::set_status(const std::string& msg, double seconds) {
    status_message_ = msg;
    status_time_ = glfwGetTime() + seconds;
    update();
}


void PolyFitViewer::add_log(const std::string& msg) {
    log_text_ += msg;
    log_file_ << msg << std::flush;
    // keep the log short
    const std::size_t max_length = 20000;
    if (log_text_.size() > max_length)
        log_text_ = log_text_.substr(log_text_.size() - max_length);
    log_scroll_to_bottom_ = true;
    update();
}


void PolyFitViewer::progress_changed(float progress) {
    if (!progress_viewer_)
        return;

    progress_viewer_->progress_ = progress;
    // draw a frame while the application is busy, at most one every 50 ms
    progress_viewer_->pump_frame();
}


void PolyFitViewer::pump_frame() {
    // One frame takes time, so draw at most one frame every 50 ms.
    const double now = glfwGetTime();
    if (now - last_pump_ < 0.05)
        return;
    last_pump_ = now;

    // the frame of the viewer loop, drawn while the action is not finished
    glfwPollEvents();
    pre_draw();
    draw();
    post_draw();
    glfwSwapBuffers(window_);
}


void PolyFitViewer::reset_weights() {
    Method::weight_data_fitting = default_fitting_;
    Method::weight_model_coverage = default_coverage_;
    Method::weight_model_complexity = default_complexity_;

    weight_fitting_ = static_cast<float>(default_fitting_);
    weight_coverage_ = static_cast<float>(default_coverage_);
    weight_complexity_ = static_cast<float>(default_complexity_);
}


LinearProgramSolver::SolverName PolyFitViewer::active_solver() const {
#ifdef HAS_GUROBI
    if (solver_index_ == 0)
        return LinearProgramSolver::GUROBI;
#endif
    return LinearProgramSolver::SCIP;
}


void PolyFitViewer::open_file_dialog() {
    const std::vector<std::string> filetypes = {"*.vg", "*.bvg", "*.obj"};
    const std::string file_name = easy3d::dialog::open("Please choose the file to open", "", filetypes);
    if (!file_name.empty())
        open_file(file_name);
}


bool PolyFitViewer::open_file(const std::string& file_name) {
    const std::string ext = lowercase_extension(file_name);

    if (ext == "obj") {
        easy3d::SurfaceMesh* mesh = easy3d::SurfaceMeshIO::load(file_name);
        if (!mesh) {
            set_status("Open failed");
            return false;
        }

        clear_data();
        optimized_mesh_ = mesh;
        optimized_mesh_file_ = file_name;

        update_mesh_models();
        update_status();
        fit_screen();

        set_title("PolyFit - " + simple_name(file_name));
        set_status("File loaded");
        return true;
    }

    std::shared_ptr<easy3d::PointCloud> cloud = easy3d::PointCloudIO::load(file_name);
    if (!cloud) {
        set_status("Open failed");
        return false;
    }

    clear_data();
    point_cloud_ = cloud;
    HypothesisGenerator::build_vertex_groups(point_cloud_.get());

    // the default names of the files to save
    const std::string base = base_name(file_name);
    hypothesis_mesh_file_ = base + "-hypo.obj";
    optimized_mesh_file_ = base + "-result.obj";

    // the input is not refined yet: only the point set is meaningful
    render_.show_point_set = true;
    render_.show_segments = false;
    render_.show_candidates = true;
    render_.show_result = true;

    update_point_cloud_model();
    update_status();
    fit_screen();

    hint_text_ = "Next: click 'Refine' to merge very close and near-parallel planar segments.";
    hint_text_2nd_.clear();
    show_mouse_hint_ = true;

    set_title("PolyFit - " + simple_name(file_name));
    set_status("File loaded");
    return true;
}


void PolyFitViewer::save_reconstruction() {
    save_mesh(optimized_mesh_, optimized_mesh_file_, "the reconstruction result");
}


void PolyFitViewer::save_candidate_faces() {
    save_mesh(hypothesis_mesh_, hypothesis_mesh_file_, "the candidate faces");
}


void PolyFitViewer::save_mesh(easy3d::SurfaceMesh* mesh, std::string& file_name, const char* what) {
    if (!mesh) {
        add_log(std::string("- ") + what + " does not exist\n");
        return;
    }

    const std::string chosen = easy3d::dialog::save("Please choose a file name", file_name, {"*.obj"});
    if (chosen.empty())
        return;

    if (easy3d::SurfaceMeshIO::save(chosen, mesh)) {
        file_name = chosen;
        set_status("File saved");
    }
    else
        set_status("Saving failed");
}


void PolyFitViewer::snapshot_screen() {
    std::string default_name = optimized_mesh_file_.empty() ? "snapshot" : base_name(optimized_mesh_file_);
    default_name += ".png";

    const std::string file_name = easy3d::dialog::save("Please choose a file name", default_name, {"*.png", "*.bmp"});
    if (file_name.empty())
        return;

    snapshot_file_ = file_name;
    update();
}


void PolyFitViewer::fit_screen() {
    easy3d::Box3 box;
    if (point_cloud_model_)
        box.add_box(point_cloud_model_->bounding_box());
    if (hypothesis_model_)
        box.add_box(hypothesis_model_->bounding_box());
    if (result_model_)
        box.add_box(result_model_->bounding_box());

    if (!point_cloud_model_ && !hypothesis_model_ && !result_model_)
        return;

    camera()->setSceneBoundingBox(box.min(), box.max());
    camera()->showEntireScene();
    update();
}


void PolyFitViewer::refine_planes() {
    if (!point_cloud_) {
        add_log("- point cloud does not exist\n");
        return;
    }
    if (vertex_groups(point_cloud_.get()).empty()) {
        add_log("- planar segments do not exist\n");
        return;
    }

    if (hypothesis_) {
        delete hypothesis_;
        hypothesis_ = nullptr;
    }
    hypothesis_ = new HypothesisGenerator(point_cloud_.get());
    hypothesis_->refine_planes();

    // the refined planes are the points of the segments
    render_.show_point_set = false;
    render_.show_segments = true;
    render_.per_face_color = true;  // the default rendering for the candidates

    hint_text_ = "Next: click 'Hypothesis' to generate candidate faces.";
    hint_text_2nd_.clear();

    update_point_cloud_model();
    update_status();
}


void PolyFitViewer::generate_hypothesis() {
    if (!point_cloud_) {
        add_log("- point cloud does not exist\n");
        return;
    }
    if (!hypothesis_) {
        add_log("- please refine the planes first\n");
        return;
    }
    if (vertex_groups(point_cloud_.get()).empty()) {
        add_log("- planar segments do not exist\n");
        return;
    }

    add_log("- generating plane hypothesis...\n");

    easy3d::StopWatch w;
    hypothesis_mesh_ = hypothesis_->generate();
    if (hypothesis_mesh_) {
        add_log("- done. " + text(w.elapsed_seconds()) + " sec.\n");

        auto color = hypothesis_mesh_->get_face_property<easy3d::vec3>("f:color");
        if (!color)
            color = hypothesis_mesh_->face_property<easy3d::vec3>("color");
        for (auto f : hypothesis_mesh_->faces())
            color[f] = random_color();

        render_.show_point_set = false;
        render_.show_segments = false;
        render_.show_candidates = true;
        render_.per_face_color = true;

        hint_text_ = "Next: click 'Confidences' to compute point/face confidences.";
        hint_text_2nd_.clear();

        update_point_cloud_model();
        update_mesh_models();
        update_status();
    }
    else {
        add_log("- Failed generating candidate faces. Check if the input point cloud has good planar segments.\n");
        hint_text_ = "Failed generating candidate faces :-(";
        hint_text_2nd_ = "Check if the input point cloud has good planar segments.";
    }
}


void PolyFitViewer::compute_confidences() {
    if (!point_cloud_) {
        add_log("- point cloud does not exist\n");
        return;
    }
    if (!hypothesis_mesh_ || !hypothesis_) {
        add_log("- face hypothesis do not exist\n");
        return;
    }

    hypothesis_->compute_confidences(hypothesis_mesh_, false);

    optimization_ready_ = hypothesis_->ready_for_optimization(hypothesis_mesh_);

    render_.show_candidates = true;
    render_.per_face_color = true;

    hint_text_ = "Next: click 'Optimization' for face selection.";
    hint_text_2nd_.clear();

    update_mesh_models();
    update_status();
}


void PolyFitViewer::optimize() {
    if (!point_cloud_) {
        add_log("- point cloud does not exist\n");
        return;
    }
    if (!hypothesis_mesh_ || !hypothesis_) {
        add_log("- face hypothesis do not exist\n");
        return;
    }
    if (!optimization_ready_) {
        add_log("- please generate quality measures first\n");
        return;
    }

    easy3d::SurfaceMesh* mesh = new easy3d::SurfaceMesh(*hypothesis_mesh_);

    FaceSelection selector(point_cloud_.get(), mesh);
    const bool succeeded = selector.optimize(hypothesis_,
                                             active_solver(),
                                             Method::weight_data_fitting,
                                             Method::weight_model_coverage,
                                             Method::weight_model_complexity);
    if (succeeded) {
        if (optimized_mesh_) {
            delete optimized_mesh_;
            optimized_mesh_ = nullptr;
        }
        optimized_mesh_ = mesh;
        hint_text_ = "Done! You may tune the parameters to reproduce the result.";
        hint_text_2nd_ = "To see where the faces originate, check 'Per-face Color' in the rendering panel.";
    }
    else {
        delete mesh;
        hint_text_ = "Optimization failed. Check the details in 'PolyFit.log'.";
        hint_text_2nd_.clear();
    }

    render_.show_point_set = false;
    render_.show_segments = false;
    render_.show_candidates = false;
    render_.show_result = true;
    render_.per_face_color = false;     // the default rendering for the result

    update_point_cloud_model();
    update_mesh_models();
    update_status();
}


bool PolyFitViewer::drop_event(const std::vector<std::string>& filenames) {
    if (filenames.empty())
        return false;
    return open_file(filenames.front());
}


bool PolyFitViewer::mouse_press_event(int x, int y, int button, int modifiers) {
    if (imgui_wants_mouse())
        return false;
    return Viewer::mouse_press_event(scene_x(x), scene_y(y), button, modifiers);
}


bool PolyFitViewer::mouse_release_event(int x, int y, int button, int modifiers) {
    if (imgui_wants_mouse())
        return false;
    return Viewer::mouse_release_event(scene_x(x), scene_y(y), button, modifiers);
}


bool PolyFitViewer::mouse_drag_event(int x, int y, int dx, int dy, int button, int modifiers) {
    if (imgui_wants_mouse())
        return false;
    return Viewer::mouse_drag_event(scene_x(x), scene_y(y), dx, dy, button, modifiers);
}


bool PolyFitViewer::mouse_scroll_event(int x, int y, int dx, int dy) {
    if (imgui_wants_mouse())
        return false;
    return Viewer::mouse_scroll_event(scene_x(x), scene_y(y), dx, dy);
}


bool PolyFitViewer::key_press_event(int key, int modifiers) {
    if (imgui_wants_keyboard())
        return false;

    // the shortcuts of the original application
    if (modifiers & GLFW_MOD_CONTROL) {
        if (key == GLFW_KEY_O) {
            open_file_dialog();
            return true;
        }
        if (key == GLFW_KEY_S) {
            save_reconstruction();
            return true;
        }
    }

    return Viewer::key_press_event(key, modifiers);
}


bool PolyFitViewer::char_input_event(unsigned int codepoint) {
    if (imgui_wants_keyboard())
        return false;
    return Viewer::char_input_event(codepoint);
}
