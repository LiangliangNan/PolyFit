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

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <easy3d/core/point_cloud.h>
#include <easy3d/core/surface_mesh.h>
#include <easy3d/core/vertex_group.h>
#include <easy3d/fileio/point_cloud_io.h>
#include <easy3d/fileio/surface_mesh_io.h>

#include <method/face_selection.h>
#include <method/hypothesis_generator.h>
#include <method/method_global.h>
#include <method/polygonalizer.h>
#include <method/reconstruction.h>

#include <algorithm>
#include <array>
#include <string>
#include <vector>


namespace py = pybind11;


// The positions (or colors, or normals) of a point cloud as a list of three numbers.
static std::vector<std::array<float, 3>> to_list(const std::vector<easy3d::vec3>& values) {
    std::vector<std::array<float, 3>> result;
    result.reserve(values.size());
    for (const auto& v : values)
        result.push_back({v.x, v.y, v.z});
    return result;
}




// Define Python bindings for the easy3d::VertexGroup class
void bind_vertex_group(py::module &m) {
    py::class_<easy3d::VertexGroup>(m, "VertexGroup")
            .def("nb_vertice", [](const easy3d::VertexGroup& g) { return g.size(); }, "Get the number of vertices in the group")
            .def("size", [](const easy3d::VertexGroup& g) { return g.size(); }, "Get the number of vertices in the group")
            .def("label", &easy3d::VertexGroup::label, "Get the label of the vertex group")
            .def("set_label", &easy3d::VertexGroup::set_label, "Set the label of the vertex group")
            // the plane is returned as its four coefficients (a, b, c, d)
            .def("plane", [](const easy3d::VertexGroup& g) {
                const easy3d::Plane3& plane = g.plane();
                return std::make_tuple(plane.a(), plane.b(), plane.c(), plane.d());
            }, "Get the plane of the vertex group")
            .def("set_plane", [](easy3d::VertexGroup& g, double a, double b, double c, double d) {
                g.set_plane(easy3d::Plane3(static_cast<float>(a), static_cast<float>(b),
                                           static_cast<float>(c), static_cast<float>(d)));
            }, "Set the plane of the vertex group (a, b, c, d)");
}


// Define Python bindings for the PointCloud class
void bind_point_cloud(py::module &m) {
    py::class_<easy3d::PointCloud, std::shared_ptr<easy3d::PointCloud>>(m, "PointCloud")
            .def(py::init<>())
            .def("num_points", &easy3d::PointCloud::n_vertices, "Get the number of points")
            .def("points", [](const easy3d::PointCloud* cloud) { return to_list(cloud->points()); },
                 "Get the list of points")
            .def("colors", [](const easy3d::PointCloud* cloud) {
                auto colors = cloud->get_vertex_property<easy3d::vec3>("v:color");
                return colors ? to_list(colors.vector()) : std::vector<std::array<float, 3>>();
            }, "Get the list of colors")
            .def("normals", [](const easy3d::PointCloud* cloud) {
                auto normals = cloud->get_vertex_property<easy3d::vec3>("v:normal");
                return normals ? to_list(normals.vector()) : std::vector<std::array<float, 3>>();
            }, "Get the list of normals")
            .def("has_colors", [](const easy3d::PointCloud* cloud) {
                return static_cast<bool>(cloud->get_vertex_property<easy3d::vec3>("v:color"));
            }, "Check if colors are available")
            .def("has_normals", [](const easy3d::PointCloud* cloud) {
                return static_cast<bool>(cloud->get_vertex_property<easy3d::vec3>("v:normal"));
            }, "Check if normals are available")
            .def("groups", [](easy3d::PointCloud* cloud) {
                py::list result;
                for (auto g : easy3d::vertex_groups(cloud))
                    result.append(py::cast(g, py::return_value_policy::reference));
                return result;
            }, "Get the list of vertex groups");
}


// Define Python bindings for the SurfaceMesh class
void bind_surface_mesh(py::module &m) {
    py::class_<easy3d::SurfaceMesh>(m, "SurfaceMesh")
            .def(py::init<>())
            .def("size_of_vertices", &easy3d::SurfaceMesh::n_vertices, "Get the number of vertices")
            .def("size_of_halfedges", &easy3d::SurfaceMesh::n_halfedges, "Get the number of halfedges")
            .def("size_of_facets", &easy3d::SurfaceMesh::n_faces, "Get the number of facets");
}


// Define Python bindings for the HypothesisGenerator class
void bind_hypothesis_generator(py::module &m) {
    py::class_<HypothesisGenerator>(m, "HypothesisGenerator")
            .def(py::init<easy3d::PointCloud*>(), py::arg("point_cloud"))
            .def("refine_planes", &HypothesisGenerator::refine_planes, "Refine planes")
            .def("generate", &HypothesisGenerator::generate, "Generate candidate faces",
                 py::return_value_policy::take_ownership)
            .def("compute_confidences", &HypothesisGenerator::compute_confidences,
                 py::arg("mesh"), py::arg("use_confidence") = false, "Compute confidences");
}


// Define Python bindings for the FaceSelection class
void bind_face_selection(py::module &m) {
    // Bind the SolverName enum
    py::enum_<LinearProgramSolver::SolverName>(m, "SolverName")
            .value("DEFAULT", LinearProgramSolver::DEFAULT)
            .value("GUROBI", LinearProgramSolver::GUROBI)
            .value("HIGHS", LinearProgramSolver::HIGHS)
            .value("SCIP", LinearProgramSolver::SCIP)
            .export_values();

    // Bind the FaceSelection class
    py::class_<FaceSelection>(m, "FaceSelection")
            .def(py::init<easy3d::PointCloud*, easy3d::SurfaceMesh*>(), py::arg("point_cloud"), py::arg("mesh"))
            .def("optimize", &FaceSelection::optimize,
                 py::arg("generator"),
                 py::arg("solver_name") = LinearProgramSolver::DEFAULT,
                 py::arg("data_fitting") = 0.43,
                 py::arg("model_coverage") = 0.27,
                 py::arg("model_complexity") = 0.3,
                 py::arg("polygonalize") = true,
                 "Optimization (i.e., face selection)"
            );
}


// Define Python bindings for the Polygonalizer class
void bind_polygonalizer(py::module &m) {
    py::class_<Polygonalizer>(m, "Polygonalizer")
            .def(py::init<easy3d::SurfaceMesh*>(), py::arg("model"),
                 "Creates the polygonalizer for a reconstructed model")
            .def("set_collinearity_tolerance", &Polygonalizer::set_collinearity_tolerance, py::arg("eps"),
                 "Set the distance under which a vertex is on a straight boundary")
            .def("merge", &Polygonalizer::merge, py::return_value_policy::take_ownership,
                 "Merge the faces that lie on the same plane; returns the merged model");
}


// Define Python bindings for the reconstruct function
void bind_reconstruction(py::module &m) {
    m.def("reconstruct", &reconstruct,
          py::arg("point_cloud"),
          py::arg("solver") = LinearProgramSolver::SolverName::DEFAULT,
          py::arg("data_fitting") = 0.43f,
          py::arg("model_coverage") = 0.27f,
          py::arg("model_complexity") = 0.3f,
          py::arg("polygonalize") = true,
          py::return_value_policy::take_ownership,
          R"pbdoc(
            Reconstruct a general polygonal mesh from a point cloud using PolyFit.

            Parameters:
                point_cloud (PointCloud): Input point cloud.
                solver (SolverName): Solver name (e.g., DEFAULT, GUROBI, HIGHS, or SCIP).
                data_fitting (float): Weight for data fitting term (default: 0.43).
                model_coverage (float): Weight for model coverage term (default: 0.27).
                model_complexity (float): Weight for model complexity term (default: 0.3).
                polygonalize (bool): Merge the faces that originate from the same plane (default: True).

            Returns:
                SurfaceMesh: Reconstructed polygonal mesh.
          )pbdoc");
}

// Define Python bindings
PYBIND11_MODULE(PyPolyFit_NAME, m) {
    m.doc() = "Python bindings for PolyFit";

    // there is nothing to initialize: the function is kept for the existing scripts
    m.def("initialize", []() {}, "Initialize PolyFit");

    bind_vertex_group(m);
    bind_point_cloud(m);
    bind_surface_mesh(m);
    bind_hypothesis_generator(m);
    bind_face_selection(m);
    bind_polygonalizer(m);
    bind_reconstruction(m);

    // Bind I/O functions
    m.def("save_mesh", [](const std::string& filename, const easy3d::SurfaceMesh* mesh) {
        return easy3d::SurfaceMeshIO::save(filename, mesh);
    }, "Save a mesh to a file", py::arg("filename"), py::arg("mesh"));

    m.def("read_point_set", [](const std::string& filename) {
        auto cloud = easy3d::PointCloudIO::load(filename);
        if (cloud)
            HypothesisGenerator::build_vertex_groups(cloud.get());
        return cloud;
    }, "Load a point cloud from a file", py::arg("filename"));
}
