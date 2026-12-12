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


#include <method/face_selection.h>
#include <method/hypothesis_generator.h>
#include <method/method_global.h>
#include <method/polygonalizer.h>

#include <easy3d/algo/geometry.h>
#include <easy3d/util/logging.h>
#include <easy3d/util/stop_watch.h>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <limits>
#include <set>
#include <utility>
#include <vector>


namespace {

    // the names of the attributes of the model. The mesh and the renderer share them.
    const char* FACET_INDEX = "f:facet_index";
    const char* SUPPORTING_PLANE = "FacetSupportingPlane";
    const char* EDGE_SOURCE_PLANES = "EdgeSourcePlanes";
    const char* VERTEX_SOURCE_PLANES = "VertexSourcePlanes";
    const char* SHARP_EDGE = "SharpEdge";


    // The area of the bounding box of the model. The model coverage term is divided by it.
    double bbox_area(const easy3d::SurfaceMesh* mesh) {
        easy3d::Box3 box;
        for (auto v : mesh->vertices())
            box.add_point(mesh->position(v));
        if (!box.initialized())
            return 1.0;
        const easy3d::vec3 diagonal = box.max() - box.min();
        return 2.0 * (diagonal.x * diagonal.y + diagonal.y * diagonal.z + diagonal.z * diagonal.x);
    }


    // The direction of a halfedge.
    easy3d::vec3 halfedge_vector(const easy3d::SurfaceMesh* mesh, easy3d::SurfaceMesh::Halfedge h) {
        return mesh->position(mesh->target(h)) - mesh->position(mesh->source(h));
    }


    // The part of the signed volume of a closed model that one face gives. The sum of the parts of
    // all the faces is the volume of the model, and it is positive when the normals point outwards.
    // The face is split into a fan of triangles from its center, so the value does not depend on the
    // corner where the face starts, and a face that is traced in the opposite direction gives the
    // same value with the other sign.
    double face_volume(const easy3d::SurfaceMesh* mesh, easy3d::SurfaceMesh::Face f) {
        std::vector<easy3d::vec3> points;
        for (auto v : mesh->vertices(f))
            points.push_back(mesh->position(v));
        if (points.size() < 3)
            return 0.0;
        easy3d::vec3 center(0.0f, 0.0f, 0.0f);
        for (const auto& p : points)
            center += p;
        center /= static_cast<float>(points.size());
        double volume = 0.0;
        for (std::size_t i = 0; i < points.size(); ++i) {
            const easy3d::vec3& p0 = points[i];
            const easy3d::vec3& p1 = points[(i + 1) % points.size()];
            volume += static_cast<double>(easy3d::dot(center, easy3d::cross(p0, p1)));
        }
        return volume / 6.0;
    }


    // A face of the model, remembered before the mesh is created again.
    struct FaceRecord {
        std::vector<unsigned int>   vertices;   // the indices of the vertices of the mesh
        easy3d::VertexGroup*                group;
        easy3d::Plane3*             plane;
        double                      point_num;
        double                      area;
        double                      covered_area;
        easy3d::vec3                color;      // the color for drawing (zero if the model has none)
        bool                        flip;
    };


    // Replaces all the faces of the mesh by the same faces with a new orientation.
    // The orientation of a face cannot be reversed in place, because its halfedges belong to the
    // faces next to it. So the mesh is created again, with the same vertices (and the same indices)
    // and the same faces in the same order. The attributes of the faces are set again.
    // The caller must not use the old face handles after this function.
    bool recreate_faces(easy3d::SurfaceMesh* mesh, std::vector<FaceRecord>& records,
                        bool restore_colors) {
        // the sharp edges, described by the indices of their two vertices
        std::set<std::pair<unsigned int, unsigned int> > sharp_edges;
        auto sharp = mesh->get_halfedge_property<bool>(SHARP_EDGE);
        if (sharp) {
            for (auto h : mesh->halfedges()) {
                if (sharp[h]) {
                    const unsigned int a = mesh->source(h).idx();
                    const unsigned int b = mesh->target(h).idx();
                    sharp_edges.insert(std::make_pair(std::min(a, b), std::max(a, b)));
                }
            }
        }

        // remember the vertices
        std::vector<easy3d::SurfaceMesh::Vertex> old_vertices;
        for (auto v : mesh->vertices())
            old_vertices.push_back(v);

        const std::size_t num_vertices = mesh->vertices_size();
        std::vector<easy3d::vec3> positions(num_vertices);
        std::vector<int> new_index(num_vertices, -1);

        auto normals = mesh->get_vertex_property<easy3d::vec3>("v:normal");
        const bool has_normals = normals;
        std::vector<easy3d::vec3> normal_values;
        if (has_normals)
            normal_values.resize(num_vertices);

        for (auto v : old_vertices) {
            positions[v.idx()] = mesh->position(v);
            if (has_normals)
                normal_values[v.idx()] = normals[v];
        }

        // create the mesh again, with the same vertices
        mesh->clear();

        auto new_normals = mesh->vertex_property<easy3d::vec3>("v:normal");
        for (auto v : old_vertices) {
            const easy3d::SurfaceMesh::Vertex nv = mesh->add_vertex(positions[v.idx()]);
            new_index[v.idx()] = nv.idx();
            if (has_normals)
                new_normals[nv] = normal_values[v.idx()];
        }

        auto group = mesh->face_property<easy3d::VertexGroup*>(Method::facet_attrib_supporting_vertex_group, nullptr);
        auto plane = mesh->face_property<easy3d::Plane3*>(SUPPORTING_PLANE, nullptr);
        auto point_num = mesh->face_property<double>(Method::facet_attrib_supporting_point_num, 0.0);
        auto area = mesh->face_property<double>(Method::facet_attrib_facet_area, 0.0);
        auto covered_area = mesh->face_property<double>(Method::facet_attrib_covered_area, 0.0);

        // the colors of the faces are kept, so that the result can be drawn with per-face colors
        easy3d::SurfaceMesh::FaceProperty<easy3d::vec3> color;
        if (restore_colors)
            color = mesh->face_property<easy3d::vec3>("color", easy3d::vec3(0.0f, 0.0f, 0.0f));

        bool succeeded = true;
        for (auto& record : records) {
            std::vector<easy3d::SurfaceMesh::Vertex> vertices;
            vertices.reserve(record.vertices.size());
            for (unsigned int& idx : record.vertices) {
                idx = static_cast<unsigned int>(new_index[idx]);   // the index in the new mesh
                vertices.push_back(easy3d::SurfaceMesh::Vertex(idx));
            }

            if (record.flip)
                std::reverse(vertices.begin(), vertices.end());

            const easy3d::SurfaceMesh::Face f = mesh->add_face(vertices);
            if (f.is_valid()) {
                group[f] = record.group;
                plane[f] = record.plane;
                point_num[f] = record.point_num;
                area[f] = record.area;
                covered_area[f] = record.covered_area;
                if (color)
                    color[f] = record.color;
            }
            else {
                LOG(ERROR) << "failed creating a face of the model";
                succeeded = false;
            }
        }

        // set the sharp edges again. The vertices may have new indices, so the keys are mapped.
        std::set<std::pair<unsigned int, unsigned int> > new_sharp_keys;
        for (const auto& e : sharp_edges) {
            if (new_index[e.first] >= 0 && new_index[e.second] >= 0) {
                const unsigned int a = static_cast<unsigned int>(new_index[e.first]);
                const unsigned int b = static_cast<unsigned int>(new_index[e.second]);
                new_sharp_keys.insert(std::make_pair(std::min(a, b), std::max(a, b)));
            }
        }

        auto new_sharp = mesh->halfedge_property<bool>(SHARP_EDGE, false);
        for (auto h : mesh->halfedges()) {
            const unsigned int a = mesh->source(h).idx();
            const unsigned int b = mesh->target(h).idx();
            new_sharp[h] = new_sharp_keys.count(std::make_pair(std::min(a, b), std::max(a, b))) > 0;
        }

        return succeeded;
    }

} // namespace


FaceSelection::FaceSelection(easy3d::PointCloud* cloud, easy3d::SurfaceMesh* model)
	: cloud_(cloud)
	, model_(model)
{
}


bool FaceSelection::optimize(HypothesisGenerator* generator,
                             LinearProgramSolver::SolverName solver_name,
                             double data_fitting,
                             double model_coverage,
                             double model_complexity,
                             bool polygonalize)
{
    if (cloud_ == nullptr || model_ == nullptr)
		return false;

	facet_attrib_supporting_vertex_group_ = model_->get_face_property<easy3d::VertexGroup*>(Method::facet_attrib_supporting_vertex_group);
	if (!facet_attrib_supporting_vertex_group_) {
		LOG(ERROR) << "attribute " << Method::facet_attrib_supporting_vertex_group << " doesn't exist";
		return false;
	}
	facet_attrib_supporting_point_num_ = model_->get_face_property<double>(Method::facet_attrib_supporting_point_num);
	if (!facet_attrib_supporting_point_num_) {
		LOG(ERROR) << "attribute " << Method::facet_attrib_supporting_point_num << " doesn't exist";
		return false;
	}
	facet_attrib_facet_area_ = model_->get_face_property<double>(Method::facet_attrib_facet_area);
	if (!facet_attrib_facet_area_) {
		LOG(ERROR) << "attribute " << Method::facet_attrib_facet_area << " doesn't exist";
		return false;
	}
	facet_attrib_covered_area_ = model_->get_face_property<double>(Method::facet_attrib_covered_area);
	if (!facet_attrib_covered_area_) {
		LOG(ERROR) << "attribute " << Method::facet_attrib_covered_area << " doesn't exist";
		return false;
	}

    auto adjacency = generator->extract_adjacency(model_);

	edge_source_planes_ = model_->get_halfedge_property< std::set<easy3d::Plane3*> >(EDGE_SOURCE_PLANES);
	vertex_source_planes_ = model_->get_vertex_property< std::set<easy3d::Plane3*> >(VERTEX_SOURCE_PLANES);
	facet_attrib_supporting_plane_ = model_->get_face_property<easy3d::Plane3*>(SUPPORTING_PLANE);
	if (!facet_attrib_supporting_plane_) {
		LOG(ERROR) << "attribute " << SUPPORTING_PLANE << " doesn't exist";
		return false;
	}

	//////////////////////////////////////////////////////////////////////////

	double total_points = double(cloud_->n_vertices());
	std::size_t idx = 0;
	auto facet_indices = model_->face_property<std::size_t>(FACET_INDEX, 0);
	for (auto f : model_->faces()) {
		facet_indices[f] = idx;
		++idx;
	}

	//-------------------------------------

	easy3d::StopWatch w;
    LOG(INFO) << "face selection...";

	//-------------------------------------

	// binary variables:
	// x[0] ... x[num_faces - 1] : binary labels of all the input faces
	// x[num_faces] ... x[num_faces + num_edges] : binary labels of all the intersecting edges (remain or not)
	// x[num_faces + num_edges] ... x[num_faces + num_edges + num_edges] : binary labels of corner edges (sharp edge of not)

	LOG(INFO) << "formulating binary program...";
	w.start();

	std::size_t num_faces = model_->n_faces();
	std::size_t num_edges = 0;

	typedef HypothesisGenerator::SuperEdge SuperEdge;
	std::map<const SuperEdge*, std::size_t> edge_usage_status;	// keep or remove an intersecting edges
	for (std::size_t i = 0; i < adjacency.size(); ++i) {
		const SuperEdge& fan = adjacency[i];
		if (fan.size() == 4) {
			std::size_t var_idx = num_faces + num_edges;
			edge_usage_status[&fan] = var_idx;
			++num_edges;
		}
	}

	// The objective of Equation 6 of the paper: λ_f·E_f + λ_m·E_m + λ_c·E_c, where
	//   E_f is the data fitting (Equations 1 and 2): one coefficient per face,
	//   E_m is the model complexity (Equation 4): one coefficient per intersecting edge,
	//   E_c is the point coverage (Equation 5): one coefficient per face.
	//double coeff_data_fitting = data_fitting / total_points;
	//double coeff_coverage = model_coverage / bbox_area(model_);
	//double coeff_complexity = model_complexity / double(fans.size());
	// choose a better scale
	double coeff_data_fitting = data_fitting;
	double coeff_coverage = total_points * model_coverage / bbox_area(model_);
	double coeff_complexity = total_points * model_complexity / double(adjacency.size());

	program_.clear();
	LinearObjective* objective = program_.create_objective(LinearObjective::MINIMIZE);

	std::map<const SuperEdge*, std::size_t> edge_sharp_status;	// the edge is sharp or not
	std::size_t num_sharp_edges = 0;
	for (std::size_t i = 0; i < adjacency.size(); ++i) {
		const SuperEdge& fan = adjacency[i];
		if (fan.size() == 4) {
			std::size_t var_idx = num_faces + num_edges + num_sharp_edges;
			edge_sharp_status[&fan] = var_idx;

			// accumulate model complexity term
			objective->add_coefficient(var_idx, coeff_complexity);
			++num_sharp_edges;
		}
	}
	assert(num_edges == num_sharp_edges);

	for (auto f : model_->faces()) {
		std::size_t var_idx = facet_indices[f];

		// accumulate data fitting term
		double num = facet_attrib_supporting_point_num_[f];
		objective->add_coefficient(var_idx, -coeff_data_fitting * num);

		// accumulate model coverage term
		double uncovered_area = (facet_attrib_facet_area_[f] - facet_attrib_covered_area_[f]);
		objective->add_coefficient(var_idx, coeff_coverage * uncovered_area);
	}

	std::size_t total_variables = num_faces + num_edges + num_sharp_edges;
	LOG(INFO) << "#total variables: " << total_variables;
	LOG(INFO) << "    - face is selected: " << num_faces;
	LOG(INFO) << "    - edge is used: " << num_edges;
	LOG(INFO) << "    - edge is sharp: " << num_sharp_edges;

#if 1
	const std::vector<Variable*>& variables = program_.create_n_variables(total_variables);
	for (std::size_t i = 0; i < total_variables; ++i) {
		Variable* v = variables[i];
		v->set_variable_type(Variable::BINARY);
	}
#else // Liangliang: I was just curious about how the results look like if all variables 
	//             are relaxed to be continuous.
	const std::vector<Variable*>& variables = program_.create_n_variables(total_variables);
	for (std::size_t i = 0; i < total_variables; ++i) {
		Variable* v = variables[i];
		v->set_variable_type(Variable::CONTINUOUS);
		v->set_bounds(Variable::DOUBLE, 0, 1);
	}
#endif

	//////////////////////////////////////////////////////////////////////////

	// Add constraints (Equation 6 of the paper): the number of faces associated with an edge must
	// be either 2 or 0, so the selected faces form a manifold surface without boundary
	std::size_t var_edge_used_idx = 0;
	for (std::size_t i = 0; i < adjacency.size(); ++i) {
		LinearConstraint* c = program_.create_constraint(LinearConstraint::FIXED, 0.0, 0.0);
		const SuperEdge& fan = adjacency[i];
		for (std::size_t j = 0; j < fan.size(); ++j) {
			easy3d::SurfaceMesh::Face f = model_->face(fan[j]);
			std::size_t var_idx = facet_indices[f];
			c->add_coefficient(var_idx, 1.0);
		}

		if (fan.size() == 4) {
			std::size_t var_idx = num_faces + var_edge_used_idx;
			c->add_coefficient(var_idx, -2.0);  // 
			++var_edge_used_idx;
		}
		else { // boundary edge
		    // will be set to 0 (i.e., we don't allow open surface)
		}
	}

	// Add constraints: for the sharp edges. The explanation of posing this constraint can be found here:
	// https://user-images.githubusercontent.com/15526536/30185644-12085a9c-942b-11e7-831d-290dd2a4d50c.png
	double M = 1.0;
	for (std::size_t i = 0; i < adjacency.size(); ++i) {
		const SuperEdge& fan = adjacency[i];
		if (fan.size() != 4)
			continue;

		// if an edge is sharp, the edge must be selected first:
		// X[var_edge_usage_idx] >= X[var_edge_sharp_idx]	
		LinearConstraint* c = program_.create_constraint();
		std::size_t var_edge_usage_idx = edge_usage_status[&fan];
		c->add_coefficient(var_edge_usage_idx, 1.0);
		std::size_t var_edge_sharp_idx = edge_sharp_status[&fan];
		c->add_coefficient(var_edge_sharp_idx, -1.0);
		c->set_bound(LinearConstraint::LOWER, 0.0);

		for (std::size_t j = 0; j < fan.size(); ++j) {
			easy3d::SurfaceMesh::Face f1 = model_->face(fan[j]);
			easy3d::Plane3* plane1 = facet_attrib_supporting_plane_[f1];
			std::size_t fid1 = facet_indices[f1];
			for (std::size_t k = j + 1; k < fan.size(); ++k) {
				easy3d::SurfaceMesh::Face f2 = model_->face(fan[k]);
				easy3d::Plane3* plane2 = facet_attrib_supporting_plane_[f2];
				std::size_t fid2 = facet_indices[f2];

				if (plane1 != plane2) {
					// the constraint is:
					//X[var_edge_sharp_idx] + M * (3 - (X[fid1] + X[fid2] + X[var_edge_usage_idx])) >= 1
					// which equals to  
					//X[var_edge_sharp_idx] - M * X[fid1] - M * X[fid2] - M * X[var_edge_usage_idx] >= 1 - 3M
					c = program_.create_constraint();
					c->add_coefficient(var_edge_sharp_idx, 1.0);
					c->add_coefficient(fid1, -M);
					c->add_coefficient(fid2, -M);
					c->add_coefficient(var_edge_usage_idx, -M);
					c->set_bound(LinearConstraint::LOWER, 1.0 - 3.0 * M);
				}
			}
		}
	}

#if 1
    // Add some optional constraints: border faces must be removed
    for (std::size_t i = 0; i < adjacency.size(); ++i) {
        const SuperEdge &fan = adjacency[i];
        if (fan.size() == 1) { // boundary edge
            easy3d::SurfaceMesh::Face f = model_->face(fan[0]);
            std::size_t var_idx = facet_indices[f];
            LinearConstraint* c = program_.create_constraint(LinearConstraint::FIXED, 0.0, 0.0);
            c->add_coefficient(var_idx, 1.0);
        }
    }
#endif

	LOG(INFO) << "#total constraints: " << program_.constraints().size();
	// LOG(INFO) << "formulating binary program done. " << w.elapsed_seconds() << " sec.";

	//////////////////////////////////////////////////////////////////////////

	// Optimize model
	// the program is built: the solver needs the rest of the time
	Method::report_progress(0.5f);

	LOG(INFO) << "solving the binary program...";
	w.start();

#if 0
    // Save the problem into a file (in lp format), allowing me to use other solvers to
    // solve it (easy to compare the performance of different solvers).
    program_.save("D:/tmp/bunny.lp");
#endif

	bool succeeded = false;
	LinearProgramSolver solver;
	if (solver.solve(&program_, solver_name)) {
		LOG(INFO) << "solving the binary program done. " << w.elapsed_seconds() << " sec.";

		// mark results
		const std::vector<double>& X = solver.solution();
		std::vector<easy3d::SurfaceMesh::Face> to_delete;
		for (auto f : model_->faces()) {
			std::size_t fid = facet_indices[f];
			//if (static_cast<int>(X[fid]) == 0) { // Liangliang: be careful, floating point!!!
			//if (static_cast<int>(X[fid]) != 1) { // Liangliang: be careful, floating point!!!
			if (static_cast<int>(std::round(X[fid])) == 0) {
				to_delete.push_back(f);
			}
		}

		for (std::size_t i = 0; i < to_delete.size(); ++i)
			model_->delete_face(to_delete[i]);

		//////////////////////////////////////////////////////////////////////////

		// mark the sharp edges
		auto edge_is_sharp = model_->halfedge_property<bool>(SHARP_EDGE, false);
		for (auto h : model_->halfedges())
			edge_is_sharp[h] = false;

		for (std::size_t i = 0; i < adjacency.size(); ++i) {
			const SuperEdge& fan = adjacency[i];
			if (fan.size() != 4)
				continue;

			std::size_t idx_sharp_var = edge_sharp_status[&fan];
			if (static_cast<int>(X[idx_sharp_var]) == 1) {
				for (std::size_t j = 0; j < fan.size(); ++j) {
					easy3d::SurfaceMesh::Halfedge e = fan[j];
					easy3d::SurfaceMesh::Face f = model_->face(e);
					if (f.is_valid()) { // some faces may be deleted
						std::size_t fid = facet_indices[f];
						// if (static_cast<int>(X[fid]) == 1) { // Liangliang: be careful, floating point!!!
						if (static_cast<int>(std::round(X[fid])) == 1) {
							edge_is_sharp[e] = true;
							break;
						}
					}
				}
			}
		}

		model_->collect_garbage();
		succeeded = true;
	}
	else {
        LOG(INFO) << "solving the binary program failed. " << w.elapsed_seconds() << " sec.";
	}

    // to have the normals of the final model pointing outwards
    re_orient(generator, solver_name);

	facet_attrib_supporting_vertex_group_.reset();
	facet_attrib_supporting_point_num_.reset();
	facet_attrib_facet_area_.reset();
	facet_attrib_covered_area_.reset();

	vertex_source_planes_.reset();
	edge_source_planes_.reset();
	facet_attrib_supporting_plane_.reset();

    // step 4: merge the faces that lie on the same plane into one polygonal face. The model is
    // kept as it is when the merging fails.
    if (succeeded && polygonalize) {
        Polygonalizer polygonalizer(model_);
        easy3d::SurfaceMesh* merged = polygonalizer.merge();
        if (merged) {
            *model_ = *merged;  // the merged model goes into the model of the caller
            delete merged;
        }
        else
            LOG(WARNING) << "the faces of the same plane are not merged";
    }

	return succeeded;
}



void FaceSelection::re_orient(HypothesisGenerator* generator, LinearProgramSolver::SolverName solver_name) {
    if (model_ == nullptr)
        return;

    auto adjacency = generator->extract_adjacency(model_);

    // The model must be closed: the volume of a model with a boundary says nothing about the side
    // of the normals.
    for (std::size_t i = 0; i < adjacency.size(); ++i) {
        const auto& fan = adjacency[i];
        if (fan.size() != 2) {
            LOG(WARNING) << "number of faces associated with an edge should be 2, so the "
                            "orientation of the model cannot be checked.";
            return;
        }
    }

    std::size_t idx = 0;
    auto facet_indices = model_->face_property<std::size_t>(FACET_INDEX, 0);
    for (auto f : model_->faces()) {
        facet_indices[f] = idx;
        ++idx;
    }

    //-------------------------------------

    easy3d::StopWatch w;
    LOG(INFO) << "re-orientation...";

    //-------------------------------------

    // binary variables:
    // x[0] ... x[num_faces - 1] : 1 if the face must be reversed, 0 otherwise

    // LOG(INFO) << "formulating binary program...";
    w.start();

    program_.clear();

    const std::size_t num_faces = model_->n_faces();
    const std::vector<Variable*>& variables = program_.create_n_variables(num_faces);
    for (std::size_t i = 0; i < variables.size(); ++i) {
        Variable* v = variables[i];
        v->set_variable_type(Variable::BINARY);
    }

    LinearObjective* objective = program_.create_objective(LinearObjective::MINIMIZE);
    for (auto f : model_->faces()) {
        std::size_t var_idx = facet_indices[f];
        objective->add_coefficient(var_idx, 1.0);
    }

    //////////////////////////////////////////////////////////////////////////

    typedef HypothesisGenerator::SuperEdge SuperEdge;

    // Add constraints: the two faces of an edge must walk along it in opposite directions
    for (std::size_t i = 0; i < adjacency.size(); ++i) {
        const SuperEdge& fan = adjacency[i];
        assert(fan.size() == 2);

        easy3d::SurfaceMesh::Halfedge h0 = fan[0];
        easy3d::SurfaceMesh::Halfedge h1 = fan[1];

        easy3d::SurfaceMesh::Face f0 = model_->face(h0);
        easy3d::SurfaceMesh::Face f1 = model_->face(h1);
        std::size_t var_idx0 = facet_indices[f0];
        std::size_t var_idx1 = facet_indices[f1];

        if (easy3d::dot(halfedge_vector(model_, h0), halfedge_vector(model_, h1)) > 0) {
            // the two faces walk along the edge in the same direction, so one of them is reversed:
            // x_i + x_j = 1
            LinearConstraint* c = program_.create_constraint(LinearConstraint::FIXED, 1.0, 1.0);
            c->add_coefficient(var_idx0, 1.0);
            c->add_coefficient(var_idx1, 1.0);
        }
        else {
            // both are reversed, or none of them: x_i - x_j = 0
            LinearConstraint* c = program_.create_constraint(LinearConstraint::FIXED, 0.0, 0.0);
            c->add_coefficient(var_idx0,  1.0);
            c->add_coefficient(var_idx1, -1.0);
        }
    }

    // LOG(INFO) << "#total variables: " << program_.variables().size();
    // LOG(INFO) << "#total constraints: " << program_.constraints().size();
    // LOG(INFO) << "formulating binary program done. " << w.elapsed_seconds() << " sec.";

    //////////////////////////////////////////////////////////////////////////

    // Optimize model
    // LOG(INFO) << "solving the binary program. Please wait...";
    w.start();

    LinearProgramSolver solver;
    if (!solver.solve(&program_, solver_name)) {
        LOG(INFO) << "solving the binary program for reorientation failed. " << w.elapsed_seconds() << " sec.";
        return;
    }
    // LOG(INFO) << "solving the binary program done. " << w.elapsed_seconds() << " sec.";

    const std::vector<double>& X = solver.solution();

    // remember the faces (vertices and attributes) before creating the mesh again
    auto face_color = model_->get_face_property<easy3d::vec3>("color");
    const bool has_colors = static_cast<bool>(face_color);
    std::vector<FaceRecord> records;
    records.reserve(num_faces);
    double volume = 0.0;    // the volume of the model as the program makes it
    for (auto f : model_->faces()) {
        FaceRecord record;
        for (auto v : model_->vertices(f))
            record.vertices.push_back(v.idx());
        record.color = has_colors ? face_color[f] : easy3d::vec3(0.0f, 0.0f, 0.0f);
        record.group = facet_attrib_supporting_vertex_group_ ? facet_attrib_supporting_vertex_group_[f] : nullptr;
        record.plane = facet_attrib_supporting_plane_ ? facet_attrib_supporting_plane_[f] : nullptr;
        record.point_num = facet_attrib_supporting_point_num_ ? facet_attrib_supporting_point_num_[f] : 0.0;
        record.area = facet_attrib_facet_area_ ? facet_attrib_facet_area_[f] : 0.0;
        record.covered_area = facet_attrib_covered_area_ ? facet_attrib_covered_area_[f] : 0.0;
        record.flip = (static_cast<int>(std::round(X[facet_indices[f]])) == 1);
        const double part = face_volume(model_, f);
        volume += record.flip ? -part : part;   // a reversed face gives the other sign
        records.push_back(record);
    }

    // The faces of every edge walk along it in opposite directions, but the side of the normals is
    // open for the model as a whole: a positive volume means that the normals point outwards.
    LOG(INFO) << "signed volume of the model: " << volume;
    if (volume < 0.0) {
        LOG(INFO) << "normals inwards, reversing all faces...";
        for (auto& record : records)
            record.flip = !record.flip;
    }

    // A face can change its side only by being created again, because its halfedges belong to the
    // faces next to it. A model whose faces keep their side is not touched.
    bool changed = false;
    for (const auto& record : records)
        changed = changed || record.flip;
    if (changed && !recreate_faces(model_, records, has_colors))
        return;

	LOG(INFO) << "reorientation done";
    model_->update_face_normals();
}
