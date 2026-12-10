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


#include <method/hypothesis_generator.h>
#include <method/method_global.h>

#include <easy3d/algo/alpha_shape_mesh.h>
#include <easy3d/algo/geometry.h>
#include <easy3d/algo/kdtree_search.h>
#include <easy3d/algo/principal_axes.h>
#include <easy3d/core/vertex_group.h>
#include <easy3d/util/logging.h>
#include <easy3d/util/stop_watch.h>

#include <algorithm>
#include <cassert>
#include <cfloat>
#include <cmath>
#include <iostream>
#include <list>
#include <easy3d/core/random.h>


// the name of the vertex property that holds the confidence of a point
#define POINT_CONFIDENCE_PROPERTY "v:planar_quality"


// The mesh of the operation that is running. Two of the helpers (do_intersect() and
// compute_intersections()) do not receive the mesh, and a face handle alone cannot find its
// mesh. The mesh is set at the start of the operations that use them.
static easy3d::SurfaceMesh* active_mesh = nullptr;


// For debugging (identifying topological issues)
//#define DISPLAY_ADJACENCY_STATISTICS


HypothesisGenerator::HypothesisGenerator(easy3d::PointCloud* cloud)
	: cloud_(cloud)
	, next_plane_id_(0)
	, max_dist_(0.0f)
{
}


void HypothesisGenerator::build_vertex_groups(easy3d::PointCloud* cloud) {
	if (!cloud)
		return;

	// the segments of a previous call are replaced
	std::vector<easy3d::VertexGroup*>& groups = easy3d::vertex_groups(cloud);
	for (auto g : groups)
		delete g;
	groups.clear();

	// The vertex group files store the segment of each point as an index (-1: no segment).
	auto indices = cloud->get_vertex_property<int>("v:primitive_index");
	if (!indices)
		return;

	// the indices of the points of each segment
	std::map<int, std::vector<unsigned int>> segments;
	for (auto v : cloud->vertices()) {
		const int index = indices[v];
		if (index >= 0)
			segments[index].push_back(static_cast<unsigned int>(v.idx()));
	}

	// a color and a label for each segment, and the plane of its points
	unsigned int num = 0;
	for (auto& segment : segments) {
		if (segment.second.empty())
			continue;

		auto g = new easy3d::VertexGroup;
		g->insert(g->end(), segment.second.begin(), segment.second.end());
		g->set_label("group_" + std::to_string(num));
		g->set_color(easy3d::random_color(num));
		easy3d::fit_plane(cloud, g);
		groups.push_back(g);
		++num;
	}
}


HypothesisGenerator::~HypothesisGenerator()
{
	clear();
}


static std::list<unsigned int> points_on_plane(const easy3d::PointCloud* cloud, easy3d::VertexGroup* g, const easy3d::Plane3& plane, float dist_threshold) {
	std::list<unsigned int> result;

	const std::vector<easy3d::vec3>& points = cloud->points();
	for (std::size_t i = 0; i < g->size(); ++i) {
		int idx = g->at(i);
		const easy3d::vec3& p = points[idx];

		float sdist = plane.squared_ditance(p);
		float dist = std::sqrt(sdist);
		if (dist < dist_threshold)
			result.push_back(idx);
	}
	return result;
}

void HypothesisGenerator::merge(easy3d::VertexGroup* g1, easy3d::VertexGroup* g2) {
	std::vector<easy3d::VertexGroup*>& groups = easy3d::vertex_groups(cloud_);

	std::vector<unsigned int> points_indices;
	points_indices.insert(points_indices.end(), g1->begin(), g1->end());
	points_indices.insert(points_indices.end(), g2->begin(), g2->end());

	easy3d::VertexGroup* g = new easy3d::VertexGroup;
	g->insert(g->end(), points_indices.begin(), points_indices.end());
	g->set_color(easy3d::geom::fused_color(g1->color(), static_cast<float>(g1->size()), g2->color(), static_cast<float>(g2->size())));
	easy3d::fit_plane(cloud_, g);
	groups.push_back(g);

	std::vector<easy3d::VertexGroup*>::iterator pos = std::find(groups.begin(), groups.end(), g1);
	if (pos != groups.end()) {
		groups.erase(pos);
	}
	else {
		LOG(ERROR) << "fatal error: vertex group doesn't exist";
	}

	pos = std::find(groups.begin(), groups.end(), g2);
	if (pos != groups.end()) {
		groups.erase(pos);
	}
	else {
		LOG(ERROR) << "fatal error: vertex group doesn't exist";
	}
}


void HypothesisGenerator::refine_planes() {
	std::vector<easy3d::VertexGroup*>& groups = easy3d::vertex_groups(cloud_);
	const std::vector<easy3d::vec3>& points = cloud_->points();

	std::size_t num = groups.size();

	Method::report_progress(0.0f);

	float avg_max_dist = 0;
	for (std::size_t i = 0; i < groups.size(); ++i) {
		easy3d::VertexGroup* g = groups[i];
		easy3d::fit_plane(cloud_, g);

		float g_max_dist = -FLT_MAX;
		const easy3d::Plane3& plane = g->plane();
		for (std::size_t j = 0; j < g->size(); ++j) {
			int idx = g->at(j);
			const easy3d::vec3& p = points[idx];
			float sdist = plane.squared_ditance(p);
			g_max_dist = std::max(g_max_dist, std::sqrt(sdist));
		}

		avg_max_dist += g_max_dist;
	}
	avg_max_dist /= groups.size();
	avg_max_dist /= 2.0f;

	Method::report_progress(0.2f);

	// Section 4 of the paper ("Plane refinement"): two segments merge when the angle between
	// their planes is below 10 degrees and enough points of one segment lie on the plane of the
	// other. The paper sets this number to min(|s_i|, |s_j|) / 5; this code tests a fifth of the
	// segment whose plane is used.
	float theta = 10.0f;				// in degree
	theta = static_cast<float>(M_PI * theta / 180.0f);	// in radian
	bool merged = false;
	do
	{
		merged = false;
		if (num > 0)
			Method::report_progress(0.2f + 0.75f * (1.0f - static_cast<float>(groups.size()) / static_cast<float>(num)));
		std::sort(groups.begin(), groups.end(), easy3d::VertexGroupCmpIncreasing());

		for (std::size_t i = 0; i < groups.size(); ++i) {
			easy3d::VertexGroup* g1 = groups[i];
			const easy3d::Plane3& plane1 = g1->plane();
			const easy3d::vec3& n1 = plane1.normal();
			float num_threshold = g1->size() / 5.0f;
			for (std::size_t j = i + 1; j < groups.size(); ++j) {
				easy3d::VertexGroup* g2 = groups[j];
				const easy3d::Plane3& plane2 = g2->plane();
				const easy3d::vec3& n2 = plane2.normal();
				if (std::abs(dot(n1, n2)) > std::cos(theta)) {
					const std::list<unsigned int>& set1on2 = points_on_plane(cloud_, g1, plane2, avg_max_dist);
					const std::list<unsigned int>& set2on1 = points_on_plane(cloud_, g2, plane1, avg_max_dist);
					if (set1on2.size() > num_threshold || set2on1.size() > num_threshold) {
						merge(g1, g2);
						merged = true;
						break;
					}
				}
			}
			if (merged)
				break;
		}
	} while (merged);

	std::sort(groups.begin(), groups.end(), easy3d::VertexGroupCmpDecreasing());
	Method::report_progress(1.0f);

	if (num - groups.size() > 0) {
		LOG(INFO) << num - groups.size() << " planar segments merged";
	}
}


void HypothesisGenerator::collect_valid_planes() {
	// Retire (rather than drop) the planes of a previous run: the mesh produced by
	// that run may still reference them through its facet attributes.
	retired_planes_.insert(retired_planes_.end(), supporting_planes_.begin(), supporting_planes_.end());
	supporting_planes_.clear();
	plane_segments_.clear();
	vertex_group_plane_.clear();

	std::vector<easy3d::VertexGroup*>& groups = easy3d::vertex_groups(cloud_);
	const std::vector<easy3d::vec3>& points = cloud_->points();
	for (std::size_t i = 0; i < groups.size(); ++i) {
		easy3d::VertexGroup* g = groups[i];
		easy3d::fit_plane(cloud_, g);

		// A segment whose points lie on a line is not a plane: the normal from the fit is then
		// arbitrary, the plane touches the bounding box along a line, and it can give no candidate
		// face. A plane that gives no face leaves a hole in the model, so such a segment is skipped.
		if (g->size() < 3) {
			LOG(INFO) << "a planar segment with " << g->size() << " point(s) is skipped (a plane needs 3)";
			continue;
		}
		easy3d::PrincipalAxes<3, double> pca;
		pca.begin();
		for (std::size_t j = 0; j < g->size(); ++j) {
			const easy3d::vec3& p = points[g->at(j)];
			pca.add_point(easy3d::Vec<3, double>(p.x, p.y, p.z));
		}
		pca.end();
		// the eigenvalues are in descending order: the second one gives the width of the segment
		const double spread_long = std::sqrt(std::max(0.0, pca.eigen_value(0)));
		const double spread_wide = std::sqrt(std::max(0.0, pca.eigen_value(1)));
		if (spread_long <= 0.0 || spread_wide < 1e-3 * spread_long) {
			LOG(INFO) << "a planar segment is skipped: its " << g->size() << " points lie on a line";
			continue;
		}

		plane_segments_.push_back(g);
		easy3d::Plane3* plane = new easy3d::Plane3(g->plane());
		supporting_planes_.push_back(plane);
		plane_ids_[plane] = next_plane_id_++;
		vertex_group_plane_[g] = plane;
	}
}



static void check_source_planes(easy3d::SurfaceMesh* mesh) {
	auto face_supporting_plane = mesh->get_face_property<easy3d::Plane3*>("FacetSupportingPlane");
	auto edge_source_planes = mesh->get_halfedge_property< std::set<easy3d::Plane3*> >("EdgeSourcePlanes");
	auto vertex_source_planes = mesh->get_vertex_property< std::set<easy3d::Plane3*> >("VertexSourcePlanes");

	for (auto it : mesh->faces()) {
		if (face_supporting_plane[it] == nullptr)
			std::cerr << "fatal error: face_supporting_plane[it] == nullptr" << std::endl;
	}

	for (auto it : mesh->halfedges()) {
		const std::set<easy3d::Plane3*>& tmp = edge_source_planes[it];
		if (tmp.size() != 2)
			std::cerr << "fatal error: edge_source_planes[it].size() != 2. Size = " << tmp.size() << std::endl;
	}

	for (auto it : mesh->vertices()) {
		const std::set<easy3d::Plane3*>& tmp = vertex_source_planes[it];
		if (tmp.size() != 3)
			std::cerr << "vertex_source_planes[it].size() != 3. Size = " << tmp.size() << std::endl;
	}
}


easy3d::SurfaceMesh* HypothesisGenerator::construct_bbox_mesh() {
	// The bounding box of a model is a cache that the renderer fills, so it is computed here.
	easy3d::Box3 box;
	for (const auto& p : cloud_->points())
		box.add_point(p);
	float delta = 0.5f * box.diagonal() * 0.05f;   // box.diagonal() is the length of the diagonal

	easy3d::SurfaceMesh* mesh = new easy3d::SurfaceMesh;

	auto face_supporting_plane = mesh->face_property<easy3d::Plane3*>("FacetSupportingPlane");
	auto edge_source_planes = mesh->halfedge_property< std::set<easy3d::Plane3*> >("EdgeSourcePlanes");
	auto vertex_source_planes = mesh->vertex_property< std::set<easy3d::Plane3*> >("VertexSourcePlanes");

	float xmin = box.min().x - delta, xmax = box.max().x + delta;
	float ymin = box.min().y - delta, ymax = box.max().y + delta;
	float zmin = box.min().z - delta, zmax = box.max().z + delta;

	std::vector<easy3d::SurfaceMesh::Vertex> vertices;
	vertices.push_back(mesh->add_vertex(easy3d::vec3(xmin, ymin, zmin)));  // 0
	vertices.push_back(mesh->add_vertex(easy3d::vec3(xmax, ymin, zmin)));  // 1
	vertices.push_back(mesh->add_vertex(easy3d::vec3(xmax, ymin, zmax)));  // 2
	vertices.push_back(mesh->add_vertex(easy3d::vec3(xmin, ymin, zmax)));  // 3
	vertices.push_back(mesh->add_vertex(easy3d::vec3(xmax, ymax, zmax)));  // 4
	vertices.push_back(mesh->add_vertex(easy3d::vec3(xmax, ymax, zmin)));  // 5
	vertices.push_back(mesh->add_vertex(easy3d::vec3(xmin, ymax, zmin)));  // 6
	vertices.push_back(mesh->add_vertex(easy3d::vec3(xmin, ymax, zmax)));  // 7

	// the six faces of the box
	const int faces[6][4] = {
		{0, 1, 2, 3},
		{1, 5, 4, 2},
		{1, 0, 6, 5},
		{4, 5, 6, 7},
		{0, 3, 7, 6},
		{2, 4, 7, 3}
	};

	for (int i = 0; i < 6; ++i) {
		std::vector<easy3d::SurfaceMesh::Vertex> corners;
		for (int j = 0; j < 4; ++j)
			corners.push_back(vertices[faces[i][j]]);

		easy3d::SurfaceMesh::Face f = mesh->add_face(corners);
		easy3d::Plane3* plane = new easy3d::Plane3(easy3d::geom::facet_plane(mesh, f));
		supporting_planes_.push_back(plane);
		plane_ids_[plane] = next_plane_id_++;
		face_supporting_plane[f] = plane;
	}

	// assign the original planes for each edge
	for (auto it : mesh->halfedges()) {
		easy3d::Plane3* plane1 = face_supporting_plane[mesh->face(it)];
		easy3d::Plane3* plane2 = face_supporting_plane[mesh->face(mesh->opposite_halfedge(it))];
		edge_source_planes[it].insert(plane1);
		edge_source_planes[it].insert(plane2);
	}

	// assign the original planes for each vertex
	for (auto v : mesh->vertices()) {
		unsigned int count = 0;
		for (auto h : mesh->halfedges(v)) {
			const easy3d::SurfaceMesh::Face f = mesh->face(h);
			if (!f.is_valid())
				continue;
			easy3d::Plane3* plane = face_supporting_plane[f];
			vertex_source_planes[v].insert(plane);
			++count;
		}
		if (count != 3)
			LOG(ERROR) << "fatal_error. A bbox mesh corner does not relate to 3 planes";
	}

	return mesh;
}


easy3d::SurfaceMesh* HypothesisGenerator::compute_proxy_mesh(easy3d::SurfaceMesh* bbox_mesh) {
	auto bbox_mesh_face_supporting_plane = bbox_mesh->get_face_property<easy3d::Plane3*>("FacetSupportingPlane");
	auto bbox_mesh_edge_source_planes = bbox_mesh->get_halfedge_property< std::set<easy3d::Plane3*> >("EdgeSourcePlanes");
	auto bbox_mesh_vertex_source_planes = bbox_mesh->get_vertex_property< std::set<easy3d::Plane3*> >("VertexSourcePlanes");

	easy3d::SurfaceMesh* mesh = new easy3d::SurfaceMesh;

	auto color = mesh->face_property<easy3d::vec3>("color");
	auto facet_supporting_vertex_group = mesh->face_property<easy3d::VertexGroup*>(Method::facet_attrib_supporting_vertex_group);
	auto face_supporting_plane = mesh->face_property<easy3d::Plane3*>("FacetSupportingPlane");
	auto edge_source_planes = mesh->halfedge_property< std::set<easy3d::Plane3*> >("EdgeSourcePlanes");
	auto vertex_source_planes = mesh->vertex_property< std::set<easy3d::Plane3*> >("VertexSourcePlanes");

	for (std::size_t i = 0; i < plane_segments_.size(); ++i) {
		easy3d::VertexGroup* g = plane_segments_[i];
		easy3d::Plane3* plane = vertex_group_plane_[g];

		std::vector<easy3d::vec3> points;
		std::vector< std::set<easy3d::Plane3*> > point_source_planes;
		for (auto it : bbox_mesh->edges()) {
			const easy3d::SurfaceMesh::Halfedge h = bbox_mesh->halfedge(it, 0);
			const easy3d::SurfaceMesh::Vertex sv = bbox_mesh->from_vertex(h);
			const easy3d::SurfaceMesh::Vertex tv = bbox_mesh->to_vertex(h);
			const easy3d::vec3& s = bbox_mesh->position(sv);
			const easy3d::vec3& t = bbox_mesh->position(tv);
			const int ss = plane->orient(s);
			const int st = plane->orient(t);
			if ((ss == 1 && st == -1) || (ss == -1 && st == 1)) {
				easy3d::vec3 p;
				const easy3d::Line3 line = easy3d::Line3::from_two_points(s, t);
				if (plane->intersect(line, p)) {
					points.push_back(p);

					std::set<easy3d::Plane3*> planes = bbox_mesh_edge_source_planes[h];
					planes.insert(plane);
					point_source_planes.push_back(planes);
				}
				else
					LOG(ERROR) << "fatal error. Should have intersection";
			}
			else {
				if (ss == 0) {
					points.push_back(s);

					std::set<easy3d::Plane3*> planes = bbox_mesh_vertex_source_planes[sv];
					point_source_planes.push_back(planes);
				}
				else if (st == 0) {
					points.push_back(t);

					std::set<easy3d::Plane3*> planes = bbox_mesh_vertex_source_planes[tv];
					point_source_planes.push_back(planes);
				}
				else {
					// no intersection with the plane
				}
			}
		}

		if (points.size() >= 3) {
			std::vector<easy3d::vec2> pts;
			for (std::size_t k = 0; k < points.size(); ++k)
				pts.push_back(plane->to_2d(points[k]));

			const std::vector<int> hull = easy3d::geom::convex_hull_2d(pts);

			std::vector<easy3d::vec3> ch;
			std::vector< std::set<easy3d::Plane3*> > ch_source_planes;

			for (std::size_t k = 0; k < hull.size(); ++k) {
				ch.push_back(points[hull[k]]);
				ch_source_planes.push_back(point_source_planes[hull[k]]);
			}

			if (ch.size() >= 3) {
				std::vector<easy3d::SurfaceMesh::Vertex> face_vertices;
				for (std::size_t j = 0; j < ch.size(); ++j) {
					easy3d::SurfaceMesh::Vertex v = mesh->add_vertex(ch[j]);
					vertex_source_planes[v] = ch_source_planes[j];
					face_vertices.push_back(v);
				}

				easy3d::SurfaceMesh::Face f = mesh->add_face(face_vertices);
				if (f.is_valid()) {
					face_supporting_plane[f] = plane;
					color[f] = g->color();
					facet_supporting_vertex_group[f] = g;

					// assign each edge the source planes
					for (auto h : mesh->halfedges(f)) {
						edge_source_planes[h].insert(plane);

						for (auto fc : bbox_mesh->faces()) {
							easy3d::Plane3* bbox_plane = bbox_mesh_face_supporting_plane[fc];
							if ((bbox_plane->squared_ditance(mesh->position(mesh->to_vertex(h))) < 1e-6f) &&
								(bbox_plane->squared_ditance(mesh->position(mesh->from_vertex(h))) < 1e-6f)) {
								edge_source_planes[h].insert(bbox_plane);
								break;
							}
						}
						std::set<easy3d::Plane3*> tmp = edge_source_planes[h];
						if (tmp.size() != 2) {
							LOG(ERROR) << "fatal error: edge_source_planes[h].size() != 2. Size = " << tmp.size();
						}
					}
				}

			}
			else {
				LOG(ERROR) << "fatal error. Check if this is a degenerate case: " << points.size()
				           << " intersection point(s), the convex hull has " << ch.size() << " point(s)";
				LOG(ERROR) << "  plane " << *plane << ", segment " << g->label() << " with "
				           << g->size() << " point(s)";
				std::cout << "output CH points: " << ch.size() << std::endl;
				for (std::size_t k = 0; k < ch.size(); ++k) {
					const easy3d::vec3& p = ch[k];
					std::cout << "\t" << p << std::endl;
				}
			}
		}
		else {
			LOG(ERROR) << "fatal error. Check if this is a degenerate case";
		}
	}

	for (auto it : mesh->halfedges()) {
		const std::set<easy3d::Plane3*>& tmp = edge_source_planes[it];
		if (tmp.size() == 2 && edge_source_planes[mesh->opposite_halfedge(it)].size() != 2)
			edge_source_planes[mesh->opposite_halfedge(it)] = tmp;
	}

	check_source_planes(bbox_mesh);
	check_source_planes(mesh);

	return mesh;
}


static bool halfedge_exists_between_vertices(const easy3d::SurfaceMesh* mesh, easy3d::SurfaceMesh::Vertex v1, easy3d::SurfaceMesh::Vertex v2) {
	return mesh->find_halfedge(v1, v2).is_valid();
}


// test if face f and plane intersect
bool HypothesisGenerator::do_intersect(easy3d::SurfaceMesh::Face f, easy3d::Plane3* plane)
{
    std::vector<Intersection> vts;
    compute_intersections(f, plane, vts);

    return (vts.size() > 1);
}


std::set<easy3d::Plane3 *> HypothesisGenerator::collect_cutting_planes(easy3d::SurfaceMesh::Face face, easy3d::SurfaceMesh* mesh) {
	active_mesh = mesh;

	std::set<easy3d::Plane3*> cutting_planes;
	for (auto it : mesh->faces()) {
		if (it != face) {
		    easy3d::Plane3* plane = facet_attrib_supporting_plane_[it];
		    if (plane != facet_attrib_supporting_plane_[face]) {
			    if (do_intersect(it, facet_attrib_supporting_plane_[face]))
                    cutting_planes.insert(plane);
			}
		}
	}
	return cutting_planes;
}


void HypothesisGenerator::compute_intersections(
        easy3d::SurfaceMesh::Face f,
        easy3d::Plane3* plane,
        std::vector<Intersection>& vts)
{
    vts.clear();

    easy3d::SurfaceMesh* mesh = active_mesh;
    assert(mesh != nullptr);

    for (auto h : mesh->halfedges(f)) {
        const easy3d::SurfaceMesh::Vertex sv = mesh->from_vertex(h);
        const easy3d::SurfaceMesh::Vertex tv = mesh->to_vertex(h);
        const easy3d::vec3& s = mesh->position(sv);
        const easy3d::vec3& t = mesh->position(tv);

        if (plane->squared_ditance(t) <= Method::snap_sqr_distance_threshold) {		// plane cuts at vertex 't'
            Intersection it(Intersection::EXISTING_VERTEX);
            it.vtx = tv;
            vts.push_back(it);
        }
        else if (plane->squared_ditance(s) > Method::snap_sqr_distance_threshold) {	// cut at the edge
            const std::set<easy3d::Plane3*>& source_planes = edge_source_planes_[h];
            if (source_planes.size() == 2) {  // if the edge was computed from two faces, I use the source faces for computing the intersecting point
                if (plane->intersect(s, t)) {
                    easy3d::Plane3* plane1 = *(source_planes.begin());
                    easy3d::Plane3* plane2 = *(source_planes.rbegin());
                    easy3d::Plane3* plane3 = plane;
                    if (plane3 != plane1 && plane3 != plane2) {
                        easy3d::vec3* p = query_intersection(plane1, plane2, plane3);
                        if (p) {
                            Intersection it(Intersection::NEW_VERTEX);
                            it.edge = h;
                            it.pos = *p;
                            vts.push_back(it);
                        }
                        else {
                            easy3d::vec3 q;
                            if (intersection_plane_triplet(plane1, plane2, plane3, q)) {
                                // store the intersection in our data base, using the same (ascending) plane order
                                // as triplet_intersection() and query_intersection() do
                                easy3d::Plane3* planes[3] = { plane1, plane2, plane3 };
                                std::sort(planes, planes + 3);
                                easy3d::vec3* new_point = new easy3d::vec3(q);
                                triplet_intersection_[planes[0]][planes[1]][planes[2]] = new_point;
                                intersecting_points_.push_back(new_point);   // owned; released in clear()
                                Intersection it(Intersection::NEW_VERTEX);
                                it.edge = h;
                                it.pos = q;
                                vts.push_back(it);
                            }
                            else
                                LOG(WARNING) << "fatal error. should have intersection.";
                        }
                    }
                    else {
                        LOG(WARNING) << "fatal error. should have 3 different planes.";
                    }
                }
            }
            else {
                easy3d::vec3 p;
                const easy3d::Line3 line = easy3d::Line3::from_two_points(s, t);
                if (plane->intersect(line, p)) {
                    Intersection it(Intersection::NEW_VERTEX);
                    it.edge = h;
                    it.pos = p;
                    vts.push_back(it);
                }
            }
        }
    }
}


// the plane of a face, or nullptr
static bool face_lies_on_plane(const easy3d::SurfaceMesh* mesh, easy3d::SurfaceMesh::Face f, const easy3d::Plane3* plane) {
	if (!plane)
		return false;
	for (auto v : mesh->vertices(f)) {
		if (plane->squared_ditance(mesh->position(v)) > 1e-4f)
			return false;
	}
	return true;
}


// split an existing edge, meanwhile, assign the new edges the original source faces (the old edge lies in the intersection of the two faces)
easy3d::SurfaceMesh::Vertex HypothesisGenerator::split_edge(const Intersection& ep, easy3d::SurfaceMesh* mesh, easy3d::Plane3* cutter) {
	active_mesh = mesh;

	// The set is copied: the split resizes the property arrays, and a reference into one of them
	// would not be valid after that.
	const std::set<easy3d::Plane3*> sfs = edge_source_planes_[ep.edge];

	// A pure edge split: the two faces of the edge keep their vertices and their attributes,
	// and one edge and one vertex are added. (SurfaceMesh::split() would also add a diagonal to
	// each face, which is not what this algorithm expects.)
	const easy3d::SurfaceMesh::Vertex v = mesh->add_vertex(ep.pos);
	const easy3d::SurfaceMesh::Halfedge o1 = mesh->insert_vertex(ep.edge, v);
	const easy3d::SurfaceMesh::Halfedge h1 = mesh->opposite_halfedge(o1);

	// All four halfedges of the two halves of the split edge must carry the source planes:
	// 'ep.edge' keeps its entry and now points to v, and the opposite halfedge of the two halves
	// (which leave v) must get it too. A face behind such an edge then still learns that the edge
	// comes from two planes, and uses the plane triplet to compute intersection points.
	edge_source_planes_[h1] = sfs;
	edge_source_planes_[o1] = sfs;
	edge_source_planes_[mesh->opposite_halfedge(ep.edge)] = sfs;

    vertex_source_planes_[v] = sfs;
    vertex_source_planes_[v].insert(cutter);

    return v;
}


std::vector<easy3d::SurfaceMesh::Face> HypothesisGenerator::cut(easy3d::SurfaceMesh::Face f, easy3d::Plane3* cutter, easy3d::SurfaceMesh* mesh) {
	active_mesh = mesh;

	std::vector<easy3d::SurfaceMesh::Face> new_faces;

    std::vector<Intersection> vts;
    compute_intersections(f, cutter, vts);
    if (vts.size() < 2) // no actual intersection
        return new_faces;
    else if (vts.size() >= 3) {
#if 0
        std::cerr << "This might cause an error: number of intersecting points is " << vts.size() << std::endl;
        for (std::size_t i = 0; i < vts.size(); ++i) {
            const auto &v = vts[i];
            if (v.type == Intersection::EXISTING_VERTEX)
                std::cerr << "\t" << i << ": plane intersects an existing vertex: " << v.vtx
                                  << " (" << mesh->position(v.vtx) << ")" << std::endl;
            else if (v.type == Intersection::NEW_VERTEX)
                std::cerr << "\t" << i << ": plane intersects an edge at (" << v.pos << "). Source: "
                                  << mesh->position(mesh->from_vertex(v.edge))
                                  << ". Target: " << mesh->position(mesh->to_vertex(v.edge))
                                  << std::endl;
        }
#else
        // remove the duplicated vertices

        // mark the duplicated vertices
        std::vector<unsigned char> duplicated(vts.size(), 0);
        for (std::size_t i = 0; i < vts.size(); ++i) {
            if (duplicated[i] == 1)
                continue;
            const auto &va = vts[i];
            easy3d::vec3 a;
            if (va.type == Intersection::EXISTING_VERTEX)
                a = mesh->position(va.vtx);
            else if (va.type == Intersection::NEW_VERTEX)
                a = va.pos;
            for (std::size_t j = i + 1; j < vts.size(); ++j) {
                if (duplicated[j] == 1)
                    continue;
                const auto &vb = vts[j];
                easy3d::vec3 b;
                if (vb.type == Intersection::EXISTING_VERTEX)
                    b = mesh->position(vb.vtx);
                else if (vb.type == Intersection::NEW_VERTEX)
                    b = vb.pos;

                if (easy3d::geom::distance2(a, b) <= Method::snap_sqr_distance_threshold)
                    duplicated[j] = 1;
            }
        }

        // keep those that do not duplicate others
        std::vector<Intersection> new_vts;
        for (std::size_t i = 0; i < vts.size(); ++i) {
            if (duplicated[i] == 0)
                new_vts.push_back(vts[i]);
        }
        vts = new_vts;
#endif
        return new_faces;
    }

    // now we can assume there is only two intersecting points

    easy3d::SurfaceMesh::Vertex v0;
    easy3d::SurfaceMesh::Vertex v1;
    if (vts.size() == 2) {
		// test if the two intersecting points are both very close to an existing vertex.
		// Since we allow snapping, we test if the two intersecting points are the same.
		if (vts[0].type == Intersection::NEW_VERTEX && vts[1].type == Intersection::NEW_VERTEX) {
            v0 = split_edge(vts[0], mesh, cutter);
            v1 = split_edge(vts[1], mesh, cutter);
        }
        else if (vts[0].type == Intersection::NEW_VERTEX && vts[1].type == Intersection::EXISTING_VERTEX) {
            v0 = split_edge(vts[0], mesh, cutter);
            v1 = vts[1].vtx;
        }
        else if (vts[0].type == Intersection::EXISTING_VERTEX && vts[1].type == Intersection::NEW_VERTEX) {
            v0 = vts[0].vtx;
            v1 = split_edge(vts[1], mesh, cutter);
        }
        else if (vts[0].type == Intersection::EXISTING_VERTEX && vts[1].type == Intersection::EXISTING_VERTEX) {
            if (halfedge_exists_between_vertices(mesh, vts[0].vtx, vts[1].vtx))
			    return new_faces;
            else {
                v0 = vts[0].vtx;
                v1 = vts[1].vtx;
            }
        }
	}
	else
        LOG(WARNING) << "This might be an error: number of intersecting points is " << vts.size();

	//////////////////////////////////////////////////////////////////////////

	// the halfedges of the face 'f' that end at v0 and v1
	easy3d::SurfaceMesh::Halfedge h0;
	easy3d::SurfaceMesh::Halfedge h1;
	for (auto h : mesh->halfedges(f)) {
		if (mesh->to_vertex(h) == v0)
			h0 = h;
		else if (mesh->to_vertex(h) == v1)
			h1 = h;
	}

	if (!h0.is_valid() || !h1.is_valid() || v0 == v1)
		return new_faces;

	// the two vertices are already connected by an edge of 'f': the face cannot be split
	if (mesh->find_halfedge(v0, v1).is_valid())
		return new_faces;

    easy3d::VertexGroup* g = facet_attrib_supporting_vertex_group_[f];
    auto face_color = mesh->get_face_property<easy3d::vec3>("color");

	// split the face by inserting the edge (v0, v1)
	easy3d::SurfaceMesh::Halfedge h = mesh->insert_edge(h0, h1);
	if (h.is_valid()) {
		edge_source_planes_[h].insert(facet_attrib_supporting_plane_[f]);
		edge_source_planes_[h].insert(cutter);
		edge_source_planes_[mesh->opposite_halfedge(h)].insert(facet_attrib_supporting_plane_[f]);
		edge_source_planes_[mesh->opposite_halfedge(h)].insert(cutter);

		easy3d::SurfaceMesh::Face f1 = mesh->face(h);
		easy3d::SurfaceMesh::Face f2 = mesh->face(mesh->opposite_halfedge(h));

		// easy3d does not copy the face attributes: the new face lies on the same plane as 'f'
		if (f1.is_valid()) {
			if (facet_attrib_supporting_plane_[f1] == nullptr)
				facet_attrib_supporting_plane_[f1] = facet_attrib_supporting_plane_[f];
			facet_attrib_supporting_vertex_group_[f1] = g;
			if (face_color)
				face_color[f1] = face_color[f];
			new_faces.push_back(f1);
		}
		if (f2.is_valid()) {
			if (facet_attrib_supporting_plane_[f2] == nullptr)
				facet_attrib_supporting_plane_[f2] = facet_attrib_supporting_plane_[f];
			facet_attrib_supporting_vertex_group_[f2] = g;
			if (face_color)
				face_color[f2] = face_color[f];
			new_faces.push_back(f2);
		}
	}
	else
		LOG(WARNING) << "fatal error. should have intersection.";

	return new_faces;
}


void HypothesisGenerator::pairwise_cut(easy3d::SurfaceMesh* mesh)
{
	active_mesh = mesh;

	std::vector<easy3d::SurfaceMesh::Face> all_faces;
	for (auto it : mesh->faces())
		all_faces.push_back(it);

	std::map< easy3d::SurfaceMesh::Face, std::set<easy3d::Plane3 *> > face_cutters;
    for (std::size_t i = 0; i < all_faces.size(); ++i) {
        easy3d::SurfaceMesh::Face f = all_faces[i];
        face_cutters[f] = collect_cutting_planes(f, mesh);
    }

	for (std::size_t i = 0; i < all_faces.size(); ++i) {
		if (!all_faces.empty())
			Method::report_progress(0.25f + 0.7f * (static_cast<float>(i) / static_cast<float>(all_faces.size())));

		easy3d::SurfaceMesh::Face f = all_faces[i];

		std::set<easy3d::Plane3*>& cutting_planes = face_cutters[f];
		if (cutting_planes.empty())
			continue;

		// f will be cut by all the intersecting_faces
		// note: after each cut, the original face doesn't exist any more and it is replaced by multiple pieces.
		//       then each piece will be cut by another face.
		std::vector<easy3d::SurfaceMesh::Face> faces_to_be_cut;
		faces_to_be_cut.push_back(f);
		while (!cutting_planes.empty()) {
			std::set<easy3d::SurfaceMesh::Face> new_faces;			// stores the new faces
			std::set<easy3d::SurfaceMesh::Face> remained_faces;		// faces that will be cut later
            // The planes of the set are in the address order, which changes from run to run, so the
            // plane with the smallest identifier cuts first: the cuts always come in the same order.
            easy3d::Plane3* cutter = *(cutting_planes.begin());
            std::size_t cutter_id = std::size_t(-1);
            for (auto p : cutting_planes) {
                std::map<const easy3d::Plane3*, std::size_t>::const_iterator pos = plane_ids_.find(p);
                if (pos != plane_ids_.end() && pos->second < cutter_id) {
                    cutter_id = pos->second;
                    cutter = p;
                }
            }
			for (std::size_t j = 0; j < faces_to_be_cut.size(); ++j) {
				easy3d::SurfaceMesh::Face current_face = faces_to_be_cut[j];
				std::vector<easy3d::SurfaceMesh::Face> tmp = cut(current_face, cutter, mesh);
				new_faces.insert(tmp.begin(), tmp.end());
				if (tmp.empty()) {
					remained_faces.insert(current_face);
				}
			}
			faces_to_be_cut = std::vector<easy3d::SurfaceMesh::Face>(new_faces.begin(), new_faces.end());
			faces_to_be_cut.insert(faces_to_be_cut.end(), remained_faces.begin(), remained_faces.end());
            cutting_planes.erase(cutter);
		}
	}
}


// compute the intersection of a plane triplet
// returns true if the intersection exists (p returns the point)
bool HypothesisGenerator::intersection_plane_triplet(const easy3d::Plane3* plane1, const easy3d::Plane3* plane2, const easy3d::Plane3* plane3, easy3d::vec3& p) {
	if (plane1 == nullptr || plane2 == nullptr || plane3 == nullptr) {
		LOG(ERROR) << "null planes";
		return false;
	}
	if (plane1 == plane2 || plane2 == plane3) {
		LOG(ERROR) << "identical planes";
		return false;
	}

	if (!easy3d::geom::plane_plane_plane_intersection(*plane1, *plane2, *plane3, p)) {
		// LOG(WARNING) << "the 3 planes do not have exactly one common point";
		return false;
	}

	return true;
}


void HypothesisGenerator::triplet_intersection() {
	triplet_intersection_.clear();

	std::sort(supporting_planes_.begin(), supporting_planes_.end());

	for (std::size_t i = 0; i < supporting_planes_.size(); ++i) {
		easy3d::Plane3* plane1 = supporting_planes_[i];
		for (std::size_t j = i + 1; j < supporting_planes_.size(); ++j) {
			easy3d::Plane3* plane2 = supporting_planes_[j];
			for (std::size_t k = j + 1; k < supporting_planes_.size(); ++k) {
				easy3d::Plane3* plane3 = supporting_planes_[k];

				assert(plane1 < plane2);
				assert(plane2 < plane3);

				easy3d::vec3 p;
				if (intersection_plane_triplet(plane1, plane2, plane3, p)) {
					easy3d::vec3* new_point = new easy3d::vec3(p);
					triplet_intersection_[plane1][plane2][plane3] = new_point; // store the intersection in our data base
					intersecting_points_.push_back(new_point);
				}
			}
		}
	}
}


void HypothesisGenerator::remove_degenerated_facets(easy3d::SurfaceMesh* mesh) {
	active_mesh = mesh;

	// You can't collect all the edges and then collapse them one by one,
	// because collapsing one edge affects other neighboring edges.

	bool degenerated_facet_found = false;
	int count = 0;
	const unsigned int max_collapses = mesh->n_edges();  // a safety bound: every pass removes one edge
	do {
		degenerated_facet_found = false;
		for (auto e : mesh->edges()) {
			const easy3d::SurfaceMesh::Halfedge h = mesh->halfedge(e, 0);
			double sd = easy3d::geom::distance2(mesh->position(mesh->from_vertex(h)), mesh->position(mesh->to_vertex(h)));
			if (sd < Method::snap_sqr_distance_threshold) {
				// An edge that cannot be collapsed is left as it is: a new pass would find it
				// again and again.
				if (mesh->is_collapse_ok(h)) {
					const unsigned int num_edges = mesh->n_edges();
					mesh->collapse(h);
					if (mesh->n_edges() < num_edges) {
						degenerated_facet_found = true;
						++count;
					}
					break;  // Liangliang: only one edge can be collapsed (one may affect others)
				}
			}
		}
	} while (degenerated_facet_found && count < static_cast<int>(max_collapses));

	if (count > 0)
		LOG(INFO) << count << " degenerate edges collapsed";
}


easy3d::vec3* HypothesisGenerator::query_intersection(easy3d::Plane3* plane1, easy3d::Plane3* plane2, easy3d::Plane3* plane3) {
	easy3d::Plane3* min_plane = std::min(std::min(plane1, plane2), plane3);
	easy3d::Plane3* max_plane = std::max(std::max(plane1, plane2), plane3);

	easy3d::Plane3* mid_plane = nullptr;
	if (plane1 != min_plane && plane1 != max_plane)
		mid_plane = plane1;
	else if (plane2 != min_plane && plane2 != max_plane)
		mid_plane = plane2;
	else if (plane3 != min_plane && plane3 != max_plane)
		mid_plane = plane3;

	if (triplet_intersection_.find(min_plane) == triplet_intersection_.end())
		return nullptr;

	std::map<easy3d::Plane3*, std::map<easy3d::Plane3*, easy3d::vec3*> >& tmp2 = triplet_intersection_[min_plane];
	if (tmp2.find(mid_plane) == tmp2.end())
		return nullptr;

	std::map<easy3d::Plane3*, easy3d::vec3*>& tmp3 = tmp2[mid_plane];
	if (tmp3.find(max_plane) == tmp3.end())
		return nullptr;

	return tmp3[max_plane];
}



easy3d::SurfaceMesh* HypothesisGenerator::generate() {
	if (!cloud_)
		return nullptr;

	if (easy3d::vertex_groups(cloud_).empty()) {
		LOG(WARNING) << "planar segments do not exist";
		return nullptr;
	}

	Method::report_progress(0.0f);

	collect_valid_planes();
	Method::report_progress(0.05f);

	easy3d::SurfaceMesh* bbox_mesh = construct_bbox_mesh();
	Method::report_progress(0.1f);
	easy3d::SurfaceMesh* mesh = compute_proxy_mesh(bbox_mesh);
	// the bbox mesh is only a helper for constructing the proxy mesh
	delete bbox_mesh;
	bbox_mesh = nullptr;

	if (!mesh)
		return nullptr;

	active_mesh = mesh;

	check_source_planes(mesh);

	facet_attrib_supporting_vertex_group_ = mesh->face_property<easy3d::VertexGroup*>(Method::facet_attrib_supporting_vertex_group);
	facet_attrib_supporting_plane_ = mesh->face_property<easy3d::Plane3*>("FacetSupportingPlane");
	edge_source_planes_ = mesh->halfedge_property< std::set<easy3d::Plane3*> >("EdgeSourcePlanes");
	vertex_source_planes_ = mesh->vertex_property< std::set<easy3d::Plane3*> >("VertexSourcePlanes");

	Method::report_progress(0.15f);
	triplet_intersection();
	Method::report_progress(0.25f);
	pairwise_cut(mesh);
	check_source_planes(mesh);

	remove_degenerated_facets(mesh);
	check_source_planes(mesh);

	Method::report_progress(1.0f);

	facet_attrib_supporting_vertex_group_.reset();
	facet_attrib_supporting_plane_.reset();
	edge_source_planes_.reset();
	vertex_source_planes_.reset();

	return mesh;
}


void HypothesisGenerator::clear() {
	for (std::size_t i = 0; i < supporting_planes_.size(); ++i)
		delete supporting_planes_[i];
	supporting_planes_.clear();

	for (std::size_t i = 0; i < retired_planes_.size(); ++i)
		delete retired_planes_[i];
	retired_planes_.clear();

	for (std::size_t i = 0; i < intersecting_points_.size(); ++i)
		delete intersecting_points_[i];
	intersecting_points_.clear();

	// the intersection database points into the storage released above
	triplet_intersection_.clear();

	plane_ids_.clear();
	next_plane_id_ = 0;
}




float HypothesisGenerator::compute_point_confidences(easy3d::PointCloud* cloud, int s1 /* = 6 */, int s2 /* = 16 */, int s3 /* = 32 */) {
	std::vector<easy3d::vec3>& points = cloud->points();
	auto planar_qualities = cloud->vertex_property<float>(POINT_CONFIDENCE_PROPERTY);

	easy3d::KdTreeSearch kdtree;
	kdtree.begin();
	kdtree.add_vertex_set(cloud);
	kdtree.end();

	std::vector<int> neighbor_size;
	neighbor_size.push_back(s1);
	neighbor_size.push_back(s2);
	neighbor_size.push_back(s3);

	std::vector< std::vector<double> > eigen_values(3);
	for (int i = 0; i < 3; ++i)
		eigen_values[i].resize(3);

	double total = 0;
	const std::size_t progress_step = std::max<std::size_t>(1, points.size() / 100);
	for (std::size_t i = 0; i < points.size(); ++i) {
		if (i % progress_step == 0)
			Method::report_progress(0.05f + 0.55f * (static_cast<float>(i) / static_cast<float>(points.size())));
		const easy3d::vec3& p = points[i];
		for (int j = 0; j < 3; ++j) {
			std::vector<unsigned int> neighbors;
			std::vector<double> sqr_distances;
			kdtree.find_closest_K_points(p, neighbor_size[j], neighbors, sqr_distances);

			easy3d::PrincipalAxes<3, float> pca;
			pca.begin();
			double avg = 0;
			for (unsigned int k = 0; k < neighbors.size(); ++k) {
				pca.add_point(points[neighbors[k]]);
				if (j == 0) {
					avg += std::sqrt(sqr_distances[k]);
				}
			}
			pca.end();
			if (!neighbors.empty())
				total += (avg / neighbors.size());

			for (int k = 0; k < 3; ++k)
				eigen_values[j][k] = pca.eigen_value(3 - k - 1); // eigen values are sorted in descending order

			assert(eigen_values[j][0] <= eigen_values[j][1] && eigen_values[j][1] <= eigen_values[j][2]);
		}

		double conf = 0.0;
		for (int j = 0; j < 3; ++j) {
			conf += (1 - 3.0 * eigen_values[j][0] / (eigen_values[j][0] + eigen_values[j][1] + eigen_values[j][2])) * (eigen_values[j][1] / eigen_values[j][2]);
		}
		conf /= 3.0;
		planar_qualities[easy3d::PointCloud::Vertex(static_cast<unsigned int>(i))] = static_cast<float>(conf);
	}
	return static_cast<float>(total / points.size());
}


void HypothesisGenerator::compute_confidences(easy3d::SurfaceMesh* mesh, bool use_confidence /* = false */) {
	active_mesh = mesh;

	facet_attrib_supporting_vertex_group_ = mesh->face_property<easy3d::VertexGroup*>(Method::facet_attrib_supporting_vertex_group);

	Method::report_progress(0.0f);

	easy3d::StopWatch w;
	LOG(INFO) << "computing point confidences...";
	// The confidence of a point (Equation 3 of the paper): the eigenvalues of the local
	// covariance at three neighborhood sizes, and the local density. The average spacing gives
	// the radius of the α-shape meshes below.
	double avg_spacing = compute_point_confidences(cloud_, 6, 16, 25);
	Method::report_progress(0.6f);
	float radius = static_cast<float>(avg_spacing)* 5.0f;
	LOG(INFO) << "done. avg spacing: " << avg_spacing << ". " << w.elapsed_seconds() << " sec.";

	std::vector<easy3d::VertexGroup*>& groups = easy3d::vertex_groups(cloud_);
	const std::vector<easy3d::vec3>& pts = cloud_->points();

	float max_dist = 0;
	for (std::size_t i = 0; i < groups.size(); ++i) {
		easy3d::VertexGroup* g = groups[i];
		const easy3d::Plane3& plane = g->plane();
		for (std::size_t j = 0; j < g->size(); ++j) {
			int idx = g->at(j);
			const easy3d::vec3& p = pts[idx];
			float sdist = plane.squared_ditance(p);
			max_dist = std::max(max_dist, sdist);
		}
	}
	max_dist = std::sqrt(max_dist);
	max_dist_ = max_dist;

	//////////////////////////////////////////////////////////////////////////

	auto facet_attrib_supporting_point_num = mesh->face_property<double>(Method::facet_attrib_supporting_point_num);
	auto facet_attrib_facet_area = mesh->face_property<double>(Method::facet_attrib_facet_area);
	auto facet_attrib_covered_area = mesh->face_property<double>(Method::facet_attrib_covered_area);

	LOG(INFO) << "computing face confidences...";
	w.start();
	const float num_faces = static_cast<float>(std::max<std::size_t>(1, mesh->n_faces()));
	float face_index = 0.0f;
	for (auto f : mesh->faces()) {
		Method::report_progress(0.6f + 0.39f * (face_index++ / num_faces));
		double face_area = easy3d::geom::facet_area(mesh, f);
		if (face_area < 1e-16) {
			LOG(ERROR) << "degenerate facet with area: " << face_area;
			for (auto h : mesh->halfedges(f)) {
				LOG(ERROR) << mesh->position(mesh->to_vertex(h));
			}
			LOG(ERROR) << "";
			continue;
		}

		easy3d::VertexGroup* g = facet_attrib_supporting_vertex_group_[f];

		std::vector<unsigned int> points;
		// Data fitting (Equation 2 of the paper): the points close to the face. With
		// use_confidence, each point counts with its own confidence; otherwise it counts as one.
		double num = facet_points_projected_in(cloud_, g, f, max_dist, points);
		if (use_confidence)
			facet_attrib_supporting_point_num[f] = num;
		else
			facet_attrib_supporting_point_num[f] = static_cast<double>(points.size());

		facet_attrib_facet_area[f] = face_area;

		// Point coverage (Equation 5 of the paper): the area of the α-shape mesh of the points,
		// which is the part of the face that the points cover. The radius is r_c = 5 · density.
		easy3d::SurfaceMesh* alpha_mesh = easy3d::AlphaShapeMesh::apply(cloud_, points, g->plane(), radius);
		double covered_area = 0;
		if (alpha_mesh) {
			for (auto it : alpha_mesh->faces())
				covered_area += easy3d::geom::facet_area(alpha_mesh, it);
			delete alpha_mesh;
		}
		facet_attrib_covered_area[f] = covered_area;

		if (covered_area > face_area) {
			// this may not be an error (floating point precision limit)
			facet_attrib_covered_area[f] = face_area;
		}
	}

	facet_attrib_supporting_vertex_group_.reset();

	Method::report_progress(1.0f);

	LOG(INFO) << "done. " << w.elapsed_seconds() << " sec.";
}


float HypothesisGenerator::facet_points_projected_in(const easy3d::PointCloud* cloud, easy3d::VertexGroup* g, easy3d::SurfaceMesh::Face f, float max_dist, std::vector<unsigned int>& points) {
	const easy3d::Plane3& plane = g->plane();
	const easy3d::vec3 orig = easy3d::geom::plane_point(plane);
	const easy3d::vec3& base1 = plane.base1();
	const easy3d::vec3& base2 = plane.base2();

	const easy3d::geom::Polygon3d& plg3d = easy3d::geom::facet_polygon(active_mesh, f);
	const easy3d::geom::Polygon2d& plg2d = easy3d::geom::to_2d(orig, base1, base2, plg3d);
	const std::vector<easy3d::vec3>& pts = cloud->points();
	auto confidences = cloud->get_vertex_property<float>(POINT_CONFIDENCE_PROPERTY);

	points.clear();
	float epsilon = max_dist * 0.5f;// considering noise and outliers
	float count = 0.0f;
	for (std::size_t i = 0; i < g->size(); ++i) {
		unsigned int idx = g->at(i);
		const easy3d::vec3& p = pts[idx];
		const easy3d::vec2& q = easy3d::geom::to_2d(orig, base1, base2, p);
		if (easy3d::geom::point_is_in_polygon(plg2d, q)) {
			points.push_back(idx);
			float dist = std::sqrt(plane.squared_ditance(p));
			if (dist < epsilon) { // in case of numerical issues (floating point precision)
				const float confidence = confidences ? confidences[easy3d::PointCloud::Vertex(idx)] : 1.0f;
				count += (1 - dist / epsilon) * confidence;
			}
		}
	}

	return count;
}



HypothesisGenerator::Adjacency HypothesisGenerator::extract_adjacency(easy3d::SurfaceMesh* mesh) {
	active_mesh = mesh;

	vertex_source_planes_ = mesh->get_vertex_property< std::set<easy3d::Plane3*> >("VertexSourcePlanes");

	// An edge is denoted by its two end points. The three planes of a point identify that point:
	// the identifiers do not depend on the addresses of the planes, which are different in each
	// run. The order of the points here is the order of the constraints of the linear program, so
	// the reconstruction would give another result if the order came from the addresses.
	typedef std::array<std::size_t, 3>								Point_id;
	typedef std::map< Point_id, std::set<easy3d::SurfaceMesh::Halfedge> >	Edge_map;
	typedef std::map< Point_id, Edge_map >								Face_pool;
	Face_pool face_pool;

	auto point_id = [this](const std::set<easy3d::Plane3*>& planes) {
		std::size_t id[3] = { std::size_t(-1), std::size_t(-1), std::size_t(-1) };
		std::size_t k = 0;
		for (auto p : planes) {
			if (k == 3)
				break;
			std::map<const easy3d::Plane3*, std::size_t>::const_iterator pos = plane_ids_.find(p);
			id[k++] = (pos == plane_ids_.end() ? std::size_t(-1) : pos->second);
		}
		std::sort(id, id + 3);
		return Point_id{ id[0], id[1], id[2] };
	};

	for (auto h : mesh->halfedges()) {
		if (!mesh->face(h).is_valid())
			continue;

		easy3d::SurfaceMesh::Vertex sd = mesh->from_vertex(h);
		easy3d::SurfaceMesh::Vertex td = mesh->to_vertex(h);

		std::set<easy3d::Plane3*>& set_s = vertex_source_planes_[sd];
		std::set<easy3d::Plane3*>& set_t = vertex_source_planes_[td];
		assert(set_s.size() == 3);
		assert(set_t.size() == 3);

		Point_id s = point_id(set_s);
		Point_id t = point_id(set_t);
		if (t < s)
			std::swap(s, t);
		face_pool[s][t].insert(h);
	}


#ifdef DISPLAY_ADJACENCY_STATISTICS
	std::map<std::size_t, std::size_t>   num_each_sized_fans;
	for (std::size_t i = 1; i < 20; ++i)
		num_each_sized_fans[i] = 0;
#endif

	Adjacency fans;
	Face_pool::const_iterator it = face_pool.begin();
	for (; it != face_pool.end(); ++it) {
		const Edge_map& tmp = it->second;
		Edge_map::const_iterator cur = tmp.begin();
		for (; cur != tmp.end(); ++cur) {
			const std::set<easy3d::SurfaceMesh::Halfedge>& faces = cur->second;
			SuperEdge fan;
			fan.insert(fan.end(), faces.begin(), faces.end());
			fans.push_back(fan);

#ifdef DISPLAY_ADJACENCY_STATISTICS
			++num_each_sized_fans[fan.size()];
#endif
		}
	}

#ifdef DISPLAY_ADJACENCY_STATISTICS
	std::map<std::size_t, std::size_t>::iterator pos = num_each_sized_fans.begin();
	for (; pos != num_each_sized_fans.end(); ++pos) {
		if (pos->second > 0)
			std::cout << "\t" << pos->first << " - sized fans: " << pos->second << std::endl;
	}
#endif

	vertex_source_planes_.reset();

	return fans;
}


bool HypothesisGenerator::ready_for_optimization(easy3d::SurfaceMesh* mesh) const {
	return (
		supporting_planes_.size() > 4 &&
		static_cast<bool>(mesh->get_face_property<double>(Method::facet_attrib_supporting_point_num)) &&
		static_cast<bool>(mesh->get_face_property<double>(Method::facet_attrib_facet_area)) &&
		static_cast<bool>(mesh->get_face_property<double>(Method::facet_attrib_covered_area))
		);
}
