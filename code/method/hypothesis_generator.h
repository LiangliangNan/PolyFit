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

#ifndef _HYPOTHESIS_GENERATOR_
#define _HYPOTHESIS_GENERATOR_

#include <method/method_common.h>
#include <method/types.h>
#include <method/vertex_group.h>

#include <easy3d/core/point_cloud.h>
#include <easy3d/core/surface_mesh.h>

#include <map>
#include <set>
#include <string>
#include <vector>


class METHOD_API HypothesisGenerator
{
public:
	// 'cloud' is the input point cloud. Its vertex groups (see method/vertex_group.h) are the
	// planar segments.
	explicit HypothesisGenerator(easy3d::PointCloud* cloud);

	// Builds the planar segments of a point cloud from the per-point property
	// "v:primitive_index" (the vertex group files store the segments that way). The segments
	// replace the ones of a previous call. The groups are stored in the point cloud, see
	// vertex_groups() in method/vertex_group.h.
	static void build_vertex_groups(easy3d::PointCloud* cloud);
	~HypothesisGenerator();

	void refine_planes();

	easy3d::SurfaceMesh* generate();

	void compute_confidences(easy3d::SurfaceMesh* mesh, bool use_confidence = false);

	// Intersection: a set of 'faces' intersecting at a common edge
	struct SuperEdge : public std::vector<easy3d::SurfaceMesh::Halfedge> {
		const vec3* s;
		const vec3* t;
	};
	typedef std::vector<SuperEdge>		Adjacency;

	// the adjacency information will be used to formulate the hard constraints.
	Adjacency extract_adjacency(easy3d::SurfaceMesh* mesh);

	bool ready_for_optimization(easy3d::SurfaceMesh* mesh) const;

private:
	// construct mesh for the bbox of the point set
	easy3d::SurfaceMesh* construct_bbox_mesh();

	easy3d::SurfaceMesh* compute_proxy_mesh(easy3d::SurfaceMesh* bbox_mesh);

	// pairwise cut
	void pairwise_cut(easy3d::SurfaceMesh* mesh);

private:
	void collect_valid_planes();

	void merge(VertexGroup* g1, VertexGroup* g2);

	// test if face 'f' intersects plane 'plane'
	bool do_intersect(easy3d::SurfaceMesh::Face f, Plane3d* plane);

	struct Intersection {
		enum Type { EXISTING_VERTEX, NEW_VERTEX };

		explicit Intersection(Type t) : type(t), vtx(), edge(), pos(0.0f, 0.0f, 0.0f) {}
		Type type;

		// for EXISTING_VERTEX
		easy3d::SurfaceMesh::Vertex vtx;

		// for NEW_VERTEX
		easy3d::SurfaceMesh::Halfedge edge;
		vec3						pos;
	};

	// compute the intersecting points of a face 'f' and a 'plane'. The intersecting points are returned
	// by 'existing_vts' (if the plane intersects the face at its vertices) and 'new_vts' (if the plane
	// intersects the face at its edges).
	void compute_intersections(
			easy3d::SurfaceMesh::Face f,
			Plane3d* plane,
			std::vector<Intersection>& intersections
	);

	std::vector<easy3d::SurfaceMesh::Face> cut(easy3d::SurfaceMesh::Face f, Plane3d* cutter, easy3d::SurfaceMesh* mesh);

	// split an existing edge, meanwhile, assign the new edges the original source faces (the old edge
	// lies in the intersection of the two faces)
	easy3d::SurfaceMesh::Vertex split_edge(const Intersection& ep, easy3d::SurfaceMesh* mesh, Plane3d* cutting_plane);

	// collect all faces in 'mesh' that intersect 'face'
	std::set<Plane3d*> collect_cutting_planes(easy3d::SurfaceMesh::Face face, easy3d::SurfaceMesh* mesh);

	void triplet_intersection();

	// query the intersecting point for existing data base, i.e., triplet_intersection_
	vec3* query_intersection(Plane3d* plane1, Plane3d* plane2, Plane3d* plane3);

	// compute the intersection of a plane triplet
	// returns true if the intersection exists (p returns the point)
	bool intersection_plane_triplet(const Plane3d* plane1, const Plane3d* plane2, const Plane3d* plane3, vec3& p);

	// the pairwise intersection may result in tiny faces and we may have numerical problems when computing the
	// face confidences where face area is the denominator. To handle this, we simply remove these degenerate
	// faces by collapsing the edges.
	void remove_degenerated_facets(easy3d::SurfaceMesh* mesh);

	// std::vector<unsigned int>& points returns the point indices projected in f.
	// returns the 'number' of points projected in f (accounts for a notion of confidence)
	float facet_points_projected_in(const easy3d::PointCloud* cloud, VertexGroup* g, easy3d::SurfaceMesh::Face f, float max_dist, std::vector<unsigned int>& points);

	// returns average spacing
	float compute_point_confidences(easy3d::PointCloud* cloud, int s1 = 6, int s2 = 16, int s3 = 32);

	// clear cached intermediate results
	void clear();

private:
	easy3d::PointCloud* cloud_;

	easy3d::SurfaceMesh::FaceProperty<VertexGroup*>			facet_attrib_supporting_vertex_group_;
	easy3d::SurfaceMesh::FaceProperty<Plane3d*>				facet_attrib_supporting_plane_;

	std::vector<VertexGroup*>		plane_segments_;
	std::map<VertexGroup*, Plane3d*>	vertex_group_plane_;

	std::vector<Plane3d*>  supporting_planes_;		// including the bbox face planes

	// planes of previous runs: the meshes those runs produced may still reference
	// them through their facet attributes, so keep them alive until 'clear()'
	std::vector<Plane3d*>  retired_planes_;
	float				   max_dist_;				// maximum distance to the supporting plane

	// How to use: triplet_intersection_[plane_min][plane_mid][plane_max]
	std::map<Plane3d*, std::map<Plane3d*, std::map<Plane3d*, vec3*> > >  triplet_intersection_;

	// precomputed intersecting points of all plane triplets
	std::vector<vec3*>		intersecting_points_;

	// to avoid numerical issues (there are always small differences when computing the intersecting
	// point of a plane triplet), I store how a edge is computed (from two planes). Then, I just need
	// to query the intersecting point of a plane triplet
	// from a precomputed table. By doing so, I can avoid this numerical issues.
	easy3d::SurfaceMesh::HalfedgeProperty< std::set<Plane3d*> > edge_source_planes_;

	// to avoid numerical issues (due to floating point precision, there are always small differences
	// when computing the intersection of a plane triplet), I store how a vertex is computed (from
	// three planes). Then, I just need to compare the three plane to identify if two points are the same.
	easy3d::SurfaceMesh::VertexProperty< std::set<Plane3d*> > vertex_source_planes_;
};

#endif
