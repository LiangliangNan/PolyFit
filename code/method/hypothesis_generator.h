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


#ifndef POLYFIT_HYPOTHESIS_GENERATOR_H
#define POLYFIT_HYPOTHESIS_GENERATOR_H

#include <method/method_common.h>

#include <easy3d/core/plane.h>
#include <easy3d/core/point_cloud.h>
#include <easy3d/core/surface_mesh.h>
#include <easy3d/core/vertex_group.h>

#include <map>
#include <set>
#include <string>
#include <vector>


/**
 * @brief Generates the candidate faces of a point cloud (Section 4 of the PolyFit paper).
 * @details The class refines the supporting planes of the planar segments (Section 4, "Plane
 *      refinement") and intersects the refined planes pairwise (Section 4, "Pairwise
 *      intersecting"). It also computes the confidences that the face selection needs
 *      (Section 5.1). The method is described in "PolyFit: Polygonal Surface Reconstruction
 *      from Point Clouds", Liangliang Nan and Peter Wonka, ICCV 2017.
 */
class METHOD_API HypothesisGenerator
{
public:
	/**
	 * @brief Creates the generator for a point cloud.
	 * @param cloud The input point cloud. Its vertex groups (see easy3d/core/vertex_group.h)
	 *      are the planar segments.
	 */
	explicit HypothesisGenerator(easy3d::PointCloud* cloud);

	// Builds the planar segments of a point cloud from the per-point property
	// "v:primitive_index" (the vertex group files store the segments that way). The segments
	// replace the ones of a previous call. The groups are stored in the point cloud, see
	// easy3d::vertex_groups() in easy3d/core/vertex_group.h.
	static void build_vertex_groups(easy3d::PointCloud* cloud);

	/**
	 * @brief Destroys the generator and the meshes it owns.
	 */
	~HypothesisGenerator();

	/**
	 * @brief Refines the plane of each vertex group, and then tries to merge the groups that
	 *      lie on the same plane.
	 * @details This is the plane refinement of Section 4 of the paper. Two segments merge when
	 *      the angle between their planes is below 10 degrees and more than
	 *      min(|s_i|, |s_j|) / 5 points lie on both planes. The merged segment gets a plane
	 *      fitted by PCA. The process repeats until no pair merges.
	 */
	void refine_planes();

	/**
	 * @brief Generates the candidate faces: the facets of the arrangement of the planes.
	 * @details The planes are the ones of the vertex groups and the six faces of the bounding
	 *      box. Each facet of the arrangement is a candidate face. This is the pairwise
	 *      intersecting of Section 4 of the paper: the planes are cropped by the bounding box of
	 *      the point cloud and cut pairwise, which keeps the incidence information. An edge of
	 *      the result joins four candidate faces or is a boundary.
	 * @return The new candidate mesh, which the caller owns.
	 */
	easy3d::SurfaceMesh* generate();

	/**
	 * @brief Computes the confidence of the candidate faces and stores it in the mesh.
	 * @details Two terms of Section 5.1 of the paper are stored per face: the number of points
	 *      that support the face, which gives the data fitting term (Equations 1 and 2), and the
	 *      area covered by the α-shape mesh of these points, which gives the point coverage term
	 *      (Equation 5). The confidence of a point comes from Equation 3.
	 * @param mesh The candidate mesh, e.g. the result of generate().
	 * @param use_confidence If true, the confidence of a point gives its weight in the data
	 *      fitting term; if false, all the points have the same weight.
	 */
	void compute_confidences(easy3d::SurfaceMesh* mesh, bool use_confidence = false);

	/**
	 * @brief A set of faces that intersect at one edge.
	 */
	struct SuperEdge : public std::vector<easy3d::SurfaceMesh::Halfedge> {
		const easy3d::vec3* s;
		const easy3d::vec3* t;
	};
	typedef std::vector<SuperEdge>		Adjacency;

	/**
	 * @brief Extracts the adjacency of the faces of a candidate mesh.
	 * @details The adjacency is used to formulate the hard constraints of the linear program.
	 * @param mesh The candidate mesh.
	 * @return The set of edges at which several faces intersect.
	 */
	Adjacency extract_adjacency(easy3d::SurfaceMesh* mesh);

	/**
	 * @brief Tells if the candidate mesh has everything that the optimization needs.
	 * @param mesh The candidate mesh.
	 * @return True if the hard constraints can be built.
	 */
	bool ready_for_optimization(easy3d::SurfaceMesh* mesh) const;

private:
	// construct mesh for the bbox of the point set
	easy3d::SurfaceMesh* construct_bbox_mesh();

	easy3d::SurfaceMesh* compute_proxy_mesh(easy3d::SurfaceMesh* bbox_mesh);

	// pairwise cut
	void pairwise_cut(easy3d::SurfaceMesh* mesh);

private:
	void collect_valid_planes();

	void merge(easy3d::VertexGroup* g1, easy3d::VertexGroup* g2);

	// test if face 'f' intersects plane 'plane'
	bool do_intersect(easy3d::SurfaceMesh::Face f, easy3d::Plane3* plane);

	struct Intersection {
		enum Type { EXISTING_VERTEX, NEW_VERTEX };

		explicit Intersection(Type t) : type(t), vtx(), edge(), pos(0.0f, 0.0f, 0.0f) {}
		Type type;

		// for EXISTING_VERTEX
		easy3d::SurfaceMesh::Vertex vtx;

		// for NEW_VERTEX
		easy3d::SurfaceMesh::Halfedge edge;
		easy3d::vec3						pos;
	};

	// compute the intersecting points of a face 'f' and a 'plane'. The intersecting points are returned
	// by 'existing_vts' (if the plane intersects the face at its vertices) and 'new_vts' (if the plane
	// intersects the face at its edges).
	void compute_intersections(
			easy3d::SurfaceMesh::Face f,
			easy3d::Plane3* plane,
			std::vector<Intersection>& intersections
	);

	std::vector<easy3d::SurfaceMesh::Face> cut(easy3d::SurfaceMesh::Face f, easy3d::Plane3* cutter, easy3d::SurfaceMesh* mesh);

	// split an existing edge, meanwhile, assign the new edges the original source faces (the old edge
	// lies in the intersection of the two faces)
	easy3d::SurfaceMesh::Vertex split_edge(const Intersection& ep, easy3d::SurfaceMesh* mesh, easy3d::Plane3* cutting_plane);

	// collect all faces in 'mesh' that intersect 'face'
	std::set<easy3d::Plane3*> collect_cutting_planes(easy3d::SurfaceMesh::Face face, easy3d::SurfaceMesh* mesh);

	void triplet_intersection();

	// query the intersecting point for existing data base, i.e., triplet_intersection_
	easy3d::vec3* query_intersection(easy3d::Plane3* plane1, easy3d::Plane3* plane2, easy3d::Plane3* plane3);

	// compute the intersection of a plane triplet
	// returns true if the intersection exists (p returns the point)
	bool intersection_plane_triplet(const easy3d::Plane3* plane1, const easy3d::Plane3* plane2, const easy3d::Plane3* plane3, easy3d::vec3& p);

	// the pairwise intersection may result in tiny faces and we may have numerical problems when computing the
	// face confidences where face area is the denominator. To handle this, we simply remove these degenerate
	// faces by collapsing the edges.
	void remove_degenerated_facets(easy3d::SurfaceMesh* mesh);

	// std::vector<unsigned int>& points returns the point indices projected in f.
	// returns the 'number' of points projected in f (accounts for a notion of confidence)
	float facet_points_projected_in(const easy3d::PointCloud* cloud, easy3d::VertexGroup* g, easy3d::SurfaceMesh::Face f, float max_dist, std::vector<unsigned int>& points);

	// returns average spacing
	float compute_point_confidences(easy3d::PointCloud* cloud, int s1 = 6, int s2 = 16, int s3 = 32);

	// clear cached intermediate results
	void clear();

private:
	easy3d::PointCloud* cloud_;

	easy3d::SurfaceMesh::FaceProperty<easy3d::VertexGroup*>			facet_attrib_supporting_vertex_group_;
	easy3d::SurfaceMesh::FaceProperty<easy3d::Plane3*>				facet_attrib_supporting_plane_;

	std::vector<easy3d::VertexGroup*>		plane_segments_;
	std::map<easy3d::VertexGroup*, easy3d::Plane3*>	vertex_group_plane_;

	std::vector<easy3d::Plane3*>  supporting_planes_;		// including the bbox face planes

	// The identifier of a plane: its position in the creation order. The planes are kept in
	// pointer-ordered containers, whose iteration order follows the memory addresses, and the
	// addresses differ from run to run. The identifier gives the planes an order that does not
	// change, so the same input gives a model whose vertices and faces are in the same order.
	std::map<const easy3d::Plane3*, std::size_t>  plane_ids_;
	std::size_t                                  next_plane_id_;		// the identifier of the next plane

	// planes of previous runs: the meshes those runs produced may still reference
	// them through their facet attributes, so keep them alive until 'clear()'
	std::vector<easy3d::Plane3*>  retired_planes_;
	float				   max_dist_;				// maximum distance to the supporting plane

	// How to use: triplet_intersection_[plane_min][plane_mid][plane_max]
	std::map<easy3d::Plane3*, std::map<easy3d::Plane3*, std::map<easy3d::Plane3*, easy3d::vec3*> > >  triplet_intersection_;

	// precomputed intersecting points of all plane triplets
	std::vector<easy3d::vec3*>		intersecting_points_;

	// to avoid numerical issues (there are always small differences when computing the intersecting
	// point of a plane triplet), I store how a edge is computed (from two planes). Then, I just need
	// to query the intersecting point of a plane triplet
	// from a precomputed table. By doing so, I can avoid this numerical issues.
	easy3d::SurfaceMesh::HalfedgeProperty< std::set<easy3d::Plane3*> > edge_source_planes_;

	// to avoid numerical issues (due to floating point precision, there are always small differences
	// when computing the intersection of a plane triplet), I store how a vertex is computed (from
	// three planes). Then, I just need to compare the three plane to identify if two points are the same.
	easy3d::SurfaceMesh::VertexProperty< std::set<easy3d::Plane3*> > vertex_source_planes_;
};

#endif  // POLYFIT_HYPOTHESIS_GENERATOR_H
