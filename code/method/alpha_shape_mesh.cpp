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

#include <method/alpha_shape_mesh.h>

#include <easy3d/algo/delaunay_2d.h>

#include <cmath>
#include <map>


// The radius of the circle around the three points: the circumcircle. It tells if a triangle of
// the Delaunay triangulation belongs to the alpha shape: it does when the radius is not larger
// than the radius of the alpha shape.
// A triangle without area has no circumcircle; it is never a part of the alpha shape.
static double circumradius(const easy3d::vec2& a, const easy3d::vec2& b, const easy3d::vec2& c) {
    const double ax = a.x, ay = a.y;
    const double bx = b.x, by = b.y;
    const double cx = c.x, cy = c.y;

    const double d = 2.0 * (ax * (by - cy) + bx * (cy - ay) + cx * (ay - by));
    if (std::abs(d) < 1e-30)
        return HUGE_VAL;

    const double a2 = ax * ax + ay * ay;
    const double b2 = bx * bx + by * by;
    const double c2 = cx * cx + cy * cy;

    // the center of the circumcircle
    const double ux = (a2 * (by - cy) + b2 * (cy - ay) + c2 * (ay - by)) / d;
    const double uy = (a2 * (cx - bx) + b2 * (ax - cx) + c2 * (bx - ax)) / d;

    return std::sqrt((ax - ux) * (ax - ux) + (ay - uy) * (ay - uy));
}


easy3d::SurfaceMesh* AlphaShapeMesh::apply(const easy3d::PointCloud* cloud, const std::vector<unsigned int>& point_indices, const Plane3d& plane, float radius) {
	if (point_indices.size() < 10) {
		// very few points - no need to compute AlphaShapeMesh
        return nullptr;
	}

	const std::vector<vec3>& points = cloud->points();

	// the points in the coordinate system of the plane
	std::vector<easy3d::vec2> pts;
	pts.reserve(point_indices.size());
	for (std::size_t i = 0; i < point_indices.size(); ++i) {
        unsigned int idx = point_indices[i];
		pts.push_back(plane.to_2d(points[idx]));
	}

	// The alpha shape is a part of the Delaunay triangulation of the points: the triangles whose
	// circumcircle is not larger than the alpha shape.
	easy3d::Delaunay2 dt;
	dt.set_vertices(pts);

	easy3d::SurfaceMesh* mesh = new easy3d::SurfaceMesh;

	// the vertex of the mesh that belongs to a point of the triangulation
	std::map<unsigned int, easy3d::SurfaceMesh::Vertex> vertex_of;

	for (unsigned int t = 0; t < dt.nb_triangles(); ++t) {
		const unsigned int i0 = dt.tri_vertex(t, 0);
		const unsigned int i1 = dt.tri_vertex(t, 1);
		const unsigned int i2 = dt.tri_vertex(t, 2);

		if (circumradius(dt.vertex(i0), dt.vertex(i1), dt.vertex(i2)) > radius)
			continue;

		easy3d::SurfaceMesh::Vertex tri[3];
		const unsigned int index[3] = {i0, i1, i2};
		for (int j = 0; j < 3; ++j) {
			auto it = vertex_of.find(index[j]);
			if (it == vertex_of.end()) {
				// the 2D point is lifted into the 3D space by the plane
				const easy3d::SurfaceMesh::Vertex v = mesh->add_vertex(plane.to_3d(dt.vertex(index[j])));
				vertex_of[index[j]] = v;
				tri[j] = v;
			}
			else
				tri[j] = it->second;
		}

		mesh->add_triangle(tri[0], tri[1], tri[2]);
	}

	if (mesh->n_faces() == 0) {
		delete mesh;
		return nullptr;
	}

	return mesh;
}
