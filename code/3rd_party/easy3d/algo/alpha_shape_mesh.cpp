/** \cond LICENSE
 * Copyright (C) 2015 Liangliang Nan <liangliang.nan@gmail.com>
 * https://3d.bk.tudelft.nl/liangliang/
 *
 * This file is part of Easy3D. If it is useful in your research/work,
 * I would be grateful if you show your appreciation by citing it:
 * ------------------------------------------------------------------
 *      Liangliang Nan.
 *      Easy3D: a lightweight, easy-to-use, and efficient C++ library
 *      for processing and rendering 3D data.
 *      Journal of Open Source Software, 6(64), 3255, 2021.
 * ------------------------------------------------------------------
 *
 * Easy3D is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License Version 3
 * as published by the Free Software Foundation.
 *
 * Easy3D is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program. If not, see <http://www.gnu.org/licenses/>.
 \endcond */


#include <easy3d/algo/alpha_shape_mesh.h>

#include <easy3d/algo/delaunay_2d.h>

#include <cmath>
#include <map>


namespace easy3d {


// The radius of the circle around the three points: the circumcircle. It tells if a triangle of
// the Delaunay triangulation belongs to the alpha shape: it does when the radius is not larger
// than the radius of the alpha shape.
// A triangle without area has no circumcircle; it is never a part of the alpha shape.
static double circumradius(const vec2& a, const vec2& b, const vec2& c) {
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


SurfaceMesh* AlphaShapeMesh::apply(const PointCloud* cloud, const std::vector<unsigned int>& point_indices, const Plane3& plane, float radius) {
	if (point_indices.size() < 10) {
		// very few points - no need to compute AlphaShapeMesh
        return nullptr;
	}

	const std::vector<vec3>& points = cloud->points();

	// the points in the coordinate system of the plane
	std::vector<vec2> pts;
	pts.reserve(point_indices.size());
	for (std::size_t i = 0; i < point_indices.size(); ++i) {
        unsigned int idx = point_indices[i];
		pts.push_back(plane.to_2d(points[idx]));
	}

	// The alpha shape is a part of the Delaunay triangulation of the points: the triangles whose
	// circumcircle is not larger than the alpha shape.
	Delaunay2 dt;
	dt.set_vertices(pts);

	SurfaceMesh* mesh = new SurfaceMesh;

	// the vertex of the mesh that belongs to a point of the triangulation
	std::map<unsigned int, SurfaceMesh::Vertex> vertex_of;

	for (unsigned int t = 0; t < dt.nb_triangles(); ++t) {
		const unsigned int i0 = dt.tri_vertex(t, 0);
		const unsigned int i1 = dt.tri_vertex(t, 1);
		const unsigned int i2 = dt.tri_vertex(t, 2);

		if (circumradius(dt.vertex(i0), dt.vertex(i1), dt.vertex(i2)) > radius)
			continue;

		SurfaceMesh::Vertex tri[3];
		const unsigned int index[3] = {i0, i1, i2};
		for (int j = 0; j < 3; ++j) {
			auto it = vertex_of.find(index[j]);
			if (it == vertex_of.end()) {
				// the 2D point is lifted into the 3D space by the plane
				const SurfaceMesh::Vertex v = mesh->add_vertex(plane.to_3d(dt.vertex(index[j])));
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


}   // namespace easy3d
