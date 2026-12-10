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

#ifndef EASY3D_ALGO_GEOMETRY_H
#define EASY3D_ALGO_GEOMETRY_H


#include <easy3d/core/surface_mesh.h>
#include <easy3d/core/types.h>

#include <algorithm>
#include <cmath>
#include <vector>


namespace easy3d {

    namespace geom {

        /** @brief The vertices of a planar polygon, in 2D. */
        typedef std::vector<vec2> Polygon2d;

        /** @brief The vertices of a planar polygon, in 3D. */
        typedef std::vector<vec3> Polygon3d;


        /**
         * @brief Returns the vertices of a face, in order.
         * @param mesh The mesh.
         * @param f The face.
         * @return The vertices of 'f', in the order of the face.
         */
        inline std::vector<SurfaceMesh::Vertex> face_vertices(const SurfaceMesh* mesh, SurfaceMesh::Face f) {
            std::vector<SurfaceMesh::Vertex> vertices;
            for (auto v : mesh->vertices(f))
                vertices.push_back(v);
            return vertices;
        }


        /**
         * @brief Returns the positions of the vertices of a face, in order.
         * @param mesh The mesh.
         * @param f The face.
         * @return The vertices of 'f' as a 3D polygon.
         */
        inline Polygon3d facet_polygon(const SurfaceMesh* mesh, SurfaceMesh::Face f) {
            Polygon3d polygon;
            for (auto v : mesh->vertices(f))
                polygon.push_back(mesh->position(v));
            return polygon;
        }


        /**
         * @brief Returns the plane of a face, defined by its first three vertices.
         * @param mesh The mesh.
         * @param f The face.
         * @return The plane of 'f'. A face with fewer than three vertices gives the plane z = 0.
         */
        inline Plane3 facet_plane(const SurfaceMesh* mesh, SurfaceMesh::Face f) {
            const std::vector<SurfaceMesh::Vertex> vertices = face_vertices(mesh, f);
            if (vertices.size() < 3)
                return Plane3(0.0, 0.0, 1.0, 0.0);
            return Plane3(mesh->position(vertices[0]), mesh->position(vertices[1]), mesh->position(vertices[2]));
        }


        /**
         * @brief Returns the normal of a face: the normalized sum of the cross products of the
         *      edges that start at its first vertex.
         * @details This is the method of the original implementation. It is correct for
         *      non-convex faces as well.
         * @param mesh The mesh.
         * @param f The face.
         * @return The unit normal of 'f'. A face with fewer than three vertices gives (0, 0, 1).
         */
        inline vec3 facet_normal(const SurfaceMesh* mesh, SurfaceMesh::Face f) {
            const std::vector<SurfaceMesh::Vertex> vertices = face_vertices(mesh, f);
            if (vertices.size() < 3)
                return vec3(0.0f, 0.0f, 1.0f);

            vec3 result(0.0f, 0.0f, 0.0f);
            const vec3& p0 = mesh->position(vertices[0]);
            for (std::size_t i = 1; i + 1 < vertices.size(); ++i) {
                const vec3& p1 = mesh->position(vertices[i]);
                const vec3& p2 = mesh->position(vertices[i + 1]);
                result += cross(p1 - p0, p2 - p0);
            }
            return normalize(result);
        }


        /**
         * @brief Returns the area of a face: the sum of the areas of the triangles that start at
         *      its first vertex.
         * @details The sum is in double precision, as in the original implementation.
         * @param mesh The mesh.
         * @param f The face.
         * @return The area of 'f'. A face with fewer than three vertices has no area.
         */
        inline double facet_area(const SurfaceMesh* mesh, SurfaceMesh::Face f) {
            const std::vector<SurfaceMesh::Vertex> vertices = face_vertices(mesh, f);
            if (vertices.size() < 3)
                return 0.0;

            double result = 0.0;
            const vec3& p0 = mesh->position(vertices[0]);
            for (std::size_t i = 1; i + 1 < vertices.size(); ++i) {
                const vec3& p1 = mesh->position(vertices[i]);
                const vec3& p2 = mesh->position(vertices[i + 1]);
                result += 0.5 * length(cross(p1 - p0, p2 - p0));
            }
            return result;
        }


        /**
         * @brief Returns the coordinates of a point in the 2D system (orig, base1, base2).
         * @param orig The origin of the 2D system.
         * @param base1 The first axis of the 2D system.
         * @param base2 The second axis of the 2D system.
         * @param p The point.
         * @return The coordinates of 'p' in the 2D system.
         */
        inline vec2 to_2d(const vec3& orig, const vec3& base1, const vec3& base2, const vec3& p) {
            const vec3 vec = p - orig;
            return vec2(dot(vec, base1), dot(vec, base2));
        }


        /**
         * @brief Returns the coordinates of the points of a polygon in the 2D system
         *      (orig, base1, base2).
         * @param orig The origin of the 2D system.
         * @param base1 The first axis of the 2D system.
         * @param base2 The second axis of the 2D system.
         * @param polygon The polygon.
         * @return The coordinates of the points of 'polygon', in 2D.
         */
        inline Polygon2d to_2d(const vec3& orig, const vec3& base1, const vec3& base2, const Polygon3d& polygon) {
            Polygon2d result;
            result.reserve(polygon.size());
            for (const auto& p : polygon)
                result.push_back(to_2d(orig, base1, base2, p));
            return result;
        }


        /**
         * @brief Tells if a point is inside a polygon.
         * @details The test is the one of the original implementation: a ray to the right of the
         *      point. A point on an edge is not defined as inside or outside.
         * @param polygon The polygon, in 2D.
         * @param p The point.
         * @return True if 'p' is inside 'polygon'.
         */
        inline bool point_is_in_polygon(const Polygon2d& polygon, const vec2& p) {
            bool inside = false;
            const std::size_t n = polygon.size();
            for (std::size_t i = 0, j = n - 1; i < n; j = i, ++i) {
                const vec2& u0 = polygon[i];
                const vec2& u1 = polygon[j];  // the current edge

                if (((u0.y <= p.y) && (p.y < u1.y)) ||  // u1 is above the ray, u0 is on or below the ray
                    ((u1.y <= p.y) && (p.y < u0.y)))    // u0 is above the ray, u1 is on or below the ray
                {
                    // the x coordinate of the intersection of the edge with the ray
                    const double x = u0.x + (p.y - u0.y) * (u1.x - u0.x) / (u1.y - u0.y);
                    if (x > p.x)
                        inside = !inside;
                }
            }
            return inside;
        }


        /**
         * @brief Returns the color between two colors, weighted by their sizes.
         * @param c1 The first color.
         * @param w1 The weight of the first color.
         * @param c2 The second color.
         * @param w2 The weight of the second color.
         * @return The weighted color. If the sum of the weights is zero, the result is 'c1'.
         */
        inline vec3 fused_color(const vec3& c1, float w1, const vec3& c2, float w2) {
            const float sum = w1 + w2;
            if (sum == 0.0f)
                return c1;
            return (c1 * w1 + c2 * w2) / sum;
        }


        /**
         * @brief Returns the squared distance between two points.
         * @param a The first point.
         * @param b The second point.
         * @return The squared distance between 'a' and 'b'.
         */
        inline float distance2(const vec3& a, const vec3& b) {
            return dot(a - b, a - b);
        }


        /**
         * @brief Returns a point on a plane.
         * @details The point() of GenericPlane compares the signed coefficients to choose the
         *      coefficient to divide by, so for a plane such as -z + 5 = 0 it divides by a zero
         *      coefficient and gives an infinite or a not-a-number point. This version divides by
         *      the coefficient of the normal with the largest absolute value.
         * @param plane The plane. Its normal must not be null.
         * @return A point on 'plane'.
         */
        inline vec3 plane_point(const Plane3& plane) {
            const float coeff[3] = {plane.a(), plane.b(), plane.c()};
            int idx = 0;
            for (int i = 1; i < 3; ++i) {
                if (std::abs(coeff[i]) > std::abs(coeff[idx]))
                    idx = i;
            }

            vec3 p(0.0f, 0.0f, 0.0f);
            const float value = -plane.d() / coeff[idx];
            if (idx == 0)
                p.x = value;
            else if (idx == 1)
                p.y = value;
            else
                p.z = value;
            return p;
        }


        /**
         * @brief Returns the single point that three planes share.
         * @details The test of the independence of the normals is relative to their lengths, so
         *      the scale of the coefficients does not change the answer.
         * @param plane1 The first plane.
         * @param plane2 The second plane.
         * @param plane3 The third plane.
         * @param p The shared point, when the function returns true.
         * @return False if there is no such point: two planes are parallel, or the three planes
         *      share a line (or a plane).
         */
        inline bool plane_plane_plane_intersection(const Plane3& plane1, const Plane3& plane2,
                                                   const Plane3& plane3, vec3& p) {
            const double n1[3] = {plane1.a(), plane1.b(), plane1.c()};
            const double n2[3] = {plane2.a(), plane2.b(), plane2.c()};
            const double n3[3] = {plane3.a(), plane3.b(), plane3.c()};
            const double d1 = plane1.d();
            const double d2 = plane2.d();
            const double d3 = plane3.d();

            // the cross products of the normals
            const double c23[3] = {n2[1] * n3[2] - n2[2] * n3[1], n2[2] * n3[0] - n2[0] * n3[2], n2[0] * n3[1] - n2[1] * n3[0]};
            const double c31[3] = {n3[1] * n1[2] - n3[2] * n1[1], n3[2] * n1[0] - n3[0] * n1[2], n3[0] * n1[1] - n3[1] * n1[0]};
            const double c12[3] = {n1[1] * n2[2] - n1[2] * n2[1], n1[2] * n2[0] - n1[0] * n2[2], n1[0] * n2[1] - n1[1] * n2[0]};

            // The determinant of the normals tells if the normals are independent.
            const double det = n1[0] * c23[0] + n1[1] * c23[1] + n1[2] * c23[2];
            const double lengths =
                std::sqrt(n1[0] * n1[0] + n1[1] * n1[1] + n1[2] * n1[2]) *
                std::sqrt(n2[0] * n2[0] + n2[1] * n2[1] + n2[2] * n2[2]) *
                std::sqrt(n3[0] * n3[0] + n3[1] * n3[1] + n3[2] * n3[2]);
            if (lengths == 0.0 || std::abs(det) <= 1e-12 * lengths)
                return false;

            // Cramer's rule: n * x = -d, so x = -(d1 * (n2 x n3) + d2 * (n3 x n1) + d3 * (n1 x n2)) / det
            const double x = -(d1 * c23[0] + d2 * c31[0] + d3 * c12[0]) / det;
            const double y = -(d1 * c23[1] + d2 * c31[1] + d3 * c12[1]) / det;
            const double z = -(d1 * c23[2] + d2 * c31[2] + d3 * c12[2]) / det;
            p = vec3(x, y, z);
            return true;
        }


        /**
         * @brief Returns the convex hull of a set of 2D points.
         * @details The implementation is Andrew's monotone chain.
         * @param points The points.
         * @return The indices of the points on the hull, in counter-clockwise order, starting at
         *      the point with the smallest x (and then the smallest y). Points that are not
         *      corners of the hull, and points inside the hull, are not in the result. The result
         *      is empty if there are fewer than three points.
         */
        inline std::vector<int> convex_hull_2d(const std::vector<vec2>& points) {
            std::vector<int> hull;
            const std::size_t n = points.size();
            if (n < 3)
                return hull;

            std::vector<int> order(n);
            for (std::size_t i = 0; i < n; ++i)
                order[i] = static_cast<int>(i);
            std::sort(order.begin(), order.end(), [&points](int i, int j) {
                return (points[i].x < points[j].x) || (points[i].x == points[j].x && points[i].y < points[j].y);
            });

            // positive for a left turn at 'b'
            auto cross = [&points](int a, int b, int c) {
                const vec2& pa = points[a];
                const vec2& pb = points[b];
                const vec2& pc = points[c];
                return (static_cast<double>(pb.x) - pa.x) * (static_cast<double>(pc.y) - pa.y) -
                       (static_cast<double>(pb.y) - pa.y) * (static_cast<double>(pc.x) - pa.x);
            };

            // the lower hull from the leftmost point to the rightmost one, and then the upper hull back
            for (int pass = 0; pass < 2; ++pass) {
                const std::size_t start = hull.size();
                for (std::size_t k = 0; k < n; ++k) {
                    const int i = (pass == 0) ? order[k] : order[n - 1 - k];
                    while (hull.size() >= start + 2 && cross(hull[hull.size() - 2], hull[hull.size() - 1], i) <= 0.0)
                        hull.pop_back();
                    hull.push_back(i);
                }
                // the last point of a chain is the first point of the other chain
                hull.pop_back();
            }
            return hull;
        }

    } // namespace geom

} // namespace easy3d


#endif // EASY3D_ALGO_GEOMETRY_H
