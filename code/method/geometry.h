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

#ifndef _METHOD_GEOMETRY_H_
#define _METHOD_GEOMETRY_H_


#include <easy3d/core/surface_mesh.h>
#include <easy3d/core/types.h>

#include <algorithm>
#include <cmath>
#include <vector>


// The geometric functions of the method, computed on an easy3d::SurfaceMesh.
namespace Geom {

    typedef std::vector<easy3d::vec2> Polygon2d;
    typedef std::vector<easy3d::vec3> Polygon3d;


    inline double triangle_area(const easy3d::vec3& p0, const easy3d::vec3& p1, const easy3d::vec3& p2) {
        return 0.5 * easy3d::length(easy3d::cross(p1 - p0, p2 - p0));
    }


    // the vertices of a face, in order
    inline std::vector<easy3d::SurfaceMesh::Vertex> face_vertices(const easy3d::SurfaceMesh* mesh, easy3d::SurfaceMesh::Face f) {
        std::vector<easy3d::SurfaceMesh::Vertex> vertices;
        for (auto v : mesh->vertices(f))
            vertices.push_back(v);
        return vertices;
    }


    inline Polygon3d facet_polygon(const easy3d::SurfaceMesh* mesh, easy3d::SurfaceMesh::Face f) {
        Polygon3d polygon;
        for (auto v : mesh->vertices(f))
            polygon.push_back(mesh->position(v));
        return polygon;
    }


    // the plane of a face, defined by its first three vertices
    inline easy3d::Plane3 facet_plane(const easy3d::SurfaceMesh* mesh, easy3d::SurfaceMesh::Face f) {
        const std::vector<easy3d::SurfaceMesh::Vertex> vertices = face_vertices(mesh, f);
        if (vertices.size() < 3)
            return easy3d::Plane3(0.0, 0.0, 1.0, 0.0);
        return easy3d::Plane3(mesh->position(vertices[0]), mesh->position(vertices[1]), mesh->position(vertices[2]));
    }


    inline easy3d::vec3 facet_normal(const easy3d::SurfaceMesh* mesh, easy3d::SurfaceMesh::Face f) {
        const std::vector<easy3d::SurfaceMesh::Vertex> vertices = face_vertices(mesh, f);
        if (vertices.size() < 3)
            return easy3d::vec3(0.0f, 0.0f, 1.0f);

        // the sum of the cross products of the edges, as in the original implementation
        easy3d::vec3 result(0.0f, 0.0f, 0.0f);
        const easy3d::vec3& p0 = mesh->position(vertices[0]);
        for (std::size_t i = 1; i + 1 < vertices.size(); ++i) {
            const easy3d::vec3& p1 = mesh->position(vertices[i]);
            const easy3d::vec3& p2 = mesh->position(vertices[i + 1]);
            result += easy3d::cross(p1 - p0, p2 - p0);
        }
        return easy3d::normalize(result);
    }


    // the area of a face: the sum of the areas of the triangles that start at its first vertex
    inline double facet_area(const easy3d::SurfaceMesh* mesh, easy3d::SurfaceMesh::Face f) {
        const std::vector<easy3d::SurfaceMesh::Vertex> vertices = face_vertices(mesh, f);
        if (vertices.size() < 3)
            return 0.0;

        double result = 0.0;
        const easy3d::vec3& p0 = mesh->position(vertices[0]);
        for (std::size_t i = 1; i + 1 < vertices.size(); ++i)
            result += triangle_area(p0, mesh->position(vertices[i]), mesh->position(vertices[i + 1]));
        return result;
    }


    // the 2D coordinates of a point, in the coordinate system (orig, base1, base2)
    inline easy3d::vec2 to_2d(const easy3d::vec3& orig, const easy3d::vec3& base1, const easy3d::vec3& base2, const easy3d::vec3& p) {
        const easy3d::vec3 vec = p - orig;
        return easy3d::vec2(easy3d::dot(vec, base1), easy3d::dot(vec, base2));
    }


    inline Polygon2d to_2d(const easy3d::vec3& orig, const easy3d::vec3& base1, const easy3d::vec3& base2, const Polygon3d& polygon) {
        Polygon2d result;
        result.reserve(polygon.size());
        for (const auto& p : polygon)
            result.push_back(to_2d(orig, base1, base2, p));
        return result;
    }


    // the test of the original implementation (a ray to the right of the point)
    inline bool point_is_in_polygon(const Polygon2d& polygon, const easy3d::vec2& p) {
        bool inside = false;
        const std::size_t n = polygon.size();
        for (std::size_t i = 0, j = n - 1; i < n; j = i, ++i) {
            const easy3d::vec2& u0 = polygon[i];
            const easy3d::vec2& u1 = polygon[j];  // current edge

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


    // the color of two colors, weighted by w1 and w2
    inline easy3d::vec3 fused_color(const easy3d::vec3& c1, float w1, const easy3d::vec3& c2, float w2) {
        const float sum = w1 + w2;
        if (sum == 0.0f)
            return c1;
        return (c1 * w1 + c2 * w2) / sum;
    }


    inline float distance2(const easy3d::vec3& a, const easy3d::vec3& b) {
        return easy3d::dot(a - b, a - b);
    }


    // A point on a plane. The point() of easy3d::GenericPlane compares the signed coefficients to
    // choose the coefficient to divide by, so for a plane such as -z + 5 = 0 it divides by a zero
    // coefficient and gives an infinite or a not-a-number point. This version divides by the
    // coefficient of the normal with the largest absolute value.
    inline easy3d::vec3 plane_point(const easy3d::Plane3& plane) {
        const float coeff[3] = {plane.a(), plane.b(), plane.c()};
        int idx = 0;
        for (int i = 1; i < 3; ++i) {
            if (std::abs(coeff[i]) > std::abs(coeff[idx]))
                idx = i;
        }

        easy3d::vec3 p(0.0f, 0.0f, 0.0f);
        const float value = -plane.d() / coeff[idx];
        if (idx == 0)
            p.x = value;
        else if (idx == 1)
            p.y = value;
        else
            p.z = value;
        return p;
    }


    // The single point shared by three planes. Returns false if there is no such point: two planes
    // are parallel, or the three planes share a line (or a plane).
    inline bool plane_plane_plane_intersection(const easy3d::Plane3& plane1,
                                               const easy3d::Plane3& plane2,
                                               const easy3d::Plane3& plane3,
                                               easy3d::vec3& p) {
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

        // The determinant of the normals tells if the normals are independent. The test is
        // relative to the lengths of the normals, so the scale of the coefficients does not
        // change the answer.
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
        p = easy3d::vec3(x, y, z);
        return true;
    }


    // The indices of the points on the convex hull, in counter-clockwise order, starting at the
    // point with the smallest x (and then the smallest y). Points that are not corners of the hull
    // and points inside the hull are not in the result.
    inline std::vector<int> convex_hull_2d(const std::vector<easy3d::vec2>& points) {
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
            const easy3d::vec2& pa = points[a];
            const easy3d::vec2& pb = points[b];
            const easy3d::vec2& pc = points[c];
            return (static_cast<double>(pb.x) - pa.x) * (static_cast<double>(pc.y) - pa.y) -
                   (static_cast<double>(pb.y) - pa.y) * (static_cast<double>(pc.x) - pa.x);
        };

        // Andrew's monotone chain: the lower hull from the leftmost point to the rightmost one, and
        // then the upper hull back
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

} // namespace Geom


#endif // _METHOD_GEOMETRY_H_
