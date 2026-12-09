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

} // namespace Geom


#endif // _METHOD_GEOMETRY_H_
