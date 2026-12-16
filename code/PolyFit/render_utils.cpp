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


#include "render_utils.h"

#include <cmath>
#include <vector>

#include <easy3d/algo/geometry.h>
#include <easy3d/core/point_cloud.h>
#include <easy3d/core/surface_mesh.h>
#include <easy3d/core/vertex_group.h>
#include <easy3d/fileio/image_io.h>
#include <easy3d/viewer/drawable.h>
#include <easy3d/viewer/opengl.h>

namespace render_utils {

    namespace {

        double cross2(const easy3d::dvec2& a, const easy3d::dvec2& b) {
            return a.x * b.y - a.y * b.x;
        }

        bool point_in_triangle(const easy3d::dvec2& p, const easy3d::dvec2& a, const easy3d::dvec2& b, const easy3d::dvec2& c) {
            const double d1 = cross2(b - a, p - a);
            const double d2 = cross2(c - b, p - b);
            const double d3 = cross2(a - c, p - c);
            return (d1 > 0.0 && d2 > 0.0 && d3 > 0.0) || (d1 < 0.0 && d2 < 0.0 && d3 < 0.0);
        }

        // Divides a planar polygon into triangles (ear clipping). A facet of a PolyFit
        // mesh can be non-convex, so a triangle fan is not enough.
        void triangulate(const std::vector<easy3d::vec3>& points, const easy3d::vec3& normal, std::vector<int>& triangles) {
            const int num = static_cast<int>(points.size());
            if (num < 3)
                return;

            // Use double precision. A facet can have corners that are almost on a line,
            // and float rounding can make a convex corner look reflex after many clips.
            // That stops the ear clipping too early.
            easy3d::dvec3 n(normal.x, normal.y, normal.z);
            const double n_len = length(n);
            if (n_len == 0.0)
                return;
            n /= n_len;

            // a 2D coordinate system on the plane of the polygon
            easy3d::dvec3 axis(0.0, 0.0, 1.0);
            if (std::abs(n.z) > 0.9)
                axis = easy3d::dvec3(1.0, 0.0, 0.0);
            const easy3d::dvec3 u = normalize(cross(axis, n));
            const easy3d::dvec3 w = cross(n, u);

            const easy3d::dvec3 origin(points[0].x, points[0].y, points[0].z);
            std::vector<easy3d::dvec2> p(num);
            for (int i = 0; i < num; ++i) {
                const easy3d::dvec3 point(points[i].x, points[i].y, points[i].z);
                const easy3d::dvec3 d = point - origin;
                p[i] = easy3d::dvec2(dot(d, u), dot(d, w));
            }

            double area = 0.0;
            for (int i = 0; i < num; ++i)
                area += p[i].x * p[(i + 1) % num].y - p[(i + 1) % num].x * p[i].y;

            // the vertices in counter-clockwise order
            std::vector<int> order(num);
            for (int i = 0; i < num; ++i)
                order[i] = (area >= 0.0) ? i : (num - 1 - i);

            int count = num;
            while (count > 3) {
                bool ear = false;
                for (int i = 0; i < count; ++i) {
                    const int i0 = order[(i + count - 1) % count];
                    const int i1 = order[i];
                    const int i2 = order[(i + 1) % count];
                    if (cross2(p[i1] - p[i0], p[i2] - p[i1]) <= 0.0)
                        continue;   // not a convex corner

                    bool inside = false;
                    for (int k = 0; k < count && !inside; ++k) {
                        const int ik = order[k];
                        if (ik == i0 || ik == i1 || ik == i2)
                            continue;
                        if (point_in_triangle(p[ik], p[i0], p[i1], p[i2]))
                            inside = true;
                    }
                    if (inside)
                        continue;

                    triangles.push_back(i0);
                    triangles.push_back(i1);
                    triangles.push_back(i2);
                    order.erase(order.begin() + i);
                    --count;
                    ear = true;
                    break;
                }
                if (ear)
                    continue;

                // A collinear corner has no triangle. Drop it, so a polygon with such
                // corners does not stop the clipping.
                bool removed = false;
                for (int i = 0; i < count; ++i) {
                    const int i0 = order[(i + count - 1) % count];
                    const int i1 = order[i];
                    const int i2 = order[(i + 1) % count];
                    if (cross2(p[i1] - p[i0], p[i2] - p[i1]) == 0.0) {
                        order.erase(order.begin() + i);
                        --count;
                        removed = true;
                        break;
                    }
                }
                if (!removed)
                    break;
            }

            if (count == 3) {
                triangles.push_back(order[0]);
                triangles.push_back(order[1]);
                triangles.push_back(order[2]);
            }
            else {
                // the polygon is not simple: draw it as a fan
                triangles.clear();
                for (int i = 1; i + 1 < num; ++i) {
                    triangles.push_back(0);
                    triangles.push_back(i);
                    triangles.push_back(i + 1);
                }
            }
        }

        // The normal of a polygon, computed with the Newell method. This is correct for
        // non-convex polygons as well.
        easy3d::vec3 polygon_normal(const std::vector<easy3d::vec3>& points) {
            easy3d::vec3 n(0.0, 0.0, 0.0);
            const std::size_t num = points.size();
            for (std::size_t i = 0; i < num; ++i) {
                const easy3d::vec3& a = points[i];
                const easy3d::vec3& b = points[(i + 1) % num];
                n.x += (a.y - b.y) * (a.z + b.z);
                n.y += (a.z - b.z) * (a.x + b.x);
                n.z += (a.x - b.x) * (a.y + b.y);
            }
            const double len = length(n);
            if (len > 0.0)
                n = n / len;
            return n;
        }

    } // namespace


    easy3d::PointCloud* create_point_cloud(easy3d::PointCloud* cloud, bool per_point_color, const easy3d::vec3& default_color) {
        if (!cloud)
            return nullptr;

        easy3d::PointCloud* model = new easy3d::PointCloud();
        model->set_name("point cloud");
        const std::vector<easy3d::vec3>& points = cloud->points();
        for (const auto& p : points)
            model->add_vertex(p);

        // all the points
        easy3d::PointsDrawable* point_set = model->add_points_drawable("point_set");
        point_set->update_vertex_buffer(model->points());
        point_set->set_default_color(default_color);
        auto colors = cloud->get_vertex_property<easy3d::vec3>("v:color");
        if (per_point_color && colors) {
            point_set->update_color_buffer(colors.vector());
            point_set->set_per_vertex_color(true);
        }

        // the points of the vertex groups, with the color of their group
        std::vector<easy3d::vec3> group_points, group_colors;
        for (auto g : easy3d::vertex_groups(cloud)) {
            const easy3d::vec3 color = g->color();
            for (unsigned int idx : *g) {
                if (idx >= points.size())
                    continue;
                group_points.push_back(points[idx]);
                group_colors.push_back(color);
            }
        }
        if (!group_points.empty()) {
            easy3d::PointsDrawable* segments = model->add_points_drawable("segments");
            segments->update_vertex_buffer(group_points);
            segments->update_color_buffer(group_colors);
            segments->set_per_vertex_color(true);
            segments->set_default_color(default_color);
        }

        return model;
    }


    easy3d::SurfaceMesh* create_surface_mesh(const easy3d::SurfaceMesh* mesh, bool per_face_color,
                                             const easy3d::vec3& surface_color,
                                             const easy3d::vec3& sharp_edge_color) {
        if (!mesh)
            return nullptr;

        easy3d::SurfaceMesh* model = new easy3d::SurfaceMesh();
        model->set_name("mesh");

        // the vertices are only used for the bounding box of the model
        for (auto v : mesh->vertices())
            model->add_vertex(mesh->position(v));

        // A mesh without face colors is drawn with the surface color.
        auto facet_color = mesh->get_face_property<easy3d::vec3>("f:color");
        if (!facet_color)
            facet_color = mesh->get_face_property<easy3d::vec3>("color");
        const bool has_facet_color = per_face_color && facet_color;

        // the surface: triangles with a normal and a color for each vertex
        std::vector<easy3d::vec3> vertices, normals, colors;
        for (auto f : mesh->faces()) {
            const std::vector<easy3d::vec3> points = easy3d::geom::facet_polygon(mesh, f);
            if (points.size() < 3)
                continue;

            const easy3d::vec3 n = polygon_normal(points);
            std::vector<int> triangles;
            triangulate(points, n, triangles);

            const easy3d::vec3 color = has_facet_color ? facet_color[f] : surface_color;
            const easy3d::vec3 normal = n;

            for (std::size_t i = 0; i + 2 < triangles.size(); i += 3) {
                for (int k = 0; k < 3; ++k) {
                    vertices.push_back(points[triangles[i + k]]);
                    normals.push_back(normal);
                    colors.push_back(color);
                }
            }
        }

        if (!vertices.empty()) {
            easy3d::TrianglesDrawable* surface = model->add_triangles_drawable("surface");
            surface->update_vertex_buffer(vertices);
            surface->update_normal_buffer(normals);
            surface->update_color_buffer(colors);
            surface->set_per_vertex_color(true);
            surface->set_default_color(surface_color);
            surface->set_phong_shading(false);
        }

        // Which edges to draw:
        //   (1) a PolyFit model marks its sharp edges, so draw those and the border edges;
        //   (2) another model has no such mark: a triangle mesh draws its border and crease edges;
        //   (3) another model has no such mark and is not a triangle mesh: draw every edge.
        auto sharp_property = mesh->get_halfedge_property<bool>("e:SharpEdge");
        if (!sharp_property)
            sharp_property = mesh->get_halfedge_property<bool>("SharpEdge");
        std::vector<easy3d::vec3> edge_points;
        if (sharp_property) { // case (1)
            for (auto e : mesh->edges()) {
                const easy3d::SurfaceMesh::Halfedge h0 = mesh->halfedge(e, 0);
                const easy3d::SurfaceMesh::Halfedge h1 = mesh->halfedge(e, 1);
                const bool sharp = sharp_property[h0] || sharp_property[h1];
                const bool border = mesh->is_border(h0) || mesh->is_border(h1);
                if (sharp || border) {
                    edge_points.push_back(mesh->position(mesh->source(h0)));
                    edge_points.push_back(mesh->position(mesh->target(h0)));
                }
            }
        }
        else {
            if (mesh->is_triangle_mesh()) { // case (2)
                // One normal per face: each face is tested at up to three edges. A face with no
                // area has no usable normal, so its edges always count as sharp.
                std::vector<easy3d::vec3> face_normals(mesh->faces_size());
                for (auto f : mesh->faces()) {
                    if (!mesh->is_degenerate(f))
                        face_normals[f.idx()] = mesh->compute_face_normal(f);
                }
                const float cos_threshold = 0.99985f;   // about 1 degree of bend
                for (const auto &e : mesh->edges()) {
                    const easy3d::SurfaceMesh::Halfedge h0 = mesh->halfedge(e, 0);
                    const easy3d::SurfaceMesh::Halfedge h1 = mesh->halfedge(e, 1);
                    const bool border = mesh->is_border(h0) || mesh->is_border(h1);
                    const easy3d::SurfaceMesh::Face f0 = mesh->face(h0);
                    const easy3d::SurfaceMesh::Face f1 = mesh->face(h1);
                    const bool sharp = (!border) &&
                        (mesh->is_degenerate(f0) || mesh->is_degenerate(f1) ||
                         dot(face_normals[f0.idx()], face_normals[f1.idx()]) < cos_threshold);
                    if (border || sharp) {
                        edge_points.push_back(mesh->position(mesh->source(h0)));
                        edge_points.push_back(mesh->position(mesh->target(h0)));
                    }
                }
            }
            else { // case (3)
                for (const auto& e : mesh->edges()) {
                    edge_points.push_back(mesh->position( mesh->vertex(e, 0)));
                    edge_points.push_back(mesh->position( mesh->vertex(e, 1)));
                }
            }
        }
        if (!edge_points.empty()) {
            easy3d::LinesDrawable* edges = model->add_lines_drawable("sharp_edges");
            edges->update_vertex_buffer(edge_points);
            edges->set_per_vertex_color(false);
            edges->set_default_color(sharp_edge_color);
        }

        return model;
    }


    bool save_framebuffer(const std::string& file_name, int x, int y, int width, int height) {
        if (width <= 0 || height <= 0)
            return false;

        std::vector<unsigned char> pixels(static_cast<std::size_t>(width) * height * 3);
        glPixelStorei(GL_PACK_ALIGNMENT, 1);
        glReadBuffer(GL_BACK);
        glReadPixels(x, y, width, height, GL_RGB, GL_UNSIGNED_BYTE, pixels.data());

        // The rows of the framebuffer start at the bottom, so the image is flipped. The
        // format of the file is chosen by its extension (e.g., .png or .bmp).
        return easy3d::ImageIO::save(file_name, pixels, width, height, 3, true);
    }

} // namespace render_utils
