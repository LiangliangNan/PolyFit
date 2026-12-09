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

#include "render_utils.h"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <vector>

#include <easy3d/core/point_cloud.h>
#include <easy3d/core/surface_mesh.h>
#include <easy3d/viewer/drawable.h>
#include <easy3d/viewer/opengl.h>

#include <basic/color.h>
#include <model/map.h>
#include <model/map_attributes.h>
#include <model/point_set.h>
#include <model/vertex_group.h>

namespace render_utils {

    namespace {

        easy3d::vec3 to_easy3d(const Color& c) {
            return easy3d::vec3(c.r(), c.g(), c.b());
        }

        easy3d::vec3 to_easy3d(const vec3& p) {
            return easy3d::vec3(p.x, p.y, p.z);
        }

        double cross2(const vec2& a, const vec2& b) {
            return a.x * b.y - a.y * b.x;
        }

        bool point_in_triangle(const vec2& p, const vec2& a, const vec2& b, const vec2& c) {
            const double d1 = cross2(b - a, p - a);
            const double d2 = cross2(c - b, p - b);
            const double d3 = cross2(a - c, p - c);
            return (d1 > 0.0 && d2 > 0.0 && d3 > 0.0) || (d1 < 0.0 && d2 < 0.0 && d3 < 0.0);
        }

        // Divides a planar polygon into triangles (ear clipping). A facet of a PolyFit
        // mesh can be non-convex, so a triangle fan is not enough.
        void triangulate(const std::vector<vec3>& points, const vec3& normal, std::vector<int>& triangles) {
            const int num = static_cast<int>(points.size());
            if (num < 3)
                return;

            // a 2D coordinate system on the plane of the polygon
            vec3 axis(0.0, 0.0, 1.0);
            if (std::abs(normal.z) > 0.9)
                axis = vec3(1.0, 0.0, 0.0);
            const vec3 u = normalize(cross(axis, normal));
            const vec3 w = cross(normal, u);

            std::vector<vec2> p(num);
            for (int i = 0; i < num; ++i) {
                const vec3 d = points[i] - points[0];
                p[i] = vec2(dot(d, u), dot(d, w));
            }

            double area = 0.0;
            for (int i = 0; i < num; ++i)
                area += p[i].x * p[(i + 1) % num].y - p[(i + 1) % num].x * p[i].y;

            // the vertices in counter-clockwise order
            std::vector<int> order(num);
            for (int i = 0; i < num; ++i)
                order[i] = (area >= 0.0) ? i : (num - 1 - i);

            int count = num;
            int guard = 0;
            while (count > 3 && guard++ < 2 * num) {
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
                if (!ear)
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
        vec3 polygon_normal(const std::vector<vec3>& points) {
            vec3 n(0.0, 0.0, 0.0);
            const std::size_t num = points.size();
            for (std::size_t i = 0; i < num; ++i) {
                const vec3& a = points[i];
                const vec3& b = points[(i + 1) % num];
                n.x += (a.y - b.y) * (a.z + b.z);
                n.y += (a.z - b.z) * (a.x + b.x);
                n.z += (a.x - b.x) * (a.y + b.y);
            }
            const double len = length(n);
            if (len > 0.0)
                n = n / len;
            return n;
        }

        std::vector<vec3> facet_points(const Map::Facet* f) {
            std::vector<vec3> points;
            const Map::Halfedge* h = f->halfedge();
            do {
                points.push_back(h->vertex()->point());
                h = h->next();
            } while (h != f->halfedge());
            return points;
        }

    } // namespace


    easy3d::PointCloud* create_point_cloud(PointSet* pset, bool per_point_color, const easy3d::vec3& default_color) {
        if (!pset)
            return nullptr;

        easy3d::PointCloud* cloud = new easy3d::PointCloud();
        cloud->set_name("point cloud");
        const std::vector<vec3>& points = pset->points();
        for (const auto& p : points)
            cloud->add_vertex(to_easy3d(p));

        // all the points
        easy3d::PointsDrawable* point_set = cloud->add_points_drawable("point_set");
        point_set->update_vertex_buffer(cloud->points());
        point_set->set_default_color(default_color);
        if (per_point_color && pset->has_colors()) {
            std::vector<easy3d::vec3> colors;
            colors.reserve(points.size());
            for (const auto& c : pset->colors())
                colors.push_back(to_easy3d(c));
            point_set->update_color_buffer(colors);
            point_set->set_per_vertex_color(true);
        }

        // the points of the vertex groups, with the color of their group
        std::vector<easy3d::vec3> group_points, group_colors;
        for (auto g : pset->groups()) {
            const easy3d::vec3 color = to_easy3d(g->color());
            for (unsigned int idx : *g) {
                if (idx >= points.size())
                    continue;
                group_points.push_back(to_easy3d(points[idx]));
                group_colors.push_back(color);
            }
        }
        if (!group_points.empty()) {
            easy3d::PointsDrawable* segments = cloud->add_points_drawable("segments");
            segments->update_vertex_buffer(group_points);
            segments->update_color_buffer(group_colors);
            segments->set_per_vertex_color(true);
            segments->set_default_color(default_color);
        }

        return cloud;
    }


    easy3d::SurfaceMesh* create_surface_mesh(Map* mesh, bool per_face_color,
                                             const easy3d::vec3& surface_color,
                                             const easy3d::vec3& sharp_edge_color) {
        if (!mesh)
            return nullptr;

        easy3d::SurfaceMesh* model = new easy3d::SurfaceMesh();
        model->set_name("mesh");

        // the vertices are only used for the bounding box of the model
        for (auto v = mesh->vertices_begin(); v != mesh->vertices_end(); ++v)
            model->add_vertex(to_easy3d(v->point()));

        // NOTE: bind_if_defined() does not create the attribute, so a mesh without
        //       facet colors is drawn with the surface color.
        MapFacetAttribute<Color> facet_color(mesh);
        const bool has_facet_color = per_face_color && facet_color.bind_if_defined(mesh, "color");

        // the surface: triangles with a normal and a color for each vertex
        std::vector<easy3d::vec3> vertices, normals, colors;
        FOR_EACH_FACET(Map, mesh, it) {
            const std::vector<vec3> points = facet_points(&(*it));
            if (points.size() < 3)
                continue;

            const vec3 n = polygon_normal(points);
            std::vector<int> triangles;
            triangulate(points, n, triangles);

            const easy3d::vec3 color = has_facet_color ? to_easy3d(facet_color[it]) : surface_color;
            const easy3d::vec3 normal = to_easy3d(n);

            for (std::size_t i = 0; i + 2 < triangles.size(); i += 3) {
                for (int k = 0; k < 3; ++k) {
                    vertices.push_back(to_easy3d(points[triangles[i + k]]));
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

        // the sharp edges and the border edges
        MapHalfedgeAttribute<bool> edge_is_sharp(mesh);
        const bool has_sharp_edges = edge_is_sharp.bind_if_defined(mesh, "SharpEdge");

        std::vector<easy3d::vec3> edge_points;
        FOR_EACH_EDGE_CONST(Map, mesh, it) {
            if ((has_sharp_edges && edge_is_sharp[it]) || it->is_border_edge()) {
                edge_points.push_back(to_easy3d(it->vertex()->point()));
                edge_points.push_back(to_easy3d(it->opposite()->vertex()->point()));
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

        std::FILE* file = std::fopen(file_name.c_str(), "wb");
        if (!file) {
            std::cerr << "failed opening the file '" << file_name << "'" << std::endl;
            return false;
        }

        // a 24-bit BMP image. The rows are stored from the bottom to the top, which is
        // also the order of the OpenGL framebuffer.
        const int row_size = (width * 3 + 3) & ~3;
        const unsigned int image_size = row_size * height;
        const unsigned int file_size = 54 + image_size;

        unsigned char header[54] = {0};
        header[0] = 'B'; header[1] = 'M';
        std::memcpy(header + 2, &file_size, 4);
        const unsigned int offset = 54;
        std::memcpy(header + 10, &offset, 4);
        const unsigned int header_size = 40;
        std::memcpy(header + 14, &header_size, 4);
        std::memcpy(header + 18, &width, 4);
        std::memcpy(header + 22, &height, 4);
        const unsigned short planes = 1;
        std::memcpy(header + 26, &planes, 2);
        const unsigned short bits = 24;
        std::memcpy(header + 28, &bits, 2);
        std::memcpy(header + 34, &image_size, 4);

        std::fwrite(header, 1, 54, file);

        std::vector<unsigned char> row(row_size, 0);
        for (int line = 0; line < height; ++line) {
            const unsigned char* src = pixels.data() + static_cast<std::size_t>(line) * width * 3;
            for (int column = 0; column < width; ++column) {
                row[column * 3 + 0] = src[column * 3 + 2];    // blue
                row[column * 3 + 1] = src[column * 3 + 1];    // green
                row[column * 3 + 2] = src[column * 3 + 0];    // red
            }
            std::fwrite(row.data(), 1, row_size, file);
        }

        std::fclose(file);
        return true;
    }

} // namespace render_utils
