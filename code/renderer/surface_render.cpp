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

#include <renderer/surface_render.h>
#include <renderer/opengl_info.h>
#include <basic/logger.h>
#include <basic/canvas.h>
// these two are here for cylinders
#include <model/map_geometry.h>
#include <math/quaternion.h>

#include <cmath>
#include <vector>

/* this is how we can safely include GLU */
#if defined(__APPLE__) && defined(__MACH__)
#   include <OpenGL/glu.h>
#else
#ifdef WIN32
#    include <windows.h>
#endif
#    include <GL/glu.h>
#endif

static GLUquadric* g_quadric = 0;

namespace {

    double cross2(const vec2& a, const vec2& b) {
        return a.x * b.y - a.y * b.x;
    }

    bool point_in_triangle(const vec2& p, const vec2& a, const vec2& b, const vec2& c) {
        const double d1 = cross2(b - a, p - a);
        const double d2 = cross2(c - b, p - b);
        const double d3 = cross2(a - c, p - c);
        return (d1 > 0.0 && d2 > 0.0 && d3 > 0.0) || (d1 < 0.0 && d2 < 0.0 && d3 < 0.0);
    }

    // Divides a planar polygon into triangles (ear clipping). GL_POLYGON needs a convex
    // polygon, so a non-convex polygon is drawn as triangles.
    void triangulate(const std::vector<vec3>& points, const vec3& normal, std::vector<int>& triangles) {
        const int num = static_cast<int>(points.size());
        if (num < 3)
            return;

        // a 2D system on the plane of the polygon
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

} // namespace

SurfaceRender::SurfaceRender(Canvas* cvs) 
	: canvas_(cvs)
{
	per_face_color_ = true;

	surface_style_.visible = true;
	surface_style_.color = Color(1.0f, 1.0f, 0.0f, 1.0f);

	mesh_style_.visible = false;
	mesh_style_.color = Color(0.8f, 0.35f, 0.0f, 1.0f);
	mesh_style_.width = 1;

	sharp_edge_style_.visible = true;
	sharp_edge_style_.color = Color(0.8f, 0.35f, 0.0f, 1.0f);
	sharp_edge_style_.width = 1;

	if (g_quadric == 0)
		g_quadric = gluNewQuadric();
}


SurfaceRender::~SurfaceRender() {
	if (g_quadric)
		gluDeleteQuadric(g_quadric);
}


void SurfaceRender::draw(Map* mesh, bool interacting) {
	if (surface_style_.visible) {
		if (mesh_style_.visible) {
			glEnable(GL_POLYGON_OFFSET_FILL);
			glPolygonOffset(0.5f, -0.0001f);
		}

		draw_surface(mesh);

		if (mesh_style_.visible)
			glDisable(GL_POLYGON_OFFSET_FILL);
	}

	if (mesh_style_.visible)
		draw_mesh(mesh);

	if (sharp_edge_style_.visible)
		draw_corner_edges(mesh, interacting);
}

const SurfaceStyle& SurfaceRender::surface_style() const {
	return surface_style_;
}

void SurfaceRender::set_surface_style(const SurfaceStyle& x) {
	surface_style_ = x;
}

const EdgeStyle& SurfaceRender::mesh_style() const {
	return mesh_style_;
}

void SurfaceRender::set_mesh_style(const EdgeStyle& x) {
	mesh_style_ = x;
}

const EdgeStyle& SurfaceRender::sharp_edge_style() const {
	return sharp_edge_style_;
}

void SurfaceRender::set_sharp_edge_style(const EdgeStyle& x) {
	sharp_edge_style_ = x;
}

void SurfaceRender::draw_surface(Map* mesh) {
	if (per_face_color_)
		facet_color_.bind_if_defined(mesh, "color");

	glEnable(GL_MULTISAMPLE);

	glEnable(GL_LIGHTING);
	glColor4fv(surface_style_.color.data());

	glShadeModel(GL_FLAT);
	glPolygonMode(GL_FRONT_AND_BACK, GL_FILL);

	if (!MapFacetNormal::is_defined(mesh))
		mesh->compute_facet_normals();
	MapFacetNormal normal(mesh);

	FOR_EACH_FACET_CONST(Map, mesh, it) {
		const vec3& n = normal[it];

		glNormal3fv(n.data());
		if (facet_color_.is_bound())
			glColor4fv(facet_color_[it].data());

		// GL_POLYGON needs a convex polygon, so the facet is drawn as triangles.
		std::vector<vec3> points;
		Map::Halfedge* jt = it->halfedge();
		do {
			points.push_back(jt->vertex()->point());
			jt = jt->next();
		} while (jt != it->halfedge());

		std::vector<int> triangles;
		triangulate(points, n, triangles);

		glBegin(GL_TRIANGLES);
		for (std::size_t i = 0; i + 2 < triangles.size(); i += 3) {
			glVertex3fv(points[triangles[i]].data());
			glVertex3fv(points[triangles[i + 1]].data());
			glVertex3fv(points[triangles[i + 2]].data());
		}
		glEnd();
	}

	if (facet_color_.is_bound()) {
		facet_color_.unbind();
	}
}


void SurfaceRender::draw_mesh(Map* mesh) {
	glColor4fv(mesh_style_.color.data());

	glDisable(GL_LIGHTING);
	glLineWidth(mesh_style_.width);
	glBegin(GL_LINES);
	FOR_EACH_EDGE_CONST(Map, mesh, it) {
//		if (it->is_border_edge())
//			continue;
		const vec3& p = it->vertex()->point();
		const vec3& q = it->opposite()->vertex()->point();
		glVertex3fv(p.data());
		glVertex3fv(q.data());
	}
	glEnd();
}


void SurfaceRender::draw_corner_edges(Map* mesh, bool interacting) {
	glColor4fv(sharp_edge_style_.color.data());

    MapHalfedgeAttribute<bool> edge_is_sharp(mesh, "SharpEdge");

	if (interacting) {
		glDisable(GL_LIGHTING);
		glLineWidth(sharp_edge_style_.width + 1.0f);
		glBegin(GL_LINES);
		FOR_EACH_EDGE_CONST(Map, mesh, it) {
            if (edge_is_sharp[it] || it->is_border_edge()) {
                const vec3& t = it->vertex()->point();
                glVertex3fv(t.data());
                const vec3& s = it->opposite()->vertex()->point();
                glVertex3fv(s.data());
            }
		}
		glEnd();
	}
	else {
		const vec3& c = mesh->bbox().center();
		float ratio = canvas_->get_camera()->pixelGLRatio(c.x, c.y, c.z);
		float r = (sharp_edge_style_.width + 1) * ratio;

		int slices = 20;

		// current implementation uses gluCylinder()
		// TODO: add "segment as cylinder" support (using GLSL).

		glEnable(GL_LIGHTING);

		glShadeModel(GL_SMOOTH);

		FOR_EACH_EDGE_CONST(Map, mesh, it) {
            if (edge_is_sharp[it] || it->is_border_edge()) {
                glPushMatrix();
                const vec3& t = it->vertex()->point();
                glTranslated(t.x, t.y, t.z);
                gluSphere(g_quadric, r, slices, slices);
                glPopMatrix();

                glPushMatrix();
                const vec3& s = it->opposite()->vertex()->point();
                glTranslated(s.x, s.y, s.z);
                gluSphere(g_quadric, r, slices, slices);
                glMultMatrixd(Quaternion(vec3(0, 0, 1), Geom::vector(it)).matrix());
                gluCylinder(g_quadric, r, r, Geom::edge_length(it), slices, 1);
                glPopMatrix();
            }
		}
	}
}


void SurfaceRender::set_per_face_color(bool x) {
	per_face_color_ = x;
}

