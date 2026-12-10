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


#include <method/polygonalizer.h>

#include <easy3d/algo/geometry.h>
#include <easy3d/core/types.h>
#include <easy3d/util/logging.h>

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <tuple>
#include <vector>


namespace {

    typedef easy3d::SurfaceMesh::Vertex     Vertex;
    typedef easy3d::SurfaceMesh::Halfedge   Halfedge;
    typedef easy3d::SurfaceMesh::Face       Facet;

    typedef std::pair<unsigned int, unsigned int> DirectedEdge;

    // A 2D coordinate system on a plane: project(p) = (dot(p - origin, u), dot(p - origin, w)).
    // (u, w, normal) is a right-handed system, so a counter-clockwise loop has the direction of
    // the plane normal.
    struct Frame {
        easy3d::vec3 origin;
        easy3d::vec3 u;
        easy3d::vec3 w;
    };

    // A planar region: the faces lying on the same plane.
    struct Region {
        std::vector<Facet>  facets;
        easy3d::vec3        normal;     // unit normal of the plane
        Frame               frame;
    };

    // A closed loop of the boundary of a planar region.
    struct BoundaryLoop {
        std::vector<Vertex>         vertices;
        std::vector<easy3d::vec2>   points;     // the loop in the 2D system of the plane
        bool                        is_hole;
    };

    // A polygon of the output model (one closed loop without holes).
    typedef std::vector<Vertex> Piece;

    // A cut from a vertex of the outer loop of a region to a vertex of a hole.
    struct Bridge {
        std::size_t outer;
        std::size_t hole;
        double      length;
    };

    bool compare_bridges(const Bridge& a, const Bridge& b) {
        if (a.length != b.length)
            return a.length < b.length;
        if (a.outer != b.outer)
            return a.outer < b.outer;
        return a.hole < b.hole;
    }


    Frame make_frame(const easy3d::vec3& normal, const easy3d::vec3& origin) {
        Frame frame;
        frame.origin = origin;

        easy3d::vec3 axis(0.0, 0.0, 1.0);
        if (std::abs(normal.z) > 0.9)
            axis = easy3d::vec3(1.0, 0.0, 0.0);

        frame.u = normalize(cross(axis, normal));
        frame.w = cross(normal, frame.u);
        return frame;
    }


    easy3d::vec2 project(const Frame& frame, const easy3d::vec3& p) {
        const easy3d::vec3 d = p - frame.origin;
        return easy3d::vec2(dot(d, frame.u), dot(d, frame.w));
    }


    double cross2(const easy3d::vec2& a, const easy3d::vec2& b) {
        return a.x * b.y - a.y * b.x;
    }


    double signed_area(const std::vector<easy3d::vec2>& polygon) {
        double area = 0.0;
        const std::size_t num = polygon.size();
        for (std::size_t i = 0; i < num; ++i) {
            const easy3d::vec2& p = polygon[i];
            const easy3d::vec2& q = polygon[(i + 1) % num];
            area += p.x * q.y - q.x * p.y;
        }
        return 0.5 * area;
    }


    // true if the open segments (a, b) and (c, d) cross. Two segments that are closer than
    // 'eps' do not cross: a boundary often has two nearly collinear edges with a small step
    // between them, and such edges must not be reported as a crossing.
    bool properly_intersect(const easy3d::vec2& a, const easy3d::vec2& b, const easy3d::vec2& c, const easy3d::vec2& d,
                            double eps) {
        const easy3d::vec2 ab = b - a;
        const easy3d::vec2 cd = d - c;
        const double lab = length(ab);
        const double lcd = length(cd);
        if (lab < 1e-30 || lcd < 1e-30)
            return false;

        const double d1 = cross2(ab, c - a);
        const double d2 = cross2(ab, d - a);
        const double d3 = cross2(cd, a - c);
        const double d4 = cross2(cd, b - c);
        const double t1 = eps * lab;    // 'eps' as a distance
        const double t2 = eps * lcd;
        return ((d1 > t1 && d2 < -t1) || (d1 < -t1 && d2 > t1)) &&
               ((d3 > t2 && d4 < -t2) || (d3 < -t2 && d4 > t2));
    }


    bool point_in_polygon(const easy3d::vec2& p, const std::vector<easy3d::vec2>& polygon) {
        bool inside = false;
        const std::size_t num = polygon.size();
        if (num < 3)
            return false;

        for (std::size_t i = 0, j = num - 1; i < num; j = i++) {
            const easy3d::vec2& a = polygon[i];
            const easy3d::vec2& b = polygon[j];
            if (((a.y > p.y) != (b.y > p.y)) &&
                (p.x < (b.x - a.x) * (p.y - a.y) / (b.y - a.y) + a.x))
                inside = !inside;
        }
        return inside;
    }


    // true if the polygon has no self-intersection
    bool is_simple(const std::vector<easy3d::vec2>& polygon, double eps) {
        const std::size_t num = polygon.size();
        if (num < 3)
            return false;

        for (std::size_t i = 0; i < num; ++i) {
            for (std::size_t j = i + 1; j < num; ++j) {
                if (j == i + 1 || (i == 0 && j == num - 1))
                    continue; // adjacent edges
                if (properly_intersect(polygon[i], polygon[(i + 1) % num],
                                       polygon[j], polygon[(j + 1) % num], eps))
                    return false;
            }
        }
        return true;
    }


    double distance_to_segment(const easy3d::vec3& p, const easy3d::vec3& a, const easy3d::vec3& b) {
        easy3d::vec3 ab = b - a;
        double len2 = dot(ab, ab);
        if (len2 < 1e-30)
            return length(p - a);

        double t = dot(p - a, ab) / len2;
        if (t <= 0.0)
            return length(p - a);
        if (t >= 1.0)
            return length(p - b);
        return length(p - (a + ab * t));
    }


    // The result is perpendicular to the polygon and its length is twice the polygon area
    // (Newell's method). It follows the orientation of the points.
    easy3d::vec3 polygon_normal(const std::vector<easy3d::vec3>& polygon) {
        easy3d::vec3 n(0.0, 0.0, 0.0);
        const std::size_t num = polygon.size();
        for (std::size_t i = 0; i < num; ++i) {
            const easy3d::vec3& p = polygon[i];
            const easy3d::vec3& q = polygon[(i + 1) % num];
            n.x += (p.y - q.y) * (p.z + q.z);
            n.y += (p.z - q.z) * (p.x + q.x);
            n.z += (p.x - q.x) * (p.y + q.y);
        }
        return n;
    }


    // The bridge from the outer loop to the hole lies inside the region if it crosses no
    // boundary edge and its midpoint is inside the outer loop and outside all holes.
    bool bridge_is_valid(const easy3d::vec2& a, const easy3d::vec2& b,
                         const BoundaryLoop& outer,
                         const std::vector<BoundaryLoop>& holes,
                         double eps) {
        const double len2 = dot(b - a, b - a);
        if (len2 < 1e-30)
            return false;

        for (std::size_t i = 0; i < outer.points.size(); ++i) {
            const easy3d::vec2& p = outer.points[i];
            const easy3d::vec2& q = outer.points[(i + 1) % outer.points.size()];
            if (properly_intersect(a, b, p, q, eps))
                return false;
        }
        for (std::size_t k = 0; k < holes.size(); ++k) {
            for (std::size_t i = 0; i < holes[k].points.size(); ++i) {
                const easy3d::vec2& p = holes[k].points[i];
                const easy3d::vec2& q = holes[k].points[(i + 1) % holes[k].points.size()];
                if (properly_intersect(a, b, p, q, eps))
                    return false;
            }
        }

        const easy3d::vec2 mid = a + (b - a) * 0.5;
        if (!point_in_polygon(mid, outer.points))
            return false;
        for (std::size_t k = 0; k < holes.size(); ++k) {
            if (point_in_polygon(mid, holes[k].points))
                return false;
        }
        return true;
    }


    // Builds the loop: outer vertex 'o_from' -> outer chain -> 'o_to' -> bridge to hole vertex
    // 'h_from' -> hole chain -> 'h_to' -> bridge back to 'o_from'.
    void build_piece(const BoundaryLoop& outer, std::size_t o_from, std::size_t o_to,
                     const BoundaryLoop& hole, std::size_t h_from, std::size_t h_to,
                     Piece& piece) {
        piece.clear();

        piece.push_back(outer.vertices[o_from]);
        for (std::size_t i = o_from; i != o_to; ) {
            i = (i + 1) % outer.vertices.size();
            piece.push_back(outer.vertices[i]);
        }

        piece.push_back(hole.vertices[h_from]);
        for (std::size_t j = h_from; j != h_to; ) {
            j = (j + 1) % hole.vertices.size();
            piece.push_back(hole.vertices[j]);
        }
    }


    // Checks a piece and makes it counter-clockwise (the direction of the plane normal).
    bool make_piece(const Piece& piece, const Frame& frame, const easy3d::SurfaceMesh* mesh,
                    double eps, std::vector<easy3d::vec2>& points, Piece& result) {
        if (piece.size() < 3)
            return false;

        std::set<Vertex> unique(piece.begin(), piece.end());
        if (unique.size() != piece.size())
            return false;   // a vertex appears twice

        Piece poly = piece;
        points.clear();
        points.reserve(poly.size());
        for (std::size_t i = 0; i < poly.size(); ++i)
            points.push_back(project(frame, mesh->position(poly[i])));

        if (!is_simple(points, eps))
            return false;

        if (signed_area(points) < 0.0) {
            std::reverse(poly.begin(), poly.end());
            std::reverse(points.begin(), points.end());
        }

        if (signed_area(points) <= 0.0)
            return false;

        result = poly;
        return true;
    }


    // Divides one region into polygons without holes. Each hole is opened by two cuts between
    // the outer loop and the hole. This makes two pieces and removes one hole. The function is
    // called again for the two pieces, until no hole is left.
    bool divide_region(const Frame& frame,
                       const easy3d::SurfaceMesh* mesh,
                       const BoundaryLoop& outer,
                       const std::vector<BoundaryLoop>& holes,
                       std::vector<Piece>& pieces,
                       int depth,
                       double eps) {
        if (holes.empty()) {
            pieces.push_back(outer.vertices);
            return true;
        }
        if (depth > 64 || outer.vertices.size() < 3)
            return false;

        const BoundaryLoop& hole = holes[0];

        // the cuts must connect the outer loop to the hole and lie inside the region
        std::vector<Bridge> bridges;
        for (std::size_t i = 0; i < outer.points.size(); ++i) {
            for (std::size_t j = 0; j < hole.points.size(); ++j) {
                if (!bridge_is_valid(outer.points[i], hole.points[j], outer, holes, eps))
                    continue;
                Bridge bridge;
                bridge.outer = i;
                bridge.hole = j;
                bridge.length = length(hole.points[j] - outer.points[i]);
                bridges.push_back(bridge);
            }
        }
        if (bridges.size() < 2)
            return false;

        std::sort(bridges.begin(), bridges.end(), compare_bridges);
        const std::size_t max_bridges = std::min<std::size_t>(bridges.size(), 64);
        const std::size_t max_pairs = 2000;
        std::size_t num_pairs = 0;

        for (std::size_t a = 0; a < max_bridges; ++a) {
            const Bridge& first = bridges[a];
            for (std::size_t b = a + 1; b < max_bridges; ++b) {
                const Bridge& second = bridges[b];
                if (first.outer == second.outer || first.hole == second.hole)
                    continue;
                if (properly_intersect(outer.points[first.outer], hole.points[first.hole],
                                       outer.points[second.outer], hole.points[second.hole], eps))
                    continue;
                if (++num_pairs > max_pairs)
                    return false;

                Piece piece_a, piece_b;
                build_piece(outer, first.outer, second.outer, hole, second.hole, first.hole, piece_a);
                build_piece(outer, second.outer, first.outer, hole, first.hole, second.hole, piece_b);

                std::vector<easy3d::vec2> points_a, points_b;
                Piece valid_a, valid_b;
                if (!make_piece(piece_a, frame, mesh, eps, points_a, valid_a))
                    continue;
                if (!make_piece(piece_b, frame, mesh, eps, points_b, valid_b))
                    continue;

                // the other holes must each be inside one of the two pieces
                std::vector<BoundaryLoop> holes_a, holes_b;
                bool ok = true;
                for (std::size_t k = 1; k < holes.size() && ok; ++k) {
                    if (point_in_polygon(holes[k].points[0], points_a))
                        holes_a.push_back(holes[k]);
                    else if (point_in_polygon(holes[k].points[0], points_b))
                        holes_b.push_back(holes[k]);
                    else
                        ok = false;
                }
                if (!ok)
                    continue;

                BoundaryLoop loop_a, loop_b;
                loop_a.vertices = valid_a;
                loop_a.points = points_a;
                loop_a.is_hole = false;
                loop_b.vertices = valid_b;
                loop_b.points = points_b;
                loop_b.is_hole = false;

                std::vector<Piece> pieces_a, pieces_b;
                if (!divide_region(frame, mesh, loop_a, holes_a, pieces_a, depth + 1, eps))
                    continue;
                if (!divide_region(frame, mesh, loop_b, holes_b, pieces_b, depth + 1, eps))
                    continue;

                for (std::size_t i = 0; i < pieces_a.size(); ++i)
                    pieces.push_back(pieces_a[i]);
                for (std::size_t i = 0; i < pieces_b.size(); ++i)
                    pieces.push_back(pieces_b[i]);
                return true;
            }
        }
        return false;
    }

} // namespace


Polygonalizer::Polygonalizer(easy3d::SurfaceMesh* model)
    : model_(model)
    , epsilon_(-1.0)
{
}


Polygonalizer::~Polygonalizer() {
    model_ = nullptr;
}


easy3d::SurfaceMesh* Polygonalizer::merge() {
    if (model_ == nullptr || model_->n_faces() == 0) {
        LOG(ERROR) << "polygonalizer: the model has no face";
        return nullptr;
    }

    // the size of the model (the bounding box is computed here: the box of a model is only a
    // cache that the renderer fills)
    easy3d::Box3 box;
    for (auto v : model_->vertices())
        box.add_point(model_->position(v));
    const double scale = box.diagonal();   // the length of the diagonal of the box
    if (scale <= 0.0 || !std::isfinite(scale)) {
        LOG(ERROR) << "polygonalizer: the model has no size";
        return nullptr;
    }

    // Any vertex and any vertex on a straight boundary closer than 'eps' is treated as coincident
    double eps = epsilon_;
    if (eps <= 0.0)
        eps = 1e-6 * scale;

    //--------------------------------------------------------------------------
    // step 0: use the positions of the vertices, not their identity
    //--------------------------------------------------------------------------

    // A model read from a file often contains the same position several times (the faces of a
    // plane do not always share their vertices). Here the coincident vertices become one
    // vertex, so the faces are connected and the boundary of each plane can be traced.
    std::map<std::tuple<long, long, long>, std::vector<unsigned int> > grid;
    std::vector<Vertex>           welded_vertex;   // one representative vertex per position
    std::vector<easy3d::vec3>             welded_point;
    std::map<Vertex, unsigned int> weld_id;

    for (auto it : model_->vertices()) {
        const easy3d::vec3& p = model_->position(it);
        const long cx = long(std::floor(p.x / eps));
        const long cy = long(std::floor(p.y / eps));
        const long cz = long(std::floor(p.z / eps));

        unsigned int id = static_cast<unsigned int>(-1);
        for (long dx = -1; dx <= 1 && id == static_cast<unsigned int>(-1); ++dx) {
            for (long dy = -1; dy <= 1 && id == static_cast<unsigned int>(-1); ++dy) {
                for (long dz = -1; dz <= 1 && id == static_cast<unsigned int>(-1); ++dz) {
                    std::map<std::tuple<long, long, long>, std::vector<unsigned int> >::const_iterator
                            pos = grid.find(std::make_tuple(cx + dx, cy + dy, cz + dz));
                    if (pos == grid.end())
                        continue;
                    for (std::size_t k = 0; k < pos->second.size(); ++k) {
                        const unsigned int candidate = pos->second[k];
                        if (length(welded_point[candidate] - p) <= eps) {
                            id = candidate;
                            break;
                        }
                    }
                }
            }
        }

        if (id == static_cast<unsigned int>(-1)) {
            id = static_cast<unsigned int>(welded_vertex.size());
            welded_vertex.push_back(it);
            welded_point.push_back(p);
            grid[std::make_tuple(cx, cy, cz)].push_back(id);
        }
        weld_id[it] = id;
    }

    // the faces as lists of positions
    std::vector<std::vector<unsigned int> > faces;
    std::vector<Facet>                      face_of_index;

    for (auto it : model_->faces()) {
        std::vector<unsigned int> ids;
        Halfedge h = model_->halfedge(it);
        do {
            const unsigned int id = weld_id[model_->to_vertex(h)];
            if (ids.empty() || ids.back() != id)
                ids.push_back(id);
            h = model_->next_halfedge(h);
        } while (h != model_->halfedge(it));

        while (ids.size() > 1 && ids.front() == ids.back())
            ids.pop_back();

        if (ids.size() < 3)
            continue;   // a face without size

        faces.push_back(ids);
        face_of_index.push_back(it);
    }

    if (faces.empty()) {
        LOG(ERROR) << "polygonalizer: the model has no face";
        return nullptr;
    }

    // the face on the other side of each directed edge
    std::map<DirectedEdge, std::size_t> edge_owner;
    std::size_t num_doubled_edges = 0;
    for (std::size_t i = 0; i < faces.size(); ++i) {
        const std::size_t num = faces[i].size();
        for (std::size_t j = 0; j < num; ++j) {
            const DirectedEdge e(faces[i][j], faces[i][(j + 1) % num]);
            if (edge_owner.find(e) != edge_owner.end())
                ++num_doubled_edges;    // two faces use the same edge in the same direction
            else
                edge_owner[e] = i;
        }
    }
    if (num_doubled_edges > 0) {
        LOG(WARNING) << "polygonalizer: " << num_doubled_edges
                     << " edges are used twice in the same direction";
    }

    //--------------------------------------------------------------------------
    // step 1: group the faces by their supporting planes
    //--------------------------------------------------------------------------

    std::vector<Region>                regions;
    std::vector<std::size_t>           region_of_face(faces.size(), std::size_t(-1));

    // The hypothesis generator stores the supporting plane of each face in this attribute.
    // If it does not exist (e.g., a model read from a file), we use the geometry of the faces.
    auto facet_plane = model_->get_face_property<easy3d::Plane3*>("FacetSupportingPlane");
    const bool has_plane_attribute = static_cast<bool>(facet_plane);

    std::map<const void*, std::size_t> plane_to_region;

    for (std::size_t i = 0; i < faces.size(); ++i) {
        Facet f = face_of_index[i];

        std::size_t idx = std::size_t(-1);
        if (has_plane_attribute && facet_plane[f] != nullptr) {
            const void* plane = facet_plane[f];
            std::map<const void*, std::size_t>::iterator pos = plane_to_region.find(plane);
            if (pos != plane_to_region.end())
                idx = pos->second;
            else {
                idx = regions.size();
                plane_to_region[plane] = idx;
                regions.push_back(Region());
            }
        }
        else { // use the geometry of the face
            const easy3d::vec3 n = easy3d::geom::facet_normal(model_, f);
            const double offset = dot(n, model_->position(model_->to_vertex(model_->halfedge(f))));
            for (std::size_t k = 0; k < regions.size(); ++k) {
                if (dot(n, regions[k].normal) > 1.0 - 1e-4) {
                    const double other_offset =
                            dot(regions[k].normal, model_->position(model_->to_vertex(model_->halfedge(regions[k].facets.front()))));
                    if (std::abs(offset - other_offset) < eps) {
                        idx = k;
                        break;
                    }
                }
            }
            if (idx == std::size_t(-1)) {
                idx = regions.size();
                Region r;
                r.normal = n;
                regions.push_back(r);
            }
        }

        region_of_face[i] = idx;
        regions[idx].facets.push_back(f);
    }

    // the normal of a plane is the average normal of its faces (weighted by the area)
    for (std::size_t i = 0; i < regions.size(); ++i) {
        easy3d::vec3 n(0.0, 0.0, 0.0);
        for (std::size_t j = 0; j < regions[i].facets.size(); ++j)
            n += polygon_normal(easy3d::geom::facet_polygon(model_, regions[i].facets[j]));
        regions[i].normal = normalize(n);
        regions[i].frame = make_frame(regions[i].normal,
                                      model_->position(model_->to_vertex(model_->halfedge(regions[i].facets.front()))));
    }

    //--------------------------------------------------------------------------
    // step 2: extract the boundary loops of each planar region
    //--------------------------------------------------------------------------

    const std::size_t num_directed_edges = edge_owner.size();

    // the next directed edge of the same face: (from, to) -> (to, next)
    auto next_edge = [&faces](std::size_t face, unsigned int from, unsigned int to) -> DirectedEdge {
        const std::vector<unsigned int>& f = faces[face];
        const std::size_t num = f.size();
        for (std::size_t i = 0; i < num; ++i) {
            if (f[i] == from && f[(i + 1) % num] == to)
                return DirectedEdge(to, f[(i + 2) % num]);
        }
        return DirectedEdge(to, from);
    };

    // a directed edge of a face is on the boundary of its region if the face on the other side
    // is missing or belongs to another region
    auto is_region_boundary = [&edge_owner, &region_of_face](std::size_t face,
                                                             unsigned int from,
                                                             unsigned int to) -> bool {
        std::map<DirectedEdge, std::size_t>::const_iterator pos =
                edge_owner.find(DirectedEdge(to, from));
        if (pos == edge_owner.end())
            return true;
        return region_of_face[pos->second] != region_of_face[face];
    };

    std::vector<std::vector<BoundaryLoop> > loops(regions.size());
    std::set<DirectedEdge> visited;

    for (std::size_t fi = 0; fi < faces.size(); ++fi) {
        const std::vector<unsigned int>& f = faces[fi];
        const std::size_t num = f.size();
        for (std::size_t i = 0; i < num; ++i) {
            const unsigned int a = f[i];
            const unsigned int b = f[(i + 1) % num];

            if (!is_region_boundary(fi, a, b))
                continue;
            if (visited.find(DirectedEdge(a, b)) != visited.end())
                continue;

            BoundaryLoop loop;
            std::size_t cur_face = fi;
            unsigned int u = a;
            unsigned int v = b;
            std::size_t steps = 0;

            do {
                visited.insert(DirectedEdge(u, v));
                loop.vertices.push_back(welded_vertex[v]);

                // turn around v until the region boundary is found
                DirectedEdge next = next_edge(cur_face, u, v);
                while (!is_region_boundary(cur_face, next.first, next.second)) {
                    std::map<DirectedEdge, std::size_t>::const_iterator pos =
                            edge_owner.find(DirectedEdge(next.second, next.first));
                    if (pos == edge_owner.end())
                        break;
                    cur_face = pos->second;
                    next = next_edge(cur_face, next.second, next.first);
                    if (++steps > num_directed_edges)
                        break;
                }
                u = next.first;
                v = next.second;
            } while ((u != a || v != b) && steps <= num_directed_edges);

            if (steps > num_directed_edges || loop.vertices.size() < 3)
                continue;   // a loop that cannot be walked

            loop.points.reserve(loop.vertices.size());
            for (std::size_t k = 0; k < loop.vertices.size(); ++k)
                loop.points.push_back(project(regions[region_of_face[fi]].frame,
                                              model_->position(loop.vertices[k])));

            // An outer loop runs counter-clockwise around the plane normal. A hole runs
            // clockwise. A degenerate loop has no direction and is treated as a hole.
            loop.is_hole = (signed_area(loop.points) <= 0.0);
            loops[region_of_face[fi]].push_back(loop);
        }
    }

    //--------------------------------------------------------------------------
    // step 3: split the regions that have holes into polygons without holes
    //--------------------------------------------------------------------------

    std::vector<std::vector<Piece> > region_pieces(regions.size());
    std::vector<bool>               region_failed(regions.size(), false);

    for (std::size_t r = 0; r < regions.size(); ++r) {
        // A fin is a sliver face that the boundary walks around in both directions. It has no
        // area and is not a part of the region: two loops with the same vertices and opposite
        // directions. Such loops are ignored.
        std::vector<bool> dropped(loops[r].size(), false);
        for (std::size_t i = 0; i < loops[r].size(); ++i) {
            if (dropped[i])
                continue;
            std::vector<Vertex> a = loops[r][i].vertices;
            std::sort(a.begin(), a.end());
            for (std::size_t j = i + 1; j < loops[r].size(); ++j) {
                if (dropped[j] || loops[r][j].vertices.size() != a.size())
                    continue;
                std::vector<Vertex> b = loops[r][j].vertices;
                std::sort(b.begin(), b.end());
                if (a != b)
                    continue;
                if (signed_area(loops[r][i].points) * signed_area(loops[r][j].points) >= 0.0)
                    continue;
                dropped[i] = true;
                dropped[j] = true;
                break;
            }
        }

        // A loop with a negligible area is a sliver of the boundary, not a part of the region.
        // Such a loop is ignored: it would only add a cut and a tiny polygon.
        double outer_area = 0.0;
        for (std::size_t i = 0; i < loops[r].size(); ++i) {
            if (!dropped[i] && !loops[r][i].is_hole)
                outer_area += std::abs(signed_area(loops[r][i].points));
        }
        const double min_area = 1e-4 * outer_area;
        for (std::size_t i = 0; i < loops[r].size(); ++i) {
            if (!dropped[i] && std::abs(signed_area(loops[r][i].points)) < min_area)
                dropped[i] = true;
        }

        std::vector<const BoundaryLoop*> outer_loops;
        std::vector<const BoundaryLoop*> hole_loops;
        for (std::size_t i = 0; i < loops[r].size(); ++i) {
            if (dropped[i])
                continue;
            if (loops[r][i].is_hole)
                hole_loops.push_back(&loops[r][i]);
            else
                outer_loops.push_back(&loops[r][i]);
        }

        if (outer_loops.empty()) {
            region_failed[r] = true;
            continue;
        }

        for (std::size_t i = 0; i < outer_loops.size() && !region_failed[r]; ++i) {
            const BoundaryLoop& outer = *outer_loops[i];

            // the holes of this outer loop
            std::vector<BoundaryLoop> holes;
            for (std::size_t k = 0; k < hole_loops.size(); ++k) {
                if (point_in_polygon(hole_loops[k]->points[0], outer.points))
                    holes.push_back(*hole_loops[k]);
            }

            std::vector<Piece> pieces;
            if (holes.empty())
                pieces.push_back(outer.vertices);
            else if (!divide_region(regions[r].frame, model_, outer, holes, pieces, 0, eps)) {
                region_failed[r] = true;
                break;
            }
            else {
                // check that the pieces cover the region (measured on the plane)
                double expected = std::abs(signed_area(outer.points));
                for (std::size_t k = 0; k < holes.size(); ++k)
                    expected -= std::abs(signed_area(holes[k].points));

                double actual = 0.0;
                for (std::size_t k = 0; k < pieces.size(); ++k) {
                    std::vector<easy3d::vec2> points;
                    for (std::size_t j = 0; j < pieces[k].size(); ++j)
                        points.push_back(project(regions[r].frame, model_->position(pieces[k][j])));
                    actual += std::abs(signed_area(points));
                }
                const double reference = std::max(1.0, std::abs(expected));
                if (std::abs(actual - expected) > 1e-6 * reference) {
                    region_failed[r] = true;
                    break;
                }
            }

            for (std::size_t k = 0; k < pieces.size(); ++k)
                region_pieces[r].push_back(pieces[k]);
        }

        // A loop that lies inside no outer loop is a patch of its own: its faces lie on the other
        // side of the plane. The patch keeps the direction of its loop, so its polygon has the side
        // of those faces. Leaving it out makes a hole in the merged model.
        for (std::size_t i = 0; i < hole_loops.size() && !region_failed[r]; ++i) {
            bool inside = false;
            for (std::size_t k = 0; k < outer_loops.size() && !inside; ++k)
                inside = point_in_polygon(hole_loops[i]->points[0], outer_loops[k]->points);
            if (!inside)
                region_pieces[r].push_back(hole_loops[i]->vertices);
        }
    }

    //--------------------------------------------------------------------------
    // step 4: find the vertices that cannot be removed
    //--------------------------------------------------------------------------

    // A vertex is kept if it is a corner of at least one polygon. Boundary vertices of two
    // neighbor regions are thus kept or removed together, so the polygons stay in contact.
    std::set<Vertex> corners;
    for (std::size_t r = 0; r < region_pieces.size(); ++r) {
        for (std::size_t i = 0; i < region_pieces[r].size(); ++i) {
            const Piece& piece = region_pieces[r][i];
            const std::size_t num = piece.size();
            if (num < 3)
                continue;
            for (std::size_t j = 0; j < num; ++j) {
                const easy3d::vec3& p = model_->position(piece[j]);
                const easy3d::vec3& prev = model_->position(piece[(j + num - 1) % num]);
                const easy3d::vec3& next = model_->position(piece[(j + 1) % num]);
                if (distance_to_segment(p, prev, next) > eps)
                    corners.insert(piece[j]);
            }
        }
    }

    //--------------------------------------------------------------------------
    // step 5: create the polygons of the output model
    //--------------------------------------------------------------------------

    auto facet_color = model_->get_face_property<easy3d::vec3>("color");
    const bool has_color = static_cast<bool>(facet_color);

    std::vector<Piece>   polygon_vertices;
    std::vector<easy3d::vec3> polygon_colors;
    std::vector<easy3d::vec3>    polygon_normals;
    std::size_t num_faces_kept = 0;

    for (std::size_t r = 0; r < regions.size(); ++r) {
        const easy3d::vec3 color = has_color ? facet_color[regions[r].facets.front()]
                                             : easy3d::vec3(1.0f, 1.0f, 1.0f);

        std::vector<Piece> polygons;
        bool merged = !region_failed[r];
        if (merged) {
            for (std::size_t i = 0; i < region_pieces[r].size() && merged; ++i) {
                Piece polygon;
                const Piece& piece = region_pieces[r][i];
                for (std::size_t j = 0; j < piece.size(); ++j) {
                    if (corners.find(piece[j]) != corners.end())
                        polygon.push_back(piece[j]);
                }

                std::set<Vertex> unique(polygon.begin(), polygon.end());
                if (polygon.size() >= 3 && unique.size() == polygon.size())
                    polygons.push_back(polygon);
                else
                    merged = false;
            }
        }

        if (merged && !polygons.empty()) {
            for (std::size_t i = 0; i < polygons.size(); ++i) {
                polygon_vertices.push_back(polygons[i]);
                polygon_colors.push_back(color);
                std::vector<easy3d::vec3> points;
                for (std::size_t j = 0; j < polygons[i].size(); ++j)
                    points.push_back(model_->position(polygons[i][j]));
                polygon_normals.push_back(normalize(polygon_normal(points)));
            }
            continue;
        }

        // The region cannot be represented by polygons without holes, so its faces are kept.
        std::size_t num_holes = 0;
        std::size_t num_outers = 0;
        for (std::size_t i = 0; i < loops[r].size(); ++i) {
            if (loops[r][i].is_hole)
                ++num_holes;
            else
                ++num_outers;
        }
        LOG(WARNING) << "polygonalizer: a region is kept as separate faces ("
                     << regions[r].facets.size() << " faces, "
                     << num_outers << " outer loops, "
                     << num_holes << " holes)";

        for (std::size_t i = 0; i < regions[r].facets.size(); ++i) {
            Facet f = regions[r].facets[i];
            Piece face;
            Halfedge h = model_->halfedge(f);
            do {
                face.push_back(welded_vertex[weld_id[model_->to_vertex(h)]]);
                h = model_->next_halfedge(h);
            } while (h != model_->halfedge(f));

            polygon_vertices.push_back(face);
            polygon_colors.push_back(has_color ? facet_color[f] : easy3d::vec3(1.0f, 1.0f, 1.0f));
            polygon_normals.push_back(easy3d::geom::facet_normal(model_, f));
            ++num_faces_kept;
        }
    }

    //--------------------------------------------------------------------------
    // step 6: build the output model
    //--------------------------------------------------------------------------

    easy3d::SurfaceMesh* result = new easy3d::SurfaceMesh;

    // each position is used at most once (the polygons stay connected)
    std::map<Vertex, unsigned int> indices;
    std::vector<Vertex> vertices;
    for (std::size_t i = 0; i < polygon_vertices.size(); ++i) {
        const Piece& pv = polygon_vertices[i];
        for (std::size_t j = 0; j < pv.size(); ++j) {
            if (indices.find(pv[j]) == indices.end()) {
                indices[pv[j]] = static_cast<unsigned int>(vertices.size());
                vertices.push_back(pv[j]);
            }
        }
    }

    auto color = result->face_property<easy3d::vec3>("color");
    auto normals = result->face_property<easy3d::vec3>("f:normal");

    std::vector<Vertex> result_vertices;
    result_vertices.reserve(vertices.size());
    for (std::size_t i = 0; i < vertices.size(); ++i)
        result_vertices.push_back(result->add_vertex(model_->position(vertices[i])));

    std::size_t num_faces_skipped = 0;
    for (std::size_t i = 0; i < polygon_vertices.size(); ++i) {
        const Piece& pv = polygon_vertices[i];
        std::vector<Vertex> face_vertices;
        face_vertices.reserve(pv.size());
        for (std::size_t j = 0; j < pv.size(); ++j)
            face_vertices.push_back(result_vertices[indices[pv[j]]]);

        const Facet f = result->add_face(face_vertices);
        if (f.is_valid()) {
            color[f] = polygon_colors[i];
            normals[f] = polygon_normals[i];
        }
        else
            ++num_faces_skipped;    // a polygon that makes the surface non-manifold
    }
    if (num_faces_skipped > 0) {
        LOG(WARNING) << "polygonalizer: " << num_faces_skipped
                     << " polygons could not be added to the merged model";
    }

    if (result->n_faces() == 0) {
        LOG(ERROR) << "polygonalizer: failed creating the merged model";
        delete result;
        return nullptr;
    }

    //--------------------------------------------------------------------------
    // step 7: mark all edges as sharp edges
    //--------------------------------------------------------------------------

    // In the output model one polygon is one plane, so every edge is visible in a file. Marking
    // all of them makes the rendering match the saved model.
    auto sharp = result->halfedge_property<bool>("SharpEdge");
    for (auto h : result->halfedges())
        sharp[h] = true;

    // The normal of a polygon is the normal of its plane. easy3d::geom::facet_normal() can give the
    // opposite direction for a non-convex polygon, so the normals are set at creation (above).

    LOG(INFO) << "faces on the same plane merged: "
              << model_->n_faces() << " -> "
              << result->n_faces() << ", "
              << num_faces_kept << " face(s) could not be merged";

    return result;
}
