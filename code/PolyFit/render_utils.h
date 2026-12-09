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

#ifndef POLYFIT_RENDER_UTILS_H
#define POLYFIT_RENDER_UTILS_H

#include <string>

#include <easy3d/core/types.h>

namespace easy3d {
    class PointCloud;
    class SurfaceMesh;
}

// Conversion of the PolyFit data structures into Easy3D models, and image output.
namespace render_utils {

    // Creates an Easy3D point cloud for the point cloud. It has two drawables:
    //  - "point_set": all the points, with a per-point color or one color;
    //  - "segments": the points of the vertex groups, colored by their group.
    easy3d::PointCloud* create_point_cloud(easy3d::PointCloud* cloud,
                                           bool per_point_color,
                                           const easy3d::vec3& default_color);

    // Creates an Easy3D surface mesh for a PolyFit mesh. It has two drawables:
    //  - "surface": the facets, triangulated, with a per-face color or one color;
    //  - "sharp_edges": the sharp edges and the border edges.
    easy3d::SurfaceMesh* create_surface_mesh(const easy3d::SurfaceMesh* mesh,
                                             bool per_face_color,
                                             const easy3d::vec3& surface_color,
                                             const easy3d::vec3& sharp_edge_color);

    // Writes a part of the color buffer of the current OpenGL framebuffer into an image file
    // (e.g., .png or .bmp). The position (x, y) is the lower left corner, counted from the
    // lower left corner of the framebuffer.
    bool save_framebuffer(const std::string& file_name, int x, int y, int width, int height);

} // namespace render_utils

#endif // POLYFIT_RENDER_UTILS_H
