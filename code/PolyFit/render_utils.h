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


#ifndef POLYFIT_RENDER_UTILS_H
#define POLYFIT_RENDER_UTILS_H

#include <string>

#include <easy3d/core/types.h>

namespace easy3d {
    class PointCloud;
    class SurfaceMesh;
}

/**
 * @brief Converts the PolyFit data structures into Easy3D models, and writes images.
 */
namespace render_utils {

    /**
     * @brief Creates an Easy3D point cloud for a point cloud.
     * @details The model has two drawables:
     *      - "point_set": all the points, with a per-point color or one color;
     *      - "segments": the points of the vertex groups, colored by their group.
     * @param cloud The point cloud.
     * @param per_point_color True to use the per-point colors of 'cloud'.
     * @param default_color The color of the points that have no color.
     * @return The new model, which the caller owns.
     */
    easy3d::PointCloud* create_point_cloud(easy3d::PointCloud* cloud,
                                           bool per_point_color,
                                           const easy3d::vec3& default_color);

    /**
     * @brief Creates an Easy3D surface mesh for a PolyFit mesh.
     * @details The model has two drawables:
     *      - "surface": the facets, triangulated, with a per-face color or one color;
     *      - "sharp_edges": the sharp edges and the border edges.
     * @param mesh The mesh. A facet can be a polygon; it is triangulated for drawing.
     * @param per_face_color True to use the per-face colors of 'mesh'.
     * @param surface_color The color of the faces that have no color.
     * @param sharp_edge_color The color of the sharp edges and the border edges.
     * @return The new model, which the caller owns.
     */
    easy3d::SurfaceMesh* create_surface_mesh(const easy3d::SurfaceMesh* mesh,
                                             bool per_face_color,
                                             const easy3d::vec3& surface_color,
                                             const easy3d::vec3& sharp_edge_color);

    /**
     * @brief Writes a part of the color buffer of the current OpenGL framebuffer into an image
     *      file.
     * @details The format of the file follows its extension (e.g., .png or .bmp).
     * @param file_name The name of the image file.
     * @param x The left side of the part, counted from the left side of the framebuffer.
     * @param y The lower side of the part, counted from the lower side of the framebuffer.
     * @param width The width of the part.
     * @param height The height of the part.
     * @return True if the file was written.
     */
    bool save_framebuffer(const std::string& file_name, int x, int y, int width, int height);

} // namespace render_utils

#endif // POLYFIT_RENDER_UTILS_H
