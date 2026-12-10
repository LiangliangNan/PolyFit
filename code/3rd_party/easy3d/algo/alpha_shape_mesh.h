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

#ifndef EASY3D_ALGO_ALPHA_SHAPE_MESH_H
#define EASY3D_ALGO_ALPHA_SHAPE_MESH_H

#include <easy3d/core/plane.h>
#include <easy3d/core/point_cloud.h>
#include <easy3d/core/surface_mesh.h>

#include <vector>


namespace easy3d {


    /**
     * @brief The alpha shape of a set of 2D points, as a triangulated mesh.
     * @details The alpha shape is the part of the Delaunay triangulation of the points whose
     *      triangles have a circumcircle that is not larger than the alpha shape. The points are
     *      the vertices of a point cloud that lie on one plane, and the result is lifted back into
     *      the 3D space by that plane.
     */
    class AlphaShapeMesh
    {
    public:
        /**
         * @brief Returns the mesh of the alpha shape of a subset of a point cloud.
         * @param cloud The point cloud. It must not be null.
         * @param point_indices The indices of the points of the cloud that form the alpha shape.
         *      The points must lie on 'plane'.
         * @param plane The plane of the points, used for the 2D coordinates and for the lift back
         *      into 3D.
         * @param radius The radius of the alpha shape.
         * @return The new mesh, which the caller owns, or nullptr when there are fewer than ten
         *      points or no triangle of the alpha shape.
         */
        static SurfaceMesh* apply(const PointCloud* cloud, const std::vector<unsigned int>& point_indices,
                                  const Plane3& plane, float radius);
    };


}   // namespace easy3d

#endif  // EASY3D_ALGO_ALPHA_SHAPE_MESH_H
