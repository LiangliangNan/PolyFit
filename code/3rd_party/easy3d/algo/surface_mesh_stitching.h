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

#ifndef EASY3D_ALGO_SURFACE_MESH_STITCHING_H
#define EASY3D_ALGO_SURFACE_MESH_STITCHING_H


#include <vector>
#include <easy3d/core/surface_mesh.h>

namespace easy3d {

    class PointCloud;
    class KdTreeSearch;

    /**
     * \brief Stitch coincident border edges of a surface mesh.
     * \class SurfaceMeshStitching easy3d/algo/surface_mesh_stitching.h
     * \deprecated This class only performs stitching, without reversing the orientation of components having
     *      coincident but incompatible boundary cycles. It does the same thing as Surfacer::stitch_borders().
     *      To stitch incompatible boundaries please use Surfacer::merge_reversible_connected_components().
     */
    class SurfaceMeshStitching {
    public:
        /**
         * \brief Construct with mesh to be stitched.
         * \param mesh The surface mesh to be stitched.
         */
        SurfaceMeshStitching(SurfaceMesh *mesh);

        /**
         * \brief Destructor.
         */
        virtual ~SurfaceMeshStitching();

        /**
         * \brief Apply stitching to the surface mesh.
         * \param dist_threshold The distance threshold for stitching. Default: 1e-6.
         */
        void apply(float dist_threshold = 1e-6);

    private:

        // given a border halfedge h (its face is nullptr), return the matched border halfedge.
        //  - if multiple edges match, return the closest one;
        //  - if none could be found, return an invalid halfedge.
        SurfaceMesh::Halfedge matched_border(SurfaceMesh::Halfedge h, float squared_dist_threshold) const;

        // given a border halfedge, return the nearest border halfedges that are within a distance
        // threshold. The middle of the edge is the point that the kd-tree searches. The distance
        // threshold is tested on the middle of the edge, so an edge can be returned whose end
        // points are farther apart than the threshold. matched_border() tests the end points.
        void borders_in_range(
                SurfaceMesh::Halfedge h, float squared_dist_threshold,
                std::vector<SurfaceMesh::Halfedge> &neighbors
        ) const;

        // the middle of a halfedge, i.e., the point that represents it in the kd-tree
        vec3 edge_midpoint(SurfaceMesh::Halfedge h) const;

        float squared_distance(SurfaceMesh::Halfedge h1, SurfaceMesh::Halfedge h2) const;

    protected:
        SurfaceMesh *mesh_;

        std::vector<SurfaceMesh::Halfedge> border_edges_;

        // the points that the kd-tree searches: one point per border edge, at the middle of the
        // edge. The vertex index of a point is the index of its edge in border_edges_.
        PointCloud *cloud_;
        KdTreeSearch *tree_;

        // the number of nearest border edges that a query gives to the distance test
        unsigned int k_for_radius_search_;
    };

} // namespace easy3d


#endif  // EASY3D_ALGO_SURFACE_MESH_STITCHING_H