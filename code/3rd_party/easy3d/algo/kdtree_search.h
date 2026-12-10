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

#ifndef EASY3D_ALGO_KDTREE_SEARCH_H
#define EASY3D_ALGO_KDTREE_SEARCH_H


#include <easy3d/core/point_cloud.h>
#include <easy3d/core/types.h>

#include <vector>


namespace easy3d {


    class KdTree;   // defined in easy3d/algo/kdtree/kdTree.h


    /**
     * @brief The K nearest neighbors of a point, found with a kd-tree.
     * @details The points are the vertices of a PointCloud. The indices that the queries return
     *      are the vertex indices of that point cloud.
     */
    class KdTreeSearch
    {
    public:
        /**
         * @brief Creates a search without a tree.
         * @details Call begin(), add_vertex_set() and end() to build a tree.
         */
        KdTreeSearch();

        /**
         * @brief Deletes the tree.
         */
        ~KdTreeSearch();

        /**
         * @brief Starts the construction of a tree: forgets the points and deletes the old tree.
         */
        void begin();

        /**
         * @brief Adds the points of a point cloud to the tree that is being built.
         * @param cloud The point cloud. It must not be null, and it must stay alive.
         */
        void add_vertex_set(const PointCloud* cloud);

        /**
         * @brief Builds the tree from the points of the calls to add_vertex_set().
         */
        void end();

        /**
         * @brief Returns the K nearest neighbors of a point.
         * @param p The query point.
         * @param k The number of neighbors.
         * @param neighbors The indices of the neighbors, as vertex indices of the point cloud.
         * @param squared_distances The squared distances to the neighbors.
         */
        void find_closest_K_points(
                const vec3& p, unsigned int k,
                std::vector<unsigned int>& neighbors,
                std::vector<double>& squared_distances) const;

        /**
         * @brief Returns the K nearest neighbors of a point.
         * @param p The query point.
         * @param k The number of neighbors.
         * @param neighbors The indices of the neighbors, as vertex indices of the point cloud.
         */
        void find_closest_K_points(
                const vec3& p, unsigned int k,
                std::vector<unsigned int>& neighbors) const;

    private:
        std::vector<const vec3*>    vertices_;
        KdTree*                     tree_;
    };


}   // namespace easy3d


#endif // EASY3D_ALGO_KDTREE_SEARCH_H
