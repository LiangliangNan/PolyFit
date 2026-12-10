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


#include <easy3d/algo/kdtree_search.h>
#include <easy3d/algo/kdtree/kdTree.h>

#include <iostream>


namespace easy3d {


    KdTreeSearch::KdTreeSearch()
        : tree_(nullptr)
    {}


    KdTreeSearch::~KdTreeSearch() {
        delete tree_;
    }


    void KdTreeSearch::begin() {
        vertices_.clear();

        delete tree_;
        tree_ = nullptr;
    }


    void KdTreeSearch::add_vertex_set(const PointCloud* cloud) {
        const std::vector<vec3>& points = cloud->points();
        for (std::size_t i = 0; i < points.size(); ++i)
            vertices_.push_back(&(points[i]));
    }


    void KdTreeSearch::end() {
        const unsigned int num = static_cast<unsigned int>(vertices_.size());

        Vector3D* points = new Vector3D[num];
        for (unsigned int i = 0; i < num; ++i) {
            const vec3* v = vertices_[i];
            points[i].x = v->x;
            points[i].y = v->y;
            points[i].z = v->z;
        }

        const unsigned int max_bucket_size = 16;    // the number of points per bucket
        tree_ = new KdTree(points, num, max_bucket_size);
        delete[] points;
    }


    void KdTreeSearch::find_closest_K_points(
            const vec3& p, unsigned int k,
            std::vector<unsigned int>& neighbors,
            std::vector<double>& squared_distances) const {
        const Vector3D v3d(p.x, p.y, p.z);
        tree_->setNOfNeighbours(k);
        tree_->queryPosition(v3d);

        const unsigned int num = tree_->getNOfFoundNeighbours();
        if (num == k) {
            neighbors.resize(k);
            squared_distances.resize(k);
            for (unsigned int i = 0; i < k; ++i) {
                neighbors[i] = tree_->getNeighbourPositionIndex(i);
                squared_distances[i] = tree_->getSquaredDistance(i);
            }
        }
        else
            std::cerr << "less than " << k << " points found" << std::endl;
    }


    void KdTreeSearch::find_closest_K_points(
            const vec3& p, unsigned int k,
            std::vector<unsigned int>& neighbors) const {
        const Vector3D v3d(p.x, p.y, p.z);
        tree_->setNOfNeighbours(k);
        tree_->queryPosition(v3d);

        const unsigned int num = tree_->getNOfFoundNeighbours();
        if (num == k) {
            neighbors.resize(k);
            for (unsigned int i = 0; i < k; ++i)
                neighbors[i] = tree_->getNeighbourPositionIndex(i);
        }
        else
            std::cerr << "less than " << k << " points found" << std::endl;
    }


}   // namespace easy3d
