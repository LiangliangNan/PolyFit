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

#include <method/kdtree_search.h>
#include <method/kdtree/kdTree.h>

#include <iostream>


#define get_tree(x) ((kdtree::KdTree*)(x))


KdTreeSearch::KdTreeSearch()
    : tree_(nullptr)
{}


KdTreeSearch::~KdTreeSearch() {
    delete get_tree(tree_);
}


void KdTreeSearch::begin() {
    vertices_.clear();

    delete get_tree(tree_);
    tree_ = nullptr;
}


void KdTreeSearch::add_vertex_set(const easy3d::PointCloud* cloud) {
    const std::vector<easy3d::vec3>& points = cloud->points();
    for (std::size_t i = 0; i < points.size(); ++i)
        vertices_.push_back(&(points[i]));
}


void KdTreeSearch::end() {
    const unsigned int num = static_cast<unsigned int>(vertices_.size());

    kdtree::Vector3D* points = new kdtree::Vector3D[num];
    for (unsigned int i = 0; i < num; ++i) {
        const easy3d::vec3* v = vertices_[i];
        points[i].x = v->x;
        points[i].y = v->y;
        points[i].z = v->z;
    }

    const unsigned int max_bucket_size = 16;    // the number of points per bucket
    tree_ = new kdtree::KdTree(points, num, max_bucket_size);
    delete[] points;
}


void KdTreeSearch::find_closest_K_points(
        const easy3d::vec3& p, unsigned int k,
        std::vector<unsigned int>& neighbors,
        std::vector<double>& squared_distances) const {
    kdtree::Vector3D v3d(p.x, p.y, p.z);
    get_tree(tree_)->setNOfNeighbours(k);
    get_tree(tree_)->queryPosition(v3d);

    const unsigned int num = get_tree(tree_)->getNOfFoundNeighbours();
    if (num == k) {
        neighbors.resize(k);
        squared_distances.resize(k);
        for (unsigned int i = 0; i < k; ++i) {
            neighbors[i] = get_tree(tree_)->getNeighbourPositionIndex(i);
            squared_distances[i] = get_tree(tree_)->getSquaredDistance(i);
        }
    }
    else
        std::cerr << "less than " << k << " points found" << std::endl;
}


void KdTreeSearch::find_closest_K_points(
        const easy3d::vec3& p, unsigned int k,
        std::vector<unsigned int>& neighbors) const {
    kdtree::Vector3D v3d(p.x, p.y, p.z);
    get_tree(tree_)->setNOfNeighbours(k);
    get_tree(tree_)->queryPosition(v3d);

    const unsigned int num = get_tree(tree_)->getNOfFoundNeighbours();
    if (num == k) {
        neighbors.resize(k);
        for (unsigned int i = 0; i < k; ++i)
            neighbors[i] = get_tree(tree_)->getNeighbourPositionIndex(i);
    }
    else
        std::cerr << "less than " << k << " points found" << std::endl;
}
