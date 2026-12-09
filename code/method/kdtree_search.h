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

#ifndef _METHOD_KDTREE_SEARCH_H_
#define _METHOD_KDTREE_SEARCH_H_


#include <easy3d/core/point_cloud.h>
#include <easy3d/core/types.h>

#include <vector>


namespace kdtree {
    class KdTree;
}


/**
 * @brief The K nearest neighbors of a point, found with a kd-tree.
 * @details The points are the vertices of an easy3d::PointCloud. The indices returned by the
 *      queries are the vertex indices of that point cloud.
 */
class KdTreeSearch
{
public:
    KdTreeSearch();
    ~KdTreeSearch();

    // the tree construction: begin(), add_vertex_set(), end()
    void begin();
    void add_vertex_set(const easy3d::PointCloud* cloud);
    void end();

    // the K nearest neighbors. The squared distances are returned.
    void find_closest_K_points(
            const easy3d::vec3& p, unsigned int k,
            std::vector<unsigned int>& neighbors,
            std::vector<double>& squared_distances) const;

    void find_closest_K_points(
            const easy3d::vec3& p, unsigned int k,
            std::vector<unsigned int>& neighbors) const;

private:
    std::vector<const easy3d::vec3*>    vertices_;
    kdtree::KdTree*                     tree_;
};


#endif // _METHOD_KDTREE_SEARCH_H_
