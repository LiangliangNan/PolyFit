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

#ifndef _VERTEX_GROUP_H_
#define _VERTEX_GROUP_H_


#include <easy3d/core/plane.h>
#include <easy3d/core/point_cloud.h>
#include <easy3d/core/principal_axes.h>
#include <easy3d/core/types.h>

#include <string>
#include <vector>


/**
 * @brief A planar segment of a point cloud: the indices of its points and the plane fitted to them.
 * @details The points belong to an easy3d::PointCloud. The indices are the vertex indices of that
 *      point cloud.
 */
class VertexGroup : public std::vector<unsigned int>
{
public:
    VertexGroup()
        : label_("unknown")
        , plane_(0.0, 0.0, 1.0, 0.0)
        , color_(0.8f, 0.8f, 0.8f)
    {}

    const std::string& label() const { return label_; }
    void set_label(const std::string& label) { label_ = label; }

    const easy3d::Plane3& plane() const { return plane_; }
    void set_plane(const easy3d::Plane3& plane) { plane_ = plane; }

    const easy3d::vec3& color() const { return color_; }
    void set_color(const easy3d::vec3& color) { color_ = color; }

private:
    std::string         label_;
    easy3d::Plane3     plane_;
    easy3d::vec3        color_;
};


// The name of the model property of a point cloud that holds its vertex groups.
#define VERTEX_GROUPS_PROPERTY "m:vertex_groups"


// The vertex groups of a point cloud. The property is created when it does not exist yet.
inline std::vector<VertexGroup*>& vertex_groups(easy3d::PointCloud* cloud) {
    auto property = cloud->get_model_property<std::vector<VertexGroup*>>(VERTEX_GROUPS_PROPERTY);
    if (!property)
        property = cloud->add_model_property<std::vector<VertexGroup*>>(VERTEX_GROUPS_PROPERTY);
    return property[0];
}


// Fits the plane of a group to its points: the center of the points and the axis of the
// smallest variance.
inline void fit_plane(const easy3d::PointCloud* cloud, VertexGroup* g) {
    // The computation is in double precision, as in the original implementation. The normal of a
    // thin segment comes from the smallest eigen value of the covariance matrix, so it is very
    // sensitive to the precision of the sums. The refinement of the planes compares the normals
    // and the distances of points that are far from the planes, where a small error of the normal
    // changes the decision.
    easy3d::PrincipalAxes<3, double> pca;
    pca.begin();
    const std::vector<easy3d::vec3>& points = cloud->points();
    for (std::size_t j = 0; j < g->size(); ++j) {
        const easy3d::vec3& p = points[g->at(j)];
        pca.add_point(easy3d::Vec<3, double>(p.x, p.y, p.z));
    }
    pca.end();

    const easy3d::Vec<3, double> center = pca.center();
    const easy3d::Vec<3, double> axis = pca.axis(2);  // the axes are normalized
    g->set_plane(easy3d::Plane3(easy3d::vec3(center.x, center.y, center.z),
                               easy3d::vec3(axis.x, axis.y, axis.z)));
}


class VertexGroupCmpDecreasing
{
public:
    bool operator()(const VertexGroup* g0, const VertexGroup* g1) const {
        return g0->size() > g1->size();
    }
};


class VertexGroupCmpIncreasing
{
public:
    bool operator()(const VertexGroup* g0, const VertexGroup* g1) const {
        return g0->size() < g1->size();
    }
};


#endif // _VERTEX_GROUP_H_
