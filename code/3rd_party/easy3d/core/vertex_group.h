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


#ifndef EASY3D_CORE_VERTEX_GROUP_H
#define EASY3D_CORE_VERTEX_GROUP_H


#include <easy3d/algo/principal_axes.h>
#include <easy3d/core/plane.h>
#include <easy3d/core/point_cloud.h>
#include <easy3d/core/types.h>

#include <string>
#include <vector>


namespace easy3d {


    /**
     * @brief A planar segment of a point cloud: the indices of its points and the plane fitted to them.
     * @details The points belong to a PointCloud, and the indices are its vertex indices. The plane,
     *      the label and the color are stored with the group.
     */
    class VertexGroup : public std::vector<unsigned int>
    {
    public:
        /**
         * @brief Creates an empty group, with the label "unknown", the plane z = 0 and a gray color.
         */
        VertexGroup()
            : label_("unknown")
            , plane_(0.0, 0.0, 1.0, 0.0)
            , color_(0.8f, 0.8f, 0.8f)
        {}

        /**
         * @brief Returns the label of the group (e.g., "unknown" or the name of a primitive).
         */
        const std::string& label() const { return label_; }

        /**
         * @brief Sets the label of the group.
         */
        void set_label(const std::string& label) { label_ = label; }

        /**
         * @brief Returns the plane fitted to the points of the group.
         */
        const Plane3& plane() const { return plane_; }

        /**
         * @brief Sets the plane of the group.
         */
        void set_plane(const Plane3& plane) { plane_ = plane; }

        /**
         * @brief Returns the color of the group, used to draw its points.
         */
        const vec3& color() const { return color_; }

        /**
         * @brief Sets the color of the group.
         */
        void set_color(const vec3& color) { color_ = color; }

    private:
        std::string     label_;
        Plane3          plane_;
        vec3            color_;
    };


    // The name of the model property of a point cloud that holds its vertex groups.
#define VERTEX_GROUPS_PROPERTY "m:vertex_groups"


    /**
     * @brief Returns the vertex groups of a point cloud.
     * @details The groups are a model property of the point cloud. The property is created when
     *      the point cloud has none, so the result is always a valid reference.
     * @param cloud The point cloud. It must not be null.
     */
    inline std::vector<VertexGroup*>& vertex_groups(PointCloud* cloud) {
        auto property = cloud->get_model_property<std::vector<VertexGroup*>>(VERTEX_GROUPS_PROPERTY);
        if (!property)
            property = cloud->add_model_property<std::vector<VertexGroup*>>(VERTEX_GROUPS_PROPERTY);
        return property[0];
    }


    /**
     * @brief Fits the plane of a group to its points: the center of the points, and the axis of
     *      the smallest variance as the normal.
     * @details The computation is in double precision, as in the original implementation. The
     *      normal of a thin segment comes from the smallest eigen value of the covariance matrix,
     *      so it is very sensitive to the precision of the sums. The refinement of the planes
     *      compares the normals of points that are far from the planes, where a small error of
     *      the normal changes the decision.
     * @param cloud The point cloud that holds the points of the group.
     * @param g The group. Its plane is replaced.
     */
    inline void fit_plane(const PointCloud* cloud, VertexGroup* g) {
        PrincipalAxes<3, double> pca;
        pca.begin();
        const std::vector<vec3>& points = cloud->points();
        for (std::size_t j = 0; j < g->size(); ++j) {
            const vec3& p = points[g->at(j)];
            pca.add_point(Vec<3, double>(p.x, p.y, p.z));
        }
        pca.end();

        const Vec<3, double> center = pca.center();
        const Vec<3, double> axis = pca.axis(2);  // the axes are normalized
        g->set_plane(Plane3(vec3(center.x, center.y, center.z), vec3(axis.x, axis.y, axis.z)));
    }


    /**
     * @brief Orders vertex groups by a decreasing number of points.
     */
    class VertexGroupCmpDecreasing
    {
    public:
        /**
         * @brief Returns true if 'g0' has more points than 'g1'.
         */
        bool operator()(const VertexGroup* g0, const VertexGroup* g1) const {
            return g0->size() > g1->size();
        }
    };


    /**
     * @brief Orders vertex groups by an increasing number of points.
     */
    class VertexGroupCmpIncreasing
    {
    public:
        /**
         * @brief Returns true if 'g0' has fewer points than 'g1'.
         */
        bool operator()(const VertexGroup* g0, const VertexGroup* g1) const {
            return g0->size() < g1->size();
        }
    };


}   // namespace easy3d


#endif // EASY3D_CORE_VERTEX_GROUP_H
