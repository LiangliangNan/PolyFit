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

#pragma once

#include <method/method_common.h>
#include <method/types.h>

#include <easy3d/core/point_cloud.h>
#include <easy3d/core/surface_mesh.h>

#include <vector>

// convert the alpha shape of a set of 2D points into a mesh representation
class METHOD_API AlphaShapeMesh
{
public:
	// the input is a subset of a point cloud and the points lie on plane.
	// 'radius' is the radius of the alpha shape.
	static easy3d::SurfaceMesh* apply(const easy3d::PointCloud* cloud, const std::vector<unsigned int>& point_indices, const Plane3d& plane, float radius);

};
