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

#ifndef _METHOD_TYPES_H_
#define _METHOD_TYPES_H_


#include <easy3d/core/box.h>
#include <easy3d/core/plane.h>
#include <easy3d/core/types.h>


// The types of the method. They are the types of easy3d, with the names the method uses.
typedef easy3d::vec2    vec2;
typedef easy3d::vec3    vec3;
typedef easy3d::Plane3  Plane3d;
typedef easy3d::Box3    Box3d;


// The side of a plane a point lies on.
enum Sign {
    NEGATIVE = -1,
    ZERO = 0,
    POSITIVE = 1
};


#endif // _METHOD_TYPES_H_
