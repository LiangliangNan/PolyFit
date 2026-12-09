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

#ifndef POLYFIT_WEIGHT_PANEL_H
#define POLYFIT_WEIGHT_PANEL_H

// Draws the triangle in which the user clicks to tune the three weights.
// Returns true if the user changed the weights.
bool draw_weight_triangle(float& fitting, float& coverage, float& complexity);

#endif // POLYFIT_WEIGHT_PANEL_H
