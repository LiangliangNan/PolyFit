/** \cond LICENSE
 * Copyright (C) 2017 Liangliang Nan <liangliang.nan@gmail.com>
 * https://3d.bk.tudelft.nl/liangliang/
 *
 * This file is part of PolyFit. If it is useful in your research/work,
 * I would be grateful if you show your appreciation by citing it:
 * ------------------------------------------------------------------
 *      Liangliang Nan and Peter Wonka.
 *      PolyFit: Polygonal Surface Reconstruction from Point Clouds.
 *      ICCV 2017.
 *      https://3d.bk.tudelft.nl/liangliang/publications/2017/polyfit/polyfit.html
 * ------------------------------------------------------------------
 \endcond */


#ifndef POLYFIT_WEIGHT_PANEL_H
#define POLYFIT_WEIGHT_PANEL_H

/**
 * @brief Draws the triangle in which the user clicks to tune the three weights.
 * @details A point of the triangle sets the three weights: the distance to a corner gives the
 *      weight of the term of that corner, and the point is normalized so that the weights sum
 *      to one.
 * @param fitting The weight of the data fitting term. It is replaced when the user clicks.
 * @param coverage The weight of the model coverage term.
 * @param complexity The weight of the model complexity term.
 * @return True if the user changed the weights.
 */
bool draw_weight_triangle(float& fitting, float& coverage, float& complexity);

#endif // POLYFIT_WEIGHT_PANEL_H
