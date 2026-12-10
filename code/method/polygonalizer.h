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


#ifndef POLYFIT_POLYGONALIZER_H
#define POLYFIT_POLYGONALIZER_H

#include <method/method_common.h>

#include <easy3d/core/surface_mesh.h>

/**
 * @brief Merges the faces that lie on the same plane into a single polygonal face.
 * @details The result of the face selection step is a set of convex faces. Several faces can
 *      lie on the same plane (they originate from the same candidate plane). PolyFit renders
 *      only the edges between different planes, but other software shows all the faces and
 *      thus all the edges.
 *      This class takes such a model and merges the faces of each planar region into one
 *      polygon. The output is a general polygonal surface mesh: one polygon represents one
 *      planar region and its edges are the edges between different planes.
 *      A facet of the model cannot have holes. So a region with holes is divided into simple
 *      polygons: each hole is opened by two cuts between the region boundary and the hole.
 *      These cuts are extra edges inside the plane. If a region cannot be divided, its faces
 *      are kept.
 *      A loop of the boundary with a negligible area (a sliver) is ignored, so it does not
 *      add a cut and a tiny polygon.
 *      A loop that lies inside no other loop is a patch of the plane on its other side: the
 *      faces of such a patch lie on the other side of the plane. The patch becomes a polygon
 *      of its own, traced in the direction of its loop, because its faces belong to the model.
 *      The class uses the positions of the vertices, not their identity: a model read from a
 *      file often contains the same position more than once, and such vertices must be one
 *      vertex to trace the boundary of a plane.
 *      The input model is not modified.
 */
class METHOD_API Polygonalizer
{
public:
    /**
     * @brief Creates the polygonalizer for a model.
     * @param model The reconstructed model (e.g., the result of FaceSelection::optimize()).
     *      It is not modified.
     */
    explicit Polygonalizer(easy3d::SurfaceMesh* model);

    /**
     * @brief Destroys the polygonalizer. The model is not deleted.
     */
    ~Polygonalizer();

    /**
     * @brief Merges the faces that lie on the same plane.
     * @return The merged model, which the caller owns, or nullptr if the merging fails.
     */
    easy3d::SurfaceMesh* merge();

    /**
     * @brief Sets the distance under which a vertex is on a straight boundary.
     * @details A vertex on a straight boundary is removed. It is on a straight boundary when
     *      its distance to the segment between its two neighbors is smaller than 'eps'.
     * @param eps The distance. A value of 0 or less lets the polygonalizer use a value relative to the
     *      size of the model, which is the default.
     */
    void set_collinearity_tolerance(double eps) { epsilon_ = eps; }

private:
    easy3d::SurfaceMesh* model_;
    double epsilon_;
};

#endif  // POLYFIT_POLYGONALIZER_H
