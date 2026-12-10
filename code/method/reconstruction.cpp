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


#include <method/reconstruction.h>
#include <method/face_selection.h>
#include <method/hypothesis_generator.h>
#include <method/method_global.h>
#include <easy3d/core/vertex_group.h>

#include <iostream>


easy3d::SurfaceMesh* reconstruct(
        easy3d::PointCloud *point_cloud,        // input point cloud
        LinearProgramSolver::SolverName solver, // solver name
        float data_fitting,                     // weight for data fitting term
        float model_coverage,                   // weight for model coverage term
        float model_complexity,                 // weight for model complexity term
        bool polygonalize                       // merge the faces of the same plane
)
{
    // step 1: refine planes (Section 4 of the paper, "Plane refinement")
    const std::vector<easy3d::VertexGroup*>& groups = easy3d::vertex_groups(point_cloud);
    if (groups.empty()) {
        std::cerr << "planar segments do not exist" << std::endl;
        return nullptr;
    }
    HypothesisGenerator hypothesis(point_cloud);
    hypothesis.refine_planes();

    // step 2: generate face hypothesis (Section 4 of the paper, "Pairwise intersecting")
    easy3d::SurfaceMesh* mesh = hypothesis.generate();
    if (!mesh) {
        std::cerr << "failed generating candidate faces. Please check if the input point cloud has good planar segments" << std::endl;
        return nullptr;
    }
    // the data fitting and the point coverage of Section 5.1 (Equations 1, 2 and 5)
    hypothesis.compute_confidences(mesh, false);

    // step 3: face selection (Section 5.2 of the paper, the binary program of Equation 6)
    FaceSelection selector(point_cloud, mesh);
    selector.optimize(&hypothesis, solver, data_fitting, model_coverage, model_complexity, polygonalize);

    if (mesh->n_faces() == 0) {
        std::cerr << "optimization failed: result has no face" << std::endl;
        return nullptr;
    }
    // now we don't need the point cloud anymore, and it can be deleted
    return mesh;
}
