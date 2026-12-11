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


#ifndef POLYFIT_RECONSTRUCTION_H
#define POLYFIT_RECONSTRUCTION_H

#include <method/method_common.h>

#include <solver/linear_program_solver.h>

#include <easy3d/core/point_cloud.h>
#include <easy3d/core/surface_mesh.h>

/**
 * @brief Reconstruct a general polygonal mesh from a point cloud using PolyFit.
 * @details This function achieves reconstruction in a single function call. If you want to access the intermediate
 *      steps, you should use the HypothesisGenerator and FaceSelection classes.
 *      Check out the examples for these two use cases.
 *      For ore technical details, please refer to the paper.
 *              Liangliang Nan and Peter Wonka.
 *              PolyFit: Polygonal Surface Reconstruction from Point Clouds.
 *              ICCV 2017.
 *              https://3d.bk.tudelft.nl/liangliang/publications/2017/polyfit/polyfit.html
 * @param point_cloud input point cloud. Its vertex groups (see easy3d/core/vertex_group.h) are the planar segments.
 * @param solver solver name. Currently, only the Gurobi (requires a license) and SCIP solvers are provided.
 * @param data_fitting weight for data fitting term
 * @param model_coverage weight for model coverage term
 * @param model_complexity weight for model complexity term
 * @note Section 6 of the paper uses λ_f = 0.46, λ_c = 0.27 and λ_m = 0.27. The defaults here
 *      are 0.43, 0.27 and 0.30; the paper notes that weights in a wide range give the same
 *      results.
 */
METHOD_API easy3d::SurfaceMesh* reconstruct(
        easy3d::PointCloud *point_cloud,         // input point cloud
        LinearProgramSolver::SolverName solver,  // solver name
        float data_fitting = 0.43f,              // weight for data fitting term
        float model_coverage = 0.27f,            // weight for model coverage term
        float model_complexity = 0.3f,           // weight for model complexity term
        bool polygonalize = true                 // merge the faces originating from the same plane
);


#endif  // POLYFIT_RECONSTRUCTION_H
