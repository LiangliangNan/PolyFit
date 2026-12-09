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

#ifndef _FACE_SELECTION_H_
#define _FACE_SELECTION_H_

#include <method/method_common.h>
#include <method/types.h>
#include <method/vertex_group.h>

#include <solver/linear_program.h>
#include <solver/linear_program_solver.h>

#include <easy3d/core/point_cloud.h>
#include <easy3d/core/surface_mesh.h>

#include <map>
#include <set>
#include <string>
#include <vector>


class HypothesisGenerator;


// to determine if a face should be selected or not
class METHOD_API FaceSelection
{
public:
	FaceSelection(easy3d::PointCloud* cloud, easy3d::SurfaceMesh* model);
	~FaceSelection() {}

    // returns true on success, false on failure
    bool optimize(HypothesisGenerator *generator,
                  LinearProgramSolver::SolverName solver_name,  // solver name
                  double data_fitting,       // weight for data fitting term
                  double model_coverage,     // weight for model coverage term
                  double model_complexity    // weight for model complexity term)
    );

protected:
    // NOTE: the adjacency is the one extracted after the face optimization step
    void re_orient(HypothesisGenerator* generator, LinearProgramSolver::SolverName solver_name);

private:
	easy3d::PointCloud*  cloud_;
	easy3d::SurfaceMesh* model_;

	LinearProgram	program_;

	easy3d::SurfaceMesh::FaceProperty<VertexGroup*>	facet_attrib_supporting_vertex_group_;
	easy3d::SurfaceMesh::FaceProperty<double>		facet_attrib_supporting_point_num_;
	easy3d::SurfaceMesh::FaceProperty<double>		facet_attrib_facet_area_;
	easy3d::SurfaceMesh::FaceProperty<double>		facet_attrib_covered_area_;

	easy3d::SurfaceMesh::FaceProperty<Plane3d*>					facet_attrib_supporting_plane_;
	easy3d::SurfaceMesh::VertexProperty< std::set<Plane3d*> >	vertex_source_planes_;
	easy3d::SurfaceMesh::HalfedgeProperty< std::set<Plane3d*> >	edge_source_planes_;
};

#endif
