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


#ifndef POLYFIT_FACE_SELECTION_H
#define POLYFIT_FACE_SELECTION_H

#include <method/method_common.h>

#include <solver/linear_program.h>
#include <solver/linear_program_solver.h>

#include <easy3d/core/plane.h>
#include <easy3d/core/point_cloud.h>
#include <easy3d/core/surface_mesh.h>
#include <easy3d/core/vertex_group.h>

#include <map>
#include <set>
#include <string>
#include <vector>


class HypothesisGenerator;


/**
 * @brief Selects the faces of the candidate model that form the output surface.
 * @details The class formulates the selection as a binary linear program and solves it. The
 *      objective has three terms: the data fitting (Equations 1 and 2 of the paper), the model
 *      coverage (Equation 5) and the model complexity (Equation 4). One variable per candidate
 *      face tells if the face is selected. The program is Equation 6 of the paper, and its
 *      hard constraints make the result manifold and watertight: each edge of the model joins
 *      two selected faces, or no face.
 */
class METHOD_API FaceSelection
{
public:
	/**
	 * @brief Creates the selection for a point cloud and its candidate model.
	 * @param cloud The input point cloud.
	 * @param model The candidate faces, e.g. the result of HypothesisGenerator::generate().
	 */
	FaceSelection(easy3d::PointCloud* cloud, easy3d::SurfaceMesh* model);

	/**
	 * @brief Destroys the selection. The point cloud and the model are not deleted.
	 */
	~FaceSelection() {}

	/**
	 * @brief Selects the faces and writes the result into the model.
	 * @details It minimizes λ_f·E_f + λ_m·E_m + λ_c·E_c (Equation 6 of the paper) and then
	 *      deletes the faces that are not selected. The remaining model has no boundary. Its
	 *      faces can then be merged with the Polygonalizer.
	 * @param generator The generator that produced the candidate faces. It gives the adjacency
	 *      of the faces and the point confidences.
	 * @param solver_name The solver for the linear program.
	 * @param data_fitting The weight of the data fitting term.
	 * @param model_coverage The weight of the model coverage term.
	 * @param model_complexity The weight of the model complexity term.
	 * @param polygonalize True to merge the selected faces that originate from the same plane into
	 *		one polygonal face (see Polygonalizer). The model keeps its faces if the merging fails.
	 * @return True on success, false on failure.
	 */
	bool optimize(HypothesisGenerator *generator,
	              LinearProgramSolver::SolverName solver_name,  // solver name
	              double data_fitting,       // weight for data fitting term
	              double model_coverage,     // weight for model coverage term
	              double model_complexity,   // weight for model complexity term
	              bool polygonalize = true   // merge the faces originating from the same plane
	);

protected:
	/**
	 * @brief Orients the selected faces consistently outwards.
	 * @details A binary program reverses the faces that walk along an edge in the same direction
	 *      as the face next to them (it needs one variable per face). Each face is then also tried
	 *      with the opposite side as a whole, and the side that gives a positive signed volume is
	 *      kept, because that is the side on which the normals point outwards. A model with a
	 *      boundary is left as it is, because the volume of such a model says nothing about the
	 *      side.
	 * @param generator The generator that produced the candidate faces.
	 * @param solver_name The solver for the binary program.
	 */
	void re_orient(HypothesisGenerator* generator, LinearProgramSolver::SolverName solver_name);

private:
	easy3d::PointCloud*  cloud_;
	easy3d::SurfaceMesh* model_;

	LinearProgram	program_;

	easy3d::SurfaceMesh::FaceProperty<easy3d::VertexGroup*>	facet_attrib_supporting_vertex_group_;
	easy3d::SurfaceMesh::FaceProperty<double>		facet_attrib_supporting_point_num_;
	easy3d::SurfaceMesh::FaceProperty<double>		facet_attrib_facet_area_;
	easy3d::SurfaceMesh::FaceProperty<double>		facet_attrib_covered_area_;

	easy3d::SurfaceMesh::FaceProperty<easy3d::Plane3*>					facet_attrib_supporting_plane_;
	easy3d::SurfaceMesh::VertexProperty< std::set<easy3d::Plane3*> >	vertex_source_planes_;
	easy3d::SurfaceMesh::HalfedgeProperty< std::set<easy3d::Plane3*> >	edge_source_planes_;
};

#endif  // POLYFIT_FACE_SELECTION_H
