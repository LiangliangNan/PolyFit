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


#ifndef POLYFIT_METHOD_GLOBAL_H
#define POLYFIT_METHOD_GLOBAL_H


#include <method/method_common.h>

#include <string>


namespace Method {


	/** @brief The weight of the data fitting term of the reconstruction. */
	extern METHOD_API double weight_data_fitting;

	/** @brief The weight of the model coverage term of the reconstruction. */
	extern METHOD_API double weight_model_coverage;

	/** @brief The weight of the model complexity term of the reconstruction. */
	extern METHOD_API double weight_model_complexity;


	/** @brief The squared distance under which two vertices are the same vertex. */
	extern METHOD_API double snap_sqr_distance_threshold;


	//________________ progress of a long computation ____________________

	/**
	 * @brief The type of the progress callback: a value between 0 and 1.
	 * @details The method reports its progress to this callback. The application can show the
	 *      value, for example in a progress bar, and redraw its window while the computation
	 *      runs. The callback may be nullptr.
	 */
	typedef void (*ProgressCallback)(float progress);

	/**
	 * @brief Sets the function that receives the progress of the method.
	 * @param callback The callback. nullptr removes the callback.
	 */
	METHOD_API void set_progress_callback(ProgressCallback callback);

	/**
	 * @brief Reports the progress of a long computation to the callback.
	 * @param progress The progress, between 0 and 1.
	 */
	METHOD_API void report_progress(float progress);


	//________________ names of the facet attributes ____________________

	/** @brief The name of the facet attribute that holds the vertex group of a facet (the planar
	 *      segment s_i of the paper that the facet lies on). */
	extern METHOD_API std::string facet_attrib_supporting_vertex_group;

	/** @brief The name of the facet attribute that holds the number of points of a facet. This is
	 *      support(f) of Equation 2 in the paper. */
	extern METHOD_API std::string facet_attrib_supporting_point_num;

	/** @brief The name of the facet attribute that holds the area of a facet. This is area(f) of
	 *      Equation 5 in the paper. */
	extern METHOD_API std::string facet_attrib_facet_area;

	/** @brief The name of the facet attribute that holds the covered area of a facet. This is the
	 *      area of the α-shape mesh of the facet, area(Mα), in Equation 5 of the paper. */
	extern METHOD_API std::string facet_attrib_covered_area;

}


#endif  // POLYFIT_METHOD_GLOBAL_H
