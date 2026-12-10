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


#include <method/method_global.h>


namespace Method {

	double weight_data_fitting = 0.43;
	double weight_model_coverage = 0.27;
	double weight_model_complexity = 0.30;

	double snap_sqr_distance_threshold = 1e-14;

	//________________ progress of a long computation ____________________

	static ProgressCallback progress_callback = nullptr;

	void set_progress_callback(ProgressCallback callback) {
		progress_callback = callback;
	}

	void report_progress(float progress) {
		if (progress_callback)
			progress_callback(progress);
	}

	//________________ names for various quality measures ____________________

	std::string facet_attrib_supporting_vertex_group = "facet_supporting_vertex_group";
	std::string facet_attrib_supporting_point_num = "facet_supporting_point_num";
	std::string facet_attrib_facet_area = "facet_area";
	std::string facet_attrib_covered_area = "facet_covered_area";


}
