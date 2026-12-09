#ifndef _METHOD_GLOBAL_H_
#define _METHOD_GLOBAL_H_


#include <method/method_common.h>

#include <string>


namespace Method {

	extern METHOD_API double weight_data_fitting;
	extern METHOD_API double weight_model_coverage;
	extern METHOD_API double weight_model_complexity;

	extern METHOD_API double snap_sqr_distance_threshold;

	//________________ names for various quality measures ____________________

	//________________ progress of a long computation ____________________

	// The progress (0..1) of a long computation. The application can set a callback to show it,
	// for example in a progress bar, and to redraw its window while the computation runs. The
	// callback may be nullptr.
	typedef void (*ProgressCallback)(float progress);

	METHOD_API void set_progress_callback(ProgressCallback callback);

	METHOD_API void report_progress(float progress);


	extern METHOD_API std::string facet_attrib_supporting_vertex_group;
	extern METHOD_API std::string facet_attrib_supporting_point_num;
	extern METHOD_API std::string facet_attrib_facet_area;
	extern METHOD_API std::string facet_attrib_covered_area;

}


#endif