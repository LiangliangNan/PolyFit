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


#include <solver/linear_program_solver.h>
#include <easy3d/util/logging.h>
#include <Highs.h>

#include <iostream>


namespace {

/** @brief Returns the value of a bound as HiGHS reads it: no bound becomes infinity. */
double highs_bound(double value) {
	if (value <= -1e30)
		return -kHighsInf;
	if (value >= 1e30)
		return kHighsInf;
	return value;
}

}


bool LinearProgramSolver::_solve_HiGHS(const LinearProgram* program) {
	try {
		if (!check_program(program))
			return false;

		Highs highs;
		highs.setOptionValue("output_flag", false);

		// The same tolerances as the SCIP solver, so that the models can be compared.
		highs.setOptionValue("primal_feasibility_tolerance", 1e-7);
		highs.setOptionValue("dual_feasibility_tolerance", 1e-7);
		highs.setOptionValue("mip_rel_gap", 1e-4);

		// HiGHS explores the branch-and-bound tree with several threads. The number of threads
		// follows the machine (the default value 0 of the option "threads").
		highs.setOptionValue("parallel", "on");

		const std::vector<Variable*>& variables = program->variables();
		const std::vector<LinearConstraint*>& constraints = program->constraints();

		// The model is built with the column and row functions of HiGHS, which keep the indices
		// right. A matrix that is passed as a whole is silently cut when an index is off.
		const std::size_t num_cols = variables.size();
		const std::size_t num_rows = constraints.size();

		std::vector<double> costs(num_cols, 0.0);
		std::vector<double> col_lower(num_cols, 0.0);
		std::vector<double> col_upper(num_cols, kHighsInf);
		std::vector<HighsVarType> integrality(num_cols, HighsVarType::kContinuous);
		for (std::size_t i = 0; i < num_cols; ++i) {
			const Variable* var = variables[i];

			double lb, ub;
			var->get_bounds(lb, ub);
			col_lower[i] = highs_bound(lb);
			col_upper[i] = highs_bound(ub);

			if (var->variable_type() != Variable::CONTINUOUS)
				integrality[i] = HighsVarType::kInteger;
		}

		// objective
		const LinearObjective* objective = program->objective();
		const std::unordered_map<int, double>& obj_coeffs = objective->coefficients();
		for (auto it = obj_coeffs.begin(); it != obj_coeffs.end(); ++it)
			costs[static_cast<std::size_t>(it->first)] = it->second;
		bool minimize = (objective->sense() == LinearObjective::MINIMIZE);

		// constraints, row by row
		std::vector<double> row_lower(num_rows, -kHighsInf);
		std::vector<double> row_upper(num_rows, kHighsInf);
		std::vector<HighsInt> starts(num_rows);
		std::vector<HighsInt> indices;
		std::vector<double> values;
		for (std::size_t i = 0; i < num_rows; ++i) {
			const LinearConstraint* c = constraints[i];

			double lb, ub;
			c->get_bounds(lb, ub);
			row_lower[i] = highs_bound(lb);
			row_upper[i] = highs_bound(ub);

			starts[i] = static_cast<HighsInt>(indices.size());
			const std::unordered_map<int, double>& coeffs = c->coefficients();
			for (auto it = coeffs.begin(); it != coeffs.end(); ++it) {
				indices.push_back(static_cast<HighsInt>(it->first));
				values.push_back(it->second);
			}
		}

		HighsStatus call = highs.addCols(static_cast<HighsInt>(num_cols), costs.data(),
		                                 col_lower.data(), col_upper.data(),
		                                 0, nullptr, nullptr, nullptr);
		if (call != HighsStatus::kError)
			call = highs.addRows(static_cast<HighsInt>(num_rows), row_lower.data(), row_upper.data(),
			                     static_cast<HighsInt>(indices.size()), starts.data(),
			                     indices.data(), values.data());
		if (call != HighsStatus::kError)
			call = highs.changeColsIntegrality(0, static_cast<HighsInt>(num_cols) - 1,
			                                   integrality.data());
		if (call != HighsStatus::kError)
			call = highs.changeObjectiveSense(minimize ? ObjSense::kMinimize : ObjSense::kMaximize);
		if (call == HighsStatus::kError) {
			std::cerr << "HiGHS did not take the model: " << highs.highsStatusToString(call) << std::endl;
			return false;
		}

		LOG(INFO) << "using the HiGHS solver (version " << HIGHS_VERSION_MAJOR << "."
		          << HIGHS_VERSION_MINOR << "." << HIGHS_VERSION_PATCH << ")";
		call = highs.run();
		if (call == HighsStatus::kError) {
			std::cerr << "HiGHS failed to solve the model: " << highs.highsStatusToString(call) << std::endl;
			return false;
		}

		const HighsModelStatus status = highs.getModelStatus();
		switch (status) {
		case HighsModelStatus::kOptimal:
		case HighsModelStatus::kObjectiveBound:
		case HighsModelStatus::kSolutionLimit:
		case HighsModelStatus::kTimeLimit:
		case HighsModelStatus::kIterationLimit: {
			// A feasible solution exists, even when the search stopped at a limit.
			const HighsSolution& sol = highs.getSolution();
			if (!sol.value_valid || sol.col_value.size() != num_cols) {
				std::cerr << "HiGHS found no solution: " << highs.modelStatusToString(status) << std::endl;
				return false;
			}
			objective_value_ = highs.getInfo().objective_function_value;
			*result_ = sol.col_value;
			upload_solution(program);
			return true;
		}
		case HighsModelStatus::kInfeasible:
			std::cerr << "model was infeasible" << std::endl;
			return false;
		case HighsModelStatus::kUnbounded:
			std::cerr << "model was unbounded" << std::endl;
			return false;
		case HighsModelStatus::kUnboundedOrInfeasible:
			std::cerr << "model was either infeasible or unbounded" << std::endl;
			return false;
		default:
			std::cerr << "aborted with status: " << highs.modelStatusToString(status) << std::endl;
			return false;
		}
	}
	catch (const std::exception& e) {
		LOG(ERROR) << "HiGHS: " << e.what() << std::endl;
	}
	catch (...) {
		std::cerr << "Exception during optimization" << std::endl;
	}

	return false;
}
