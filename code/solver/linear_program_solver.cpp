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

#include <iostream>
#include <cmath>


LinearProgramSolver::LinearProgramSolver()
	: result_(new std::vector<double>())
{}


LinearProgramSolver::~LinearProgramSolver() {
	delete result_;
}


bool LinearProgramSolver::check_program(const LinearProgram* program) const {
	if (program->objective()->sense() == LinearObjective::UNDEFINED) {
		std::cerr << "incomplete objective: undefined objective sense." << std::endl;
		return false;
	}

	const std::vector<Variable*>& variables = program->variables();
	if (variables.empty()) {
		std::cerr << "variable set is empty" << std::endl;
		return false;
	}

	// TODO: check if multiple variables have the same name or index

	// TODO: check if multiple constraints have the same name or index

	return true;
}


void LinearProgramSolver::upload_solution(const LinearProgram* program) {
	std::vector<Variable*>& variables = const_cast<LinearProgram*>(program)->variables();
	for (std::size_t i = 0; i < variables.size(); ++i) {
		Variable* v = variables[i];
		v->set_solution_value((*result_)[i]);
		if (v->variable_type() != Variable::CONTINUOUS)
			(*result_)[i] = static_cast<int>(std::round((*result_)[i]));
	}
}


bool LinearProgramSolver::is_available(SolverName solver) {
	// SCIP and HiGHS are part of the source code, so they always work
	if (solver == DEFAULT || solver == SCIP || solver == HIGHS)
		return true;
#ifdef HAS_GUROBI
	if (solver == GUROBI)
		return _gurobi_license_is_valid();
#endif
	return false;		// this build has no Gurobi
}


bool LinearProgramSolver::solve(const LinearProgram* program, SolverName solver) {
	if (solver == SCIP)
		return _solve_SCIP(program);

#ifdef HAS_GUROBI
	// Both GUROBI and DEFAULT ask for Gurobi. It needs a valid license: without one, HiGHS does the work.
	if (solver == DEFAULT || solver == GUROBI) {
		if (_gurobi_license_is_valid())
			return _solve_GUROBI(program);
		LOG(WARNING) << "Gurobi installed but license is missing or expired. Using HiGHS instead." << std::endl;
	}
#else
	if (solver == GUROBI)
		LOG(WARNING) << "this build has no Gurobi. Using HiGHS instead." << std::endl;
#endif
	return _solve_HiGHS(program);
}

