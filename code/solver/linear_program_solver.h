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


#ifndef POLYFIT_LINEAR_PROGRAM_SOLVER_H
#define POLYFIT_LINEAR_PROGRAM_SOLVER_H

#include <solver/solver_common.h>
#include <solver/linear_program.h>

#include <vector>


/**
 * @brief Solves a linear (or mixed integer) program with an external solver.
 * @details The class copies the program into the solver, runs the solver and takes the solution
 *      back. The values of the result are also stored in the variables of the program.
 */
class SOLVER_API LinearProgramSolver
{
public:
	/** @brief The solvers that the class can use. */
	enum SolverName {
		DEFAULT,	// Gurobi when this machine can use it, HiGHS otherwise
		GUROBI,		// commercial, and needs a licence; a build without Gurobi cannot use it
		HIGHS,		// part of the source code, so it always works
		SCIP,		// part of the source code, so it always works
//		GLPK,		// removed in this version (too slow)
//		LPSOLVE,	// removed in this version (too slow)
	};

public:
	/**
	 * @brief Creates a solver. Nothing is solved before a call to solve().
	 */
	LinearProgramSolver();

	/**
	 * @brief Destroys the solver.
	 */
	~LinearProgramSolver();

	// A copy would share the values of the result: one instance is one solver run.
	LinearProgramSolver(const LinearProgramSolver&) = delete;
	LinearProgramSolver& operator=(const LinearProgramSolver&) = delete;

	/**
	 * @brief Tells if a solver can be used on this machine.
	 * @details SCIP is part of the source code. Gurobi needs a licence, which is read when its
	 *      environment is created; the environment is created once and is shared with the runs.
	 * @param solver The solver.
	 * @return True if the solver can solve a program on this machine.
	 */
	static bool is_available(SolverName solver);

	/**
	 * @brief Solves the problem.
	 * @details The SCIP solver is slower than Gurobi but acceptable. GLPK and LPSOLVE may be too
	 *      slow or even fail for large problems; if you have a really large problem, you may
	 *      consider using Gurobi (it needs a licence).
	 * @param program The problem. It is not modified, except that the variables receive the
	 *      values of the solution.
	 * @param solver The solver to use. DEFAULT asks for the best solver that this machine can use,
	 *      which is Gurobi when it is installed with a valid licence and HiGHS otherwise.
	 * @return False if the solver failed.
	 */
	bool solve(const LinearProgram* program, SolverName solver);

	/**
	 * @brief Returns the values of the variables found by the solver.
	 * @details The values can also be read with Variable::solution_value(). Each entry of the
	 *      result belongs to the variable with the same index in the program.
	 * @return The values. They are valid only if the solver succeeded.
	 */
	const std::vector<double>& solution() const { return *result_; }

	/**
	 * @brief Returns the value of the objective function found by the solver.
	 * @details The constant term is not included in the value.
	 * @return The objective value. It is valid only if the solver succeeded.
	 */
	double objective_value() const { return objective_value_; }

private:
	bool check_program(const LinearProgram* program) const;
	void upload_solution(const LinearProgram* program);

#ifdef HAS_GUROBI
	/** @brief Tells if the licence of the Gurobi installed on this machine is valid. */
	static bool _gurobi_license_is_valid();
	/** @brief Builds the problem in Gurobi, solves it and takes the solution back. */
	bool _solve_GUROBI(const LinearProgram* program);
#endif

	/** @brief Builds the problem in HiGHS, solves it and takes the solution back. */
	bool _solve_HiGHS(const LinearProgram* program);

	/** @brief Builds the problem in SCIP, solves it and takes the solution back. */
	bool _solve_SCIP(const LinearProgram* program);

//	bool _solve_GLPK(const LinearProgram* program);
//	bool _solve_LPSOLVE(const LinearProgram* program);

private:
	// The values are behind a pointer, so that this exported class has no standard container
	// member. MSVC then does not warn about the DLL interface of the class (C4251).
	std::vector<double>*	result_;
	double				objective_value_;
};

#endif  // POLYFIT_LINEAR_PROGRAM_SOLVER_H
