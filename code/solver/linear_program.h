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


#ifndef POLYFIT_LINEAR_PROGRAM_H
#define POLYFIT_LINEAR_PROGRAM_H

#include <solver/solver_common.h>

#include <string>
#include <vector>
#include <unordered_map>


class LinearProgram;


/**
 * @brief The base class of the elements of a program: its variables, expressions and
 *      constraints.
 * @details An element belongs to one program only. It has a name and an index in that program.
 */
class SOLVER_API ProgramElement
{
public:
	/**
	 * @brief Creates an element of a program.
	 * @param program The program that owns the element. It must stay alive.
	 * @param name The name of the element.
	 * @param idx The index of the element in the program.
	 */
	ProgramElement(LinearProgram* program, const std::string& name = "", int idx = 0) : program_(program), name_(name), index_(idx) {}

	/** @brief Returns the name of the element. */
	const std::string& name() const { return name_; }

	/** @brief Sets the name of the element. */
	void set_name(const std::string& n) { name_ = n; }

	/** @brief Returns the index of the element in the program. */
	int index() const { return index_; }

	/** @brief Sets the index of the element in the program. */
	void set_index(int idx) { index_ = idx; }

	/** @brief Returns the program that owns the element. */
	const LinearProgram* program() const { return program_; }

	/** @brief Returns the program that owns the element. */
	LinearProgram* program() { return program_; }

private:
	LinearProgram * program_; // the program the owns this element
	std::string		name_;
	int				index_;
};


/**
 * @brief The lower and upper bound of a variable, an expression or a constraint.
 */
class SOLVER_API Bound
{
public:
	/** @brief The kind of bound: one value, or two values. */
	enum BoundType { FIXED, LOWER, UPPER, DOUBLE, FREE };

public:
	/**
	 * @brief Creates a bound.
	 * @param bt The kind of bound.
	 * @param lb The lower bound.
	 * @param ub The upper bound.
	 */
	Bound(BoundType bt = FREE, double lb = -infinity(), double ub = +infinity());

	/** @brief Returns the kind of bound. */
	BoundType bound_type() const { return bound_type_; }

	/**
	 * @brief Sets the two bounds of a known kind.
	 * @param type The kind of bound.
	 * @param lb The lower bound.
	 * @param ub The upper bound.
	 */
	void set_bounds(BoundType type, double lb, double ub);

	/**
	 * @brief Sets the single value of a FIXED, LOWER or UPPER bound.
	 * @param type The kind of bound.
	 * @param value The value of the bound.
	 */
	void set_bound(BoundType type, double value);

	/**
	 * @brief Sets two bounds; the kind of bound is determined from the values.
	 * @param lb The lower bound.
	 * @param ub The upper bound.
	 */
	void set_bounds(double lb, double ub);

	/**
	 * @brief Returns the single value of a FIXED, LOWER or UPPER bound.
	 */
	double get_bound() const;

	/**
	 * @brief Returns the two bounds.
	 * @param lb The lower bound.
	 * @param ub The upper bound.
	 */
	void   get_bounds(double& lb, double& ub) const;

	/** @brief Returns the value that means "no bound". */
	static double infinity();

private:
	BoundType	bound_type_;
	double		lower_bound_;
	double		upper_bound_;

	static double infinity_;
};


/**
 * @brief A variable of a program: a value, a type and a bound.
 */
class SOLVER_API Variable : public Bound, public ProgramElement
{
public:
	/** @brief The type of a variable. */
	enum VariableType { CONTINUOUS, INTEGER, BINARY };

public:
	/**
	 * @brief Creates a variable of a program.
	 * @param program The program that owns the variable. It must stay alive.
	 * @param t The type of the variable.
	 */
	Variable(LinearProgram* program, VariableType t = CONTINUOUS);

	/** @brief Returns the type of the variable. */
	VariableType variable_type() const { return variable_type_; }

	/** @brief Sets the type of the variable. */
	void set_variable_type(VariableType t);

	/**
	 * @brief Returns the value of the variable in the solution of the program.
	 * @details The value is valid only if the solver succeeded.
	 * @param rounded If true, and the variable is integer, the value is rounded to the nearest
	 *      integer.
	 * @return The value of the variable.
	 */
	double solution_value(bool rounded = false) const;

protected:
	friend class LinearProgramSolver;
	void set_solution_value(double value) { solution_value_ = value; }

private:
	VariableType variable_type_;
	double		 solution_value_;
};


/**
 * @brief A linear expression: a sum of a coefficient times a variable.
 */
class SOLVER_API LinearExpression : public ProgramElement
{
public:
	/**
	 * @brief Creates an expression of a program.
	 * @param program The program that owns the expression. It must stay alive.
	 */
	LinearExpression(LinearProgram* program);

	/**
	 * @brief Adds a coefficient to the expression.
	 * @details A coefficient of a variable that is already in the expression is added to the
	 *      coefficient of that variable.
	 * @param var_index The index of the variable.
	 * @param coeff The coefficient.
	 */
	void add_coefficient(int var_index, double coeff);

	/** @brief Returns the coefficients of the expression, by variable index. */
	const std::unordered_map<int, double>& coefficients() const { return coefficients_; }

	/**
	 * @brief Returns the value of the expression in the solution of the program.
	 * @details The value is valid only if the solver succeeded.
	 * @param rounded If true, the values of the integer variables are rounded to the nearest
	 *      integer.
	 * @return The value of the expression.
	 */
	double solution_value(bool rounded = false) const;

	/** @brief Removes all the coefficients of the expression. */
	void clear() { coefficients_.clear(); }

private:
	std::unordered_map<int, double>	coefficients_;
};


/**
 * @brief A linear constraint: a linear expression with a bound.
 */
class SOLVER_API LinearConstraint : public LinearExpression, public Bound
{
public:
	/**
	 * @brief Creates a constraint of a program.
	 * @param program The program that owns the constraint. It must stay alive.
	 * @param bt The kind of bound of the constraint.
	 * @param lb The lower bound.
	 * @param ub The upper bound.
	 */
	LinearConstraint(LinearProgram* program, LinearConstraint::BoundType bt, double lb, double ub);
};


/**
 * @brief The objective function of a program: a linear expression and its sense.
 */
class SOLVER_API LinearObjective : public LinearExpression
{
public:
	/** @brief The sense of the objective. */
	enum Sense { MINIMIZE, MAXIMIZE, UNDEFINED };

public:
	/**
	 * @brief Creates the objective of a program.
	 * @param program The program that owns the objective. It must stay alive.
	 * @param s The sense of the objective.
	 */
	LinearObjective(LinearProgram* program, Sense s);

	/** @brief Sets the sense of the objective. */
	void set_sense(Sense s) { sense_ = s; }

	/** @brief Returns the sense of the objective. */
	Sense sense() const { return sense_; }

private:
	Sense sense_;
};


/**
 * @brief A linear program: variables, constraints and one objective.
 * @details The program owns its elements. They are created by the create_*() functions, and
 *      deleted by the program. A solver copies the program and returns the values of the
 *      variables.
 */
class SOLVER_API LinearProgram
{
public:
	/** @brief Creates an empty program, without objective. */
	LinearProgram();

	/** @brief Deletes the variables, the constraints and the objective. */
	~LinearProgram();

	/** @brief Returns the name of the program. */
	const std::string& name() const { return name_; }

	/** @brief Sets the name of the program. */
	void set_name(const std::string& name) { name_ = name; }

	//////////////////////////////////////////////////////////////////////////

	/**
	 * @brief Creates a variable, adds it to the program and returns it.
	 * @details When the name is empty, the variable gets a default name (e.g. x0, x1...).
	 * @param vt The type of the variable.
	 * @param bt The kind of bound of the variable.
	 * @param lb The lower bound.
	 * @param ub The upper bound.
	 * @param name The name of the variable.
	 * @return The new variable, which the program owns.
	 */
	Variable* create_variable(
		Variable::VariableType vt = Variable::CONTINUOUS,
		Variable::BoundType bt = Variable::FREE,
		double lb = -Variable::infinity(),
		double ub = +Variable::infinity(),
		const std::string& name = ""
		);

	/**
	 * @brief Creates a set of continuous variables and adds them to the program.
	 * @details The variables get default names (e.g. x0, x1...) and the bound FREE.
	 * @param n The number of variables.
	 * @return The new variables, which the program owns.
	 */
	std::vector<Variable*> create_n_variables(std::size_t n);

	/**
	 * @brief Creates a constraint, adds it to the program and returns it.
	 * @details When the name is empty, the constraint gets a default name (e.g. c0, c1...).
	 * @param bt The kind of bound of the constraint.
	 * @param lb The lower bound.
	 * @param ub The upper bound.
	 * @param name The name of the constraint.
	 * @return The new constraint, which the program owns.
	 */
	LinearConstraint* create_constraint(
		LinearConstraint::BoundType bt = Variable::FREE,
		double lb = -Variable::infinity(),
		double ub = +Variable::infinity(),
		const std::string& name = ""
	);

	/**
	 * @brief Creates a set of constraints and adds them to the program.
	 * @details The constraints get default names (e.g. c0, c1...) and the bound FREE.
	 * @param n The number of constraints.
	 * @return The new constraints, which the program owns.
	 */
	std::vector<LinearConstraint*> create_n_constraints(std::size_t n);

	/**
	 * @brief Creates the objective function of the program.
	 * @details A program has one objective. A new call replaces the old objective.
	 * @param sense The sense of the objective.
	 * @return The new objective, which the program owns.
	 */
	LinearObjective* create_objective(LinearObjective::Sense sense = LinearObjective::MINIMIZE);

	//////////////////////////////////////////////////////////////////////////

	/** @brief Returns the number of variables of the program. */
	std::size_t num_variables() const { return variables_.size(); }

	/** @brief Returns the variables of the program. */
	const std::vector<Variable*>& variables() const { return variables_; }

	/** @brief Returns the variables of the program. */
	std::vector<Variable*>& variables() { return variables_; }

	/** @brief Returns the number of constraints of the program. */
	std::size_t num_constraints() const { return constraints_.size(); }

	/** @brief Returns the constraints of the program. */
	const std::vector<LinearConstraint*>& constraints() const { return constraints_; }

	/** @brief Returns the constraints of the program. */
	std::vector<LinearConstraint*>& constraints() { return constraints_; }

	/** @brief Returns the objective of the program. It is nullptr when there is none. */
	const LinearObjective* objective() const;

	/** @brief Returns the objective of the program. It is nullptr when there is none. */
	LinearObjective* objective();

	//////////////////////////////////////////////////////////////////////////

	/** @brief Returns the number of continuous variables of the program. */
	std::size_t num_continuous_variables() const;

	/** @brief Returns the number of integer variables of the program. */
	std::size_t num_integer_variables() const;

	/** @brief Returns the number of binary variables of the program. */
	std::size_t num_binary_variables() const;

	/** @brief Returns true if all the variables are continuous. */
	bool is_continuous() const;

	/** @brief Returns true if the program is a mixed integer program. */
	bool is_mix_integer_program() const;

	/** @brief Returns true if the program is an integer program. */
	bool is_integer_program() const;

	/** @brief Returns true if the program is a binary program. */
	bool is_binary_program() const;
	
	//////////////////////////////////////////////////////////////////////////

	/** @brief Deletes all the variables, the constraints and the objective. */
	void clear();

	//////////////////////////////////////////////////////////////////////////

		/**
	 * @brief Reads a problem from a file.
	 * @details The format follows the extension of the file:
	 *      - "lp": CPLEX LP format, with linear and quadratic constraints and objective,
	 *        special ordered sets of type 1 and 2, indicators on linear constraints, and
	 *        semi-continuous variables;
	 *      - "mps": MPS format (see http://en.wikipedia.org/wiki/MPS_%28format%29);
	 *      - "cip": SCIP cip format, the only SCIP format that can hold all constraints.
	 * @param file_name The name of the file.
	 * @return True on success, false on failure.
	 */
	bool load(const std::string& file_name);

	/**
	 * @brief Writes the problem into a file.
	 * @details The format follows the extension of the file (see load()).
	 * @param file_name The name of the file.
	 * @param use_simple_name True to write simple names (e.g. x0, x1... and c0, c1...)
	 *      instead of the original names.
	 * @return True on success, false on failure.
	 */
	bool save(const std::string& file_name, bool use_simple_name = false) const;
	
private:
	std::string			name_;
	LinearObjective*	objective_;

	std::vector<Variable*>			variables_;
	std::vector<LinearConstraint*>	constraints_;
};


#endif  // POLYFIT_LINEAR_PROGRAM_H
