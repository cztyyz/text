#ifndef __Solution__
#define __Solution__
#include <string>
#include "Variable.h"
class Solution {
public:
	std::string solution_type_;
	int number_of_objectives_;
	int number_of_variables_;
	int number_of_constraints_;
	double* objectives_;
	double fitness_;
	bool marked_;
	int number_of_violated_constraints_;
	double overall_constraint_violation_degree_;
	int location_;
	int dominance_ranking_;
	double crowding_distance_;
	double modified_crowding_distance_;
	double knn_density_;
	double hv_contribution_;
	double distance_to_solution_set_;
	int survive_time_;
	Variable** variables_;
	std::vector<Solution*>sub_solutions;
	Solution();
	Solution(int number_of_objectives);
	Solution(int number_of_variables, int number_of_objectives, int number_of_constraints = 0);
	virtual ~Solution();
	virtual Variable** copy_variables(Variable** vars);
	virtual double get_value(int index);
	virtual void set_value(int index, double value);
	virtual double get_lower_bound(int index);
	virtual double get_upper_bound(int index);
	virtual int get_number_of_decision_variables();
	virtual int size();
	virtual void clear();
	virtual std::string to_string();
	virtual Solution* __copy__();
};
#endif


#ifndef __FloatSolution__
#define __FloatSolution__
#include <string>
#include "Variable.h"
class FloatSolution :public Solution {
public:
	FloatSolution();
	FloatSolution(int number_of_objectives);
	FloatSolution(int number_of_variables, int number_of_objectives, int number_of_constraints = 0);
	~FloatSolution();
	Variable** copy_variables(Variable** vars);
	double get_value(int index);
	void set_value(int index, double value);
	double get_lower_bound(int index);
	double get_upper_bound(int index);
	int get_number_of_decision_variables();
	int size();
	Solution* __copy__();
};
#endif


#ifndef __PermutationSolution__
#define __PermutationSolution__
#include <string>
#include "Variable.h"
class PermutationSolution :public Solution {
public:
	PermutationSolution();
	PermutationSolution(int number_of_objectives);
	PermutationSolution(int number_of_variables, int number_of_objectives, int number_of_constraints = 0);
	~PermutationSolution();
	Variable** copy_variables(Variable** vars);
	double get_value(int index);
	void set_value(int index, double value);
	double get_lower_bound(int index);
	double get_upper_bound(int index);
	int get_number_of_decision_variables();
	int size();
	Solution* __copy__();
};
#endif


#ifndef __IntegerSolution__
#define __IntegerSolution__
#include <string>
#include "Variable.h"
class IntegerSolution :public Solution {
public:
	IntegerSolution();
	IntegerSolution(int number_of_objectives);
	IntegerSolution(int number_of_variables, int number_of_objectives, int number_of_constraints = 0);
	~IntegerSolution();
	Variable** copy_variables(Variable** vars);
	double get_value(int index);
	void set_value(int index, double value);
	double get_lower_bound(int index);
	double get_upper_bound(int index);
	int get_number_of_decision_variables();
	int size();
	Solution* __copy__();
};
#endif


#ifndef __BinaryArraySolution__
#define __BinaryArraySolution__
#include <string>
#include "Variable.h"
class BinaryArraySolution :public Solution {
public:
	BinaryArraySolution();
	BinaryArraySolution(int number_of_objectives);
	BinaryArraySolution(int number_of_variables, int number_of_objectives, int number_of_constraints = 0);
	~BinaryArraySolution();
	Variable** copy_variables(Variable** vars);
	double get_value(int index);
	void set_value(int index, double value);
	double get_lower_bound(int index);
	double get_upper_bound(int index);
	int get_number_of_decision_variables();
	int size();
	Solution* __copy__();
};
#endif


#ifndef __BinaryRealArraySolution__
#define __BinaryRealArraySolution__
#include <string>
#include "Variable.h"
class BinaryRealArraySolution :public Solution {
public:
	BinaryRealArraySolution();
	BinaryRealArraySolution(int number_of_objectives);
	BinaryRealArraySolution(int number_of_variables, int number_of_objectives, int number_of_constraints = 0);
	~BinaryRealArraySolution();
	Variable** copy_variables(Variable** vars);
	double get_value(int index);
	void set_value(int index, double value);
	double get_lower_bound(int index);
	double get_upper_bound(int index);
	int get_number_of_decision_variables();
	int size();
	Solution* __copy__();
};
#endif


#ifndef __RealArraySolution__
#define __RealArraySolution__
#include <string>
#include "Variable.h"
class RealArraySolution :public Solution {
public:
	RealArraySolution();
	RealArraySolution(int number_of_objectives);
	RealArraySolution(int number_of_variables, int number_of_objectives, int number_of_constraints = 0);
	~RealArraySolution();
	Variable** copy_variables(Variable** vars);
	double get_value(int index);
	void set_value(int index, double value);
	double get_lower_bound(int index);
	double get_upper_bound(int index);
	int get_number_of_decision_variables();
	int size();
	Solution* __copy__();
};
#endif


#ifndef __CompositeSolution__
#define __CompositeSolution__
#include <string>
#include "Variable.h"
class CompositeSolution :public Solution {
public:
	CompositeSolution();
	CompositeSolution(int number_of_objectives);
	CompositeSolution(std::vector<Solution*>solutions);
	~CompositeSolution();
	int get_number_of_decision_variables();
	int size();
	std::string to_string();
	Solution* __copy__();
};
#endif