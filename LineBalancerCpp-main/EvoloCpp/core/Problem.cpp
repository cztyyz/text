#include "Problem.h"

const int Problem::DEFAULT_PRECISSION = 16;
Problem::Problem() {
	problem_name_ = "Problem";
	number_of_constraints_ = 0;
	lower_bound_ = NULL;
	upper_bound_ = NULL;
	precision_ = NULL;
	length_ = NULL;
	optimality_found = false;
	g_best_ = NULL;
	random_ = new PseudoRandom();
}
Problem::~Problem() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
	if (precision_ != NULL) {
		delete[] precision_;
		precision_ = NULL;
	}
	if (length_ != NULL) {
		delete[] length_;
		length_ = NULL;
	}
	g_best_ = NULL;
	delete random_;
	random_ = NULL;
}
int Problem::get_number_of_variables() {
	return number_of_variables_;
}
int Problem::get_number_of_objectives() {
	return number_of_objectives_;
}
int Problem::get_number_of_constraints() {
	return number_of_constraints_;
}
Variable** Problem::create_variables() {
	Variable** variables = new Variable * [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		variables[i] = new Real(lower_bound_[i], upper_bound_[i]);
	}
	return variables;
}
Solution* Problem::create_solution() {
	Solution* new_solution = new FloatSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void Problem::evaluate_solution(Solution* solution) {
}
void Problem::evaluate_constraints(Solution* solution) {
}
bool Problem::evaluate_stop_constraints(Solution* solution) {
	return false;
}
int Problem::get_number_of_bits() {
	int result = 0;
	for (int i = 0; i < number_of_variables_; i++) {
		result += length_[i];
	}
	return result;
}
void Problem::remedy_solution(Solution* solution) {
	if (solution_type_.compare("Float") == 0) {
		for (int i = 0; i < solution->size(); i++) {
			double value = solution->get_value(i);
			if (value < lower_bound_[i]) {
				solution->set_value(i, lower_bound_[i]);
			}
			else if (value > upper_bound_[i]) {
				solution->set_value(i, upper_bound_[i]);
			}
		}
	}
}
void Problem::check_solution(Solution* solution) {
	if (solution_type_.compare("Float") == 0) {
		bool feasibility = true;
		for (int i = 0; i < solution->size(); i++) {
			if (solution->get_value(i) < lower_bound_[i]) {
				std::cout << "Error in solution" << std::endl;
				feasibility = false;
				return;
			}
			else if (solution->get_value(i) > upper_bound_[i]) {
				std::cout << "Error in solution" << std::endl;
				feasibility = false;
				return;
			}
		}
	}
}
std::string Problem::get_name() {
	return problem_name_;
}


FloatProblem::FloatProblem() : Problem() {
	problem_name_ = "FloatProblem";
	solution_type_ = "Float";
}
FloatProblem::~FloatProblem() {
}
Variable** FloatProblem::create_variables() {
	Variable** variables = new Variable * [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		variables[i] = new Real(lower_bound_[i], upper_bound_[i]);
	}
	return variables;
}
Solution* FloatProblem::create_solution() {
	Solution* new_solution = new FloatSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void FloatProblem::remedy_solution(Solution* solution) {
	for (int i = 0; i < solution->size(); i++) {
		double value = solution->get_value(i);
		if (value < lower_bound_[i]) {
			solution->set_value(i, lower_bound_[i]);
		}
		else if (value > upper_bound_[i]) {
			solution->set_value(i, upper_bound_[i]);
		}
	}
}
std::string FloatProblem::get_name() {
	return problem_name_;
}


PermutationProblem::PermutationProblem() : Problem() {
	problem_name_ = "PermutationProblem";
	solution_type_ = "Permutation";
}
PermutationProblem::~PermutationProblem() {
}
Variable** PermutationProblem::create_variables() {
	Variable** variables = new Variable * [number_of_variables_];
	double lower_bound = lower_bound_[0], upper_bound = upper_bound_[0];
	std::vector<int>values;
	for (int i = (int)lower_bound; i <= (int)upper_bound; i++) {
		values.push_back(i);
	}
	std::random_shuffle(values.begin(), values.end());
	for (int i = 0; i < number_of_variables_; i++) {
		Variable* variable = new Int(lower_bound_[0], upper_bound_[0]);
		variable->set_value(values[i]);
		variables[i] = variable;
	}
	values.clear();
	return variables;
}
Solution* PermutationProblem::create_solution() {
	Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
std::string PermutationProblem::get_name() {
	return problem_name_;
}


IntegerProblem::IntegerProblem() : Problem() {
	problem_name_ = "IntegerProblem";
	solution_type_ = "Integer";
}
IntegerProblem::~IntegerProblem() {
}
Variable** IntegerProblem::create_variables() {
	Variable** variables = new Variable * [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		variables[i] = new Int(lower_bound_[i], upper_bound_[i]);
	}
	return variables;
}
Solution* IntegerProblem::create_solution() {
	Solution* new_solution = new IntegerSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void IntegerProblem::remedy_solution(Solution* solution) {
	for (int i = 0; i < solution->size(); i++) {
		double value = solution->get_value(i);
		if (value < lower_bound_[i]) {
			solution->set_value(i, lower_bound_[i]);
		}
		else if (value > upper_bound_[i]) {
			solution->set_value(i, upper_bound_[i]);
		}
	}
}
std::string IntegerProblem::get_name() {
	return problem_name_;
}


BinaryArrayProblem::BinaryArrayProblem() : Problem() {
	problem_name_ = "BinaryArrayProblem";
	solution_type_ = "BinaryArray";
}
BinaryArrayProblem::~BinaryArrayProblem() {
}
Variable** BinaryArrayProblem::create_variables() {
	Variable** variables = new Variable * [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		variables[i] = new BinaryArray(length_[i]);
	}
	return variables;
}
Solution* BinaryArrayProblem::create_solution() {
	Solution* new_solution = new BinaryArraySolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
std::string BinaryArrayProblem::get_name() {
	return problem_name_;
}


RealArrayProblem::RealArrayProblem() : Problem() {
	problem_name_ = "RealArrayProblem";
	solution_type_ = "RealArray";
}
RealArrayProblem::~RealArrayProblem() {
}
Variable** RealArrayProblem::create_variables() {
	Variable** variables = new Variable * [1];
	for (int i = 0; i < 1; i++) {
		variables[i] = new RealArray(number_of_variables_, lower_bound_, upper_bound_);
	}
	return variables;
}
Solution* RealArrayProblem::create_solution() {
	Solution* new_solution = new RealArraySolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
std::string RealArrayProblem::get_name() {
	return problem_name_;
}


BinaryRealArrayProblem::BinaryRealArrayProblem() : Problem() {
	problem_name_ = "BinaryRealArrayProblem";
	solution_type_ = "BinaryRealArray";
}
BinaryRealArrayProblem::~BinaryRealArrayProblem() {
}
Variable** BinaryRealArrayProblem::create_variables() {
	Variable** variables = new Variable * [number_of_variables_];
	for (int j = 0; j < number_of_variables_; j++) {
		if (precision_ == NULL) {
			int* precision = new int[number_of_variables_];
			for (int i = 0; i < number_of_variables_; i++) {
				precision[i] = BinaryRealArray::DEFAULT_PRECISION;
			}
			precision_ = precision;
		}
		variables[j] = new BinaryRealArray(precision_[j], lower_bound_[j], upper_bound_[j]);
	}
	return variables;
}
Solution* BinaryRealArrayProblem::create_solution() {
	Solution* new_solution = new BinaryRealArraySolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
std::string BinaryRealArrayProblem::get_name() {
	return problem_name_;
}