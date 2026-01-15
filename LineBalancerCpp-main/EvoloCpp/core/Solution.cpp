#include "Solution.h"

Solution::Solution() {
	solution_type_ = "Float";
	number_of_objectives_ = 1;
	number_of_variables_ = 1;
	number_of_constraints_ = 0;
	objectives_ = NULL;
	overall_constraint_violation_degree_ = 0.0;
	variables_ = NULL;
	fitness_ = 0.0;
	dominance_ranking_ = 0;
	crowding_distance_ = 0.0;
	modified_crowding_distance_ = 0.0;
	knn_density_ = 0.0;
	distance_to_solution_set_ = std::numeric_limits<double>::max();
	survive_time_ = 0;
}
Solution::Solution(int number_of_objectives) {
	solution_type_ = "Float";
	number_of_objectives_ = number_of_objectives;
	number_of_variables_ = 1;
	number_of_constraints_ = 0;
	objectives_ = new double[number_of_objectives_];
	overall_constraint_violation_degree_ = 0.0;
	variables_ = NULL;
	fitness_ = 0.0;
	dominance_ranking_ = 0;
	crowding_distance_ = 0.0;
	modified_crowding_distance_ = 0.0;
	knn_density_ = 0.0;
	distance_to_solution_set_ = std::numeric_limits<double>::max();
	survive_time_ = 0;
}
Solution::Solution(int number_of_variables, int number_of_objectives, int number_of_constraints) {
	solution_type_ = "Float";
	number_of_variables_ = number_of_variables;
	number_of_objectives_ = number_of_objectives;
	number_of_constraints_ = number_of_constraints;
	objectives_ = new double[number_of_objectives_];
	variables_ = NULL;
	fitness_ = 0.0;
	dominance_ranking_ = 0;
	crowding_distance_ = 0.0;
	modified_crowding_distance_ = 0.0;
	knn_density_ = 0.0;
	distance_to_solution_set_ = std::numeric_limits<double>::max();
	survive_time_ = 0;
}
Solution::~Solution() {
	if (objectives_ != NULL) {
		delete[] objectives_;
		objectives_ = NULL;
	}
	if (variables_ != NULL) {
		for (int i = 0; i < number_of_variables_; i++) {
			delete variables_[i];
			variables_[i] = NULL;
		}
		delete[] variables_;
		variables_ = NULL;
	}
	for (int i = 0; i < (int)sub_solutions.size(); i++) {
		delete sub_solutions[i];
		sub_solutions[i] = NULL;
	}
	sub_solutions.clear();
}
Variable** Solution::copy_variables(Variable** vars) {
	if (solution_type_.compare("Float") == 0) {
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = vars[i]->__copy__();
		}
		return variables;
	}
	else if (solution_type_.compare("Permutation") == 0) {
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = vars[i]->__copy__();
		}
		return variables;
	}
	else if (solution_type_.compare("Integer") == 0) {
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = vars[i]->__copy__();
		}
		return variables;
	}
	else if (solution_type_.compare("BinaryArray") == 0) {
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = vars[i]->__copy__();
		}
		return variables;
	}
	else if (solution_type_.compare("RealArray") == 0) {
		Variable** variables = new Variable * [1];
		variables[0] = vars[0]->__copy__();
		return variables;
	}
	else if (solution_type_.compare("BinaryRealArray") == 0) {
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = vars[i]->__copy__();
		}
		return variables;
	}
	else {
		std::cout << "ERROR GRAVE: solution type " << solution_type_ << " invalid" << std::endl;
		exit(-1);
	}
}
double Solution::get_value(int index) {
	if (solution_type_.compare("Float") == 0) {
		return variables_[index]->get_value();
	}
	else if (solution_type_.compare("Permutation") == 0) {
		return variables_[index]->get_value();
	}
	else if (solution_type_.compare("Integer") == 0) {
		return variables_[index]->get_value();
	}
	else if (solution_type_.compare("RealArray") == 0) {
		return ((RealArray*)(variables_[0]))->array_[index];
	}
	else if (solution_type_.compare("BinaryRealArray") == 0) {
		return variables_[index]->get_value();
	}
	else {
		std::cout << "ERROR GRAVE: solution type " << solution_type_ << " invalid" << std::endl;
		exit(-1);
	}
	return 0.0;
}
void Solution::set_value(int index, double value) {
	if (solution_type_.compare("Float") == 0) {
		variables_[index]->set_value(value);
	}
	else if (solution_type_.compare("Permutation") == 0) {
		variables_[index]->set_value(value);
	}
	else if (solution_type_.compare("Integer") == 0) {
		variables_[index]->set_value(value);
	}
	else if (solution_type_.compare("RealArray") == 0) {
		((RealArray*)(variables_[0]))->array_[index] = value;
	}
	else if (solution_type_.compare("BinaryRealArray") == 0) {
		variables_[index]->set_value(value);
	}
	else {
		std::cout << "ERROR GRAVE: solution type " << solution_type_ << " invalid" << std::endl;
		exit(-1);
	}
}
double Solution::get_lower_bound(int index) {
	if (solution_type_.compare("Float") == 0) {
		return variables_[index]->get_lower_bound();
	}
	else if (solution_type_.compare("Permutation") == 0) {
		return variables_[index]->get_lower_bound();
	}
	else if (solution_type_.compare("Integer") == 0) {
		return variables_[index]->get_lower_bound();
	}
	else if (solution_type_.compare("RealArray") == 0) {
		return ((RealArray*)(variables_[0]))->get_lower_bound(index);
	}
	else if (solution_type_.compare("BinaryRealArray") == 0) {
		return variables_[index]->get_lower_bound();
	}
	else {
		std::cout << "ERROR GRAVE: solution type " << solution_type_ << " invalid" << std::endl;
		exit(-1);
	}
	return 0.0;
}
double Solution::get_upper_bound(int index) {
	if (solution_type_.compare("Float") == 0) {
		return variables_[index]->get_upper_bound();
	}
	else if (solution_type_.compare("Permutation") == 0) {
		return variables_[index]->get_upper_bound();
	}
	else if (solution_type_.compare("Integer") == 0) {
		return variables_[index]->get_upper_bound();
	}
	else if (solution_type_.compare("RealArray") == 0) {
		return ((RealArray*)(variables_[0]))->get_upper_bound(index);
	}
	else if (solution_type_.compare("BinaryRealArray") == 0) {
		return variables_[index]->get_upper_bound();
	}
	else {
		std::cout << "ERROR GRAVE: solution type " << solution_type_ << " invalid" << std::endl;
		exit(-1);
	}
	return 0.0;
}
int Solution::get_number_of_decision_variables() {
	if (solution_type_.compare("Float") == 0) {
		return number_of_variables_;
	}
	else if (solution_type_.compare("Permutation") == 0) {
		return number_of_variables_;
	}
	else if (solution_type_.compare("Integer") == 0) {
		return number_of_variables_;
	}
	else if (solution_type_.compare("RealArray") == 0) {
		return ((RealArray*)(variables_[0]))->get_length();
	}
	else if (solution_type_.compare("BinaryRealArray") == 0) {
		return number_of_variables_;
	}
	else {
		std::cout << "ERROR GRAVE: solution type " << solution_type_ << " invalid" << std::endl;
		exit(-1);
	}
	return 0;
}
int Solution::size() {
	if (solution_type_.compare("Float") == 0) {
		return number_of_variables_;
	}
	else if (solution_type_.compare("Permutation") == 0) {
		return number_of_variables_;
	}
	else if (solution_type_.compare("Integer") == 0) {
		return number_of_variables_;
	}
	else if (solution_type_.compare("RealArray") == 0) {
		return ((RealArray*)(variables_[0]))->get_length();
	}
	else if (solution_type_.compare("BinaryRealArray") == 0) {
		return number_of_variables_;
	}
	else {
		std::cout << "ERROR GRAVE: solution type " << solution_type_ << " invalid" << std::endl;
		exit(-1);
	}
	return 0;
}
void Solution::clear() {
	if (objectives_ != NULL) {
		delete[] objectives_;
		objectives_ = NULL;
	}
	if (variables_ != NULL) {
		for (int i = 0; i < number_of_variables_; i++) {
			delete variables_[i];
			variables_[i] = NULL;
		}
		delete[] variables_;
	}
}
std::string Solution::to_string() {
	std::string aux = "";
	for (int i = 0; i < number_of_variables_; i++) {
		std::ostringstream stringStream;
		stringStream << this->variables_[i]->to_string();
		aux = aux + stringStream.str() + " ";
	}
	aux = aux + " | ";
	for (int i = 0; i < number_of_objectives_; i++) {
		std::ostringstream stringStream;
		stringStream << this->objectives_[i];
		aux = aux + stringStream.str() + " ";
	}
	return aux;
}
Solution* Solution::__copy__() {
	if (variables_ == NULL) {
		Solution* new_solution = new Solution();
		new_solution->solution_type_ = solution_type_;
		new_solution->number_of_objectives_ = number_of_objectives_;
		new_solution->number_of_variables_ = number_of_variables_;
		new_solution->objectives_ = new double[number_of_objectives_];
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = objectives_[i];
		}
		new_solution->number_of_constraints_ = number_of_constraints_;
		new_solution->number_of_violated_constraints_ = number_of_violated_constraints_;
		new_solution->overall_constraint_violation_degree_ = overall_constraint_violation_degree_;
		new_solution->fitness_ = fitness_;
		new_solution->marked_ = marked_;
		new_solution->location_ = location_;
		new_solution->dominance_ranking_ = dominance_ranking_;
		new_solution->crowding_distance_ = crowding_distance_;
		new_solution->modified_crowding_distance_ = modified_crowding_distance_;
		new_solution->knn_density_ = knn_density_;
		new_solution->hv_contribution_ = hv_contribution_;
		new_solution->distance_to_solution_set_ = distance_to_solution_set_;
		new_solution->survive_time_ = survive_time_;
		for (int i = 0; i < (int)sub_solutions.size(); i++) {
			new_solution->sub_solutions.push_back(sub_solutions[i]->__copy__());
		}
		return new_solution;
	}
	else {
		Solution* new_solution = new Solution();
		new_solution->solution_type_ = solution_type_;
		new_solution->number_of_objectives_ = number_of_objectives_;
		new_solution->number_of_variables_ = number_of_variables_;
		new_solution->objectives_ = new double[number_of_objectives_];
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = objectives_[i];
		}
		new_solution->variables_ = copy_variables(variables_);
		new_solution->number_of_constraints_ = number_of_constraints_;
		new_solution->number_of_violated_constraints_ = number_of_violated_constraints_;
		new_solution->overall_constraint_violation_degree_ = overall_constraint_violation_degree_;
		new_solution->fitness_ = fitness_;
		new_solution->marked_ = marked_;
		new_solution->location_ = location_;
		new_solution->dominance_ranking_ = dominance_ranking_;
		new_solution->crowding_distance_ = crowding_distance_;
		new_solution->modified_crowding_distance_ = modified_crowding_distance_;
		new_solution->knn_density_ = knn_density_;
		new_solution->hv_contribution_ = hv_contribution_;
		new_solution->distance_to_solution_set_ = distance_to_solution_set_;
		new_solution->survive_time_ = survive_time_;
		for (int i = 0; i < (int)sub_solutions.size(); i++) {
			new_solution->sub_solutions.push_back(sub_solutions[i]->__copy__());
		}
		return new_solution;
	}
	Solution* new_solution = new Solution();
	new_solution->solution_type_ = solution_type_;
	new_solution->number_of_objectives_ = number_of_objectives_;
	new_solution->number_of_variables_ = number_of_variables_;
	new_solution->objectives_ = new double[number_of_objectives_];
	for (int i = 0; i < number_of_objectives_; i++) {
		new_solution->objectives_[i] = objectives_[i];
	}
	new_solution->variables_ = copy_variables(variables_);
	new_solution->number_of_constraints_ = number_of_constraints_;
	new_solution->number_of_violated_constraints_ = number_of_violated_constraints_;
	new_solution->overall_constraint_violation_degree_ = overall_constraint_violation_degree_;
	new_solution->fitness_ = fitness_;
	new_solution->marked_ = marked_;
	new_solution->location_ = location_;
	new_solution->dominance_ranking_ = dominance_ranking_;
	new_solution->crowding_distance_ = crowding_distance_;
	new_solution->modified_crowding_distance_ = modified_crowding_distance_;
	new_solution->knn_density_ = knn_density_;
	new_solution->hv_contribution_ = hv_contribution_;
	new_solution->distance_to_solution_set_ = distance_to_solution_set_;
	new_solution->survive_time_ = survive_time_;
	for (int i = 0; i < (int)sub_solutions.size(); i++) {
		new_solution->sub_solutions.push_back(sub_solutions[i]->__copy__());
	}
	return new_solution;
}


FloatSolution::FloatSolution() :Solution() {
	solution_type_ = "Float";
}
FloatSolution::FloatSolution(int number_of_objectives) : Solution(number_of_objectives) {
	solution_type_ = "Float";
}
FloatSolution::FloatSolution(int number_of_variables, int number_of_objectives, int number_of_constraints) : Solution(number_of_variables, number_of_objectives, number_of_constraints) {
	solution_type_ = "Float";
}
FloatSolution::~FloatSolution() {
	if (objectives_ != NULL) {
		delete[] objectives_;
		objectives_ = NULL;
	}
	if (variables_ != NULL) {
		for (int i = 0; i < number_of_variables_; i++) {
			delete variables_[i];
			variables_[i] = NULL;
		}
		delete[] variables_;
		variables_ = NULL;
	}
	for (int i = 0; i < (int)sub_solutions.size(); i++) {
		delete sub_solutions[i];
		sub_solutions[i] = NULL;
	}
	sub_solutions.clear();
}
Variable** FloatSolution::copy_variables(Variable** vars) {
	Variable** variables = new Variable * [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		variables[i] = vars[i]->__copy__();
	}
	return variables;
}
double FloatSolution::get_value(int index) {
	return variables_[index]->get_value();
}
void FloatSolution::set_value(int index, double value) {
	variables_[index]->set_value(value);
}
double FloatSolution::get_lower_bound(int index) {
	return variables_[index]->get_lower_bound();
}
double FloatSolution::get_upper_bound(int index) {
	return variables_[index]->get_upper_bound();
}
int FloatSolution::get_number_of_decision_variables() {
	return number_of_variables_;
}
int FloatSolution::size() {
	return number_of_variables_;
}
Solution* FloatSolution::__copy__() {
	FloatSolution* new_solution = new FloatSolution();
	new_solution->solution_type_ = solution_type_;
	new_solution->number_of_objectives_ = number_of_objectives_;
	new_solution->number_of_variables_ = number_of_variables_;
	new_solution->objectives_ = new double[number_of_objectives_];
	for (int i = 0; i < number_of_objectives_; i++) {
		new_solution->objectives_[i] = objectives_[i];
	}
	new_solution->variables_ = copy_variables(variables_);
	new_solution->number_of_constraints_ = number_of_constraints_;
	new_solution->number_of_violated_constraints_ = number_of_violated_constraints_;
	new_solution->overall_constraint_violation_degree_ = overall_constraint_violation_degree_;
	new_solution->fitness_ = fitness_;
	new_solution->marked_ = marked_;
	new_solution->location_ = location_;
	new_solution->dominance_ranking_ = dominance_ranking_;
	new_solution->crowding_distance_ = crowding_distance_;
	new_solution->modified_crowding_distance_ = modified_crowding_distance_;
	new_solution->knn_density_ = knn_density_;
	new_solution->hv_contribution_ = hv_contribution_;
	new_solution->distance_to_solution_set_ = distance_to_solution_set_;
	new_solution->survive_time_ = survive_time_;
	for (int i = 0; i < (int)sub_solutions.size(); i++) {
		new_solution->sub_solutions.push_back(sub_solutions[i]->__copy__());
	}
	return new_solution;
}


PermutationSolution::PermutationSolution() :Solution() {
	solution_type_ = "Permutation";
}
PermutationSolution::PermutationSolution(int number_of_objectives) : Solution(number_of_objectives) {
	solution_type_ = "Permutation";
}
PermutationSolution::PermutationSolution(int number_of_variables, int number_of_objectives, int number_of_constraints) : Solution(number_of_variables, number_of_objectives, number_of_constraints) {
	solution_type_ = "Permutation";
}
PermutationSolution::~PermutationSolution() {
	if (objectives_ != NULL) {
		delete[] objectives_;
		objectives_ = NULL;
	}
	if (variables_ != NULL) {
		for (int i = 0; i < number_of_variables_; i++) {
			delete variables_[i];
			variables_[i] = NULL;
		}
		delete[] variables_;
		variables_ = NULL;
	}
	for (int i = 0; i < (int)sub_solutions.size(); i++) {
		delete sub_solutions[i];
		sub_solutions[i] = NULL;
	}
	sub_solutions.clear();
}
Variable** PermutationSolution::copy_variables(Variable** vars) {
	Variable** variables = new Variable * [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		variables[i] = vars[i]->__copy__();
	}
	return variables;
}
double PermutationSolution::get_value(int index) {
	return variables_[index]->get_value();
}
void PermutationSolution::set_value(int index, double value) {
	variables_[index]->set_value(value);
}
double PermutationSolution::get_lower_bound(int index) {
	return variables_[index]->get_lower_bound();
}
double PermutationSolution::get_upper_bound(int index) {
	return variables_[index]->get_upper_bound();
}
int PermutationSolution::get_number_of_decision_variables() {
	return number_of_variables_;
}
int PermutationSolution::size() {
	return number_of_variables_;
}
Solution* PermutationSolution::__copy__() {
	PermutationSolution* new_solution = new PermutationSolution();
	new_solution->solution_type_ = solution_type_;
	new_solution->number_of_objectives_ = number_of_objectives_;
	new_solution->number_of_variables_ = number_of_variables_;
	new_solution->objectives_ = new double[number_of_objectives_];
	for (int i = 0; i < number_of_objectives_; i++) {
		new_solution->objectives_[i] = objectives_[i];
	}
	new_solution->variables_ = copy_variables(variables_);
	new_solution->number_of_constraints_ = number_of_constraints_;
	new_solution->number_of_violated_constraints_ = number_of_violated_constraints_;
	new_solution->overall_constraint_violation_degree_ = overall_constraint_violation_degree_;
	new_solution->fitness_ = fitness_;
	new_solution->marked_ = marked_;
	new_solution->location_ = location_;
	new_solution->dominance_ranking_ = dominance_ranking_;
	new_solution->crowding_distance_ = crowding_distance_;
	new_solution->modified_crowding_distance_ = modified_crowding_distance_;
	new_solution->knn_density_ = knn_density_;
	new_solution->hv_contribution_ = hv_contribution_;
	new_solution->distance_to_solution_set_ = distance_to_solution_set_;
	new_solution->survive_time_ = survive_time_;
	for (int i = 0; i < (int)sub_solutions.size(); i++) {
		new_solution->sub_solutions.push_back(sub_solutions[i]->__copy__());
	}
	return new_solution;
}


IntegerSolution::IntegerSolution() :Solution() {
	solution_type_ = "Integer";
}
IntegerSolution::IntegerSolution(int number_of_objectives) : Solution(number_of_objectives) {
	solution_type_ = "Integer";
}
IntegerSolution::IntegerSolution(int number_of_variables, int number_of_objectives, int number_of_constraints) : Solution(number_of_variables, number_of_objectives, number_of_constraints) {
	solution_type_ = "Integer";
}
IntegerSolution::~IntegerSolution() {
	if (objectives_ != NULL) {
		delete[] objectives_;
		objectives_ = NULL;
	}
	if (variables_ != NULL) {
		for (int i = 0; i < number_of_variables_; i++) {
			delete variables_[i];
			variables_[i] = NULL;
		}
		delete[] variables_;
		variables_ = NULL;
	}
	for (int i = 0; i < (int)sub_solutions.size(); i++) {
		delete sub_solutions[i];
		sub_solutions[i] = NULL;
	}
	sub_solutions.clear();
}
Variable** IntegerSolution::copy_variables(Variable** vars) {
	Variable** variables = new Variable * [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		variables[i] = vars[i]->__copy__();
	}
	return variables;
}
double IntegerSolution::get_value(int index) {
	return variables_[index]->get_value();
}
void IntegerSolution::set_value(int index, double value) {
	variables_[index]->set_value(value);
}
double IntegerSolution::get_lower_bound(int index) {
	return variables_[index]->get_lower_bound();
}
double IntegerSolution::get_upper_bound(int index) {
	return variables_[index]->get_upper_bound();
}
int IntegerSolution::get_number_of_decision_variables() {
	return number_of_variables_;
}
int IntegerSolution::size() {
	return number_of_variables_;
}
Solution* IntegerSolution::__copy__() {
	IntegerSolution* new_solution = new IntegerSolution();
	new_solution->solution_type_ = solution_type_;
	new_solution->number_of_objectives_ = number_of_objectives_;
	new_solution->number_of_variables_ = number_of_variables_;
	new_solution->objectives_ = new double[number_of_objectives_];
	for (int i = 0; i < number_of_objectives_; i++) {
		new_solution->objectives_[i] = objectives_[i];
	}
	new_solution->variables_ = copy_variables(variables_);
	new_solution->number_of_constraints_ = number_of_constraints_;
	new_solution->number_of_violated_constraints_ = number_of_violated_constraints_;
	new_solution->overall_constraint_violation_degree_ = overall_constraint_violation_degree_;
	new_solution->fitness_ = fitness_;
	new_solution->marked_ = marked_;
	new_solution->location_ = location_;
	new_solution->dominance_ranking_ = dominance_ranking_;
	new_solution->crowding_distance_ = crowding_distance_;
	new_solution->modified_crowding_distance_ = modified_crowding_distance_;
	new_solution->knn_density_ = knn_density_;
	new_solution->hv_contribution_ = hv_contribution_;
	new_solution->distance_to_solution_set_ = distance_to_solution_set_;
	new_solution->survive_time_ = survive_time_;
	for (int i = 0; i < (int)sub_solutions.size(); i++) {
		new_solution->sub_solutions.push_back(sub_solutions[i]->__copy__());
	}
	return new_solution;
}


BinaryArraySolution::BinaryArraySolution() :Solution() {
	solution_type_ = "BinaryArray";
}
BinaryArraySolution::BinaryArraySolution(int number_of_objectives) : Solution(number_of_objectives) {
	solution_type_ = "BinaryArray";
}
BinaryArraySolution::BinaryArraySolution(int number_of_variables, int number_of_objectives, int number_of_constraints) : Solution(number_of_variables, number_of_objectives, number_of_constraints) {
	solution_type_ = "BinaryArray";
}
BinaryArraySolution::~BinaryArraySolution() {
	if (objectives_ != NULL) {
		delete[] objectives_;
		objectives_ = NULL;
	}
	if (variables_ != NULL) {
		for (int i = 0; i < number_of_variables_; i++) {
			delete variables_[i];
			variables_[i] = NULL;
		}
		delete[] variables_;
		variables_ = NULL;
	}
	for (int i = 0; i < (int)sub_solutions.size(); i++) {
		delete sub_solutions[i];
		sub_solutions[i] = NULL;
	}
	sub_solutions.clear();
}
Variable** BinaryArraySolution::copy_variables(Variable** vars) {
	Variable** variables = new Variable * [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		variables[i] = vars[i]->__copy__();
	}
	return variables;
}
double BinaryArraySolution::get_value(int index) {
	return variables_[index]->get_value();
}
void BinaryArraySolution::set_value(int index, double value) {
	variables_[index]->set_value(value);
}
double BinaryArraySolution::get_lower_bound(int index) {
	return 0.0;
}
double BinaryArraySolution::get_upper_bound(int index) {
	return 1.0;
}
int BinaryArraySolution::get_number_of_decision_variables() {
	return number_of_variables_;
}
int BinaryArraySolution::size() {
	return number_of_variables_;
}
Solution* BinaryArraySolution::__copy__() {
	BinaryArraySolution* new_solution = new BinaryArraySolution();
	new_solution->solution_type_ = solution_type_;
	new_solution->number_of_objectives_ = number_of_objectives_;
	new_solution->number_of_variables_ = number_of_variables_;
	new_solution->objectives_ = new double[number_of_objectives_];
	for (int i = 0; i < number_of_objectives_; i++) {
		new_solution->objectives_[i] = objectives_[i];
	}
	new_solution->variables_ = copy_variables(variables_);
	new_solution->number_of_constraints_ = number_of_constraints_;
	new_solution->number_of_violated_constraints_ = number_of_violated_constraints_;
	new_solution->overall_constraint_violation_degree_ = overall_constraint_violation_degree_;
	new_solution->fitness_ = fitness_;
	new_solution->marked_ = marked_;
	new_solution->location_ = location_;
	new_solution->dominance_ranking_ = dominance_ranking_;
	new_solution->crowding_distance_ = crowding_distance_;
	new_solution->modified_crowding_distance_ = modified_crowding_distance_;
	new_solution->knn_density_ = knn_density_;
	new_solution->hv_contribution_ = hv_contribution_;
	new_solution->distance_to_solution_set_ = distance_to_solution_set_;
	new_solution->survive_time_ = survive_time_;
	for (int i = 0; i < (int)sub_solutions.size(); i++) {
		new_solution->sub_solutions.push_back(sub_solutions[i]->__copy__());
	}
	return new_solution;
}


BinaryRealArraySolution::BinaryRealArraySolution() :Solution() {
	solution_type_ = "BinaryRealArray";
}
BinaryRealArraySolution::BinaryRealArraySolution(int number_of_objectives) : Solution(number_of_objectives) {
	solution_type_ = "BinaryRealArray";
}
BinaryRealArraySolution::BinaryRealArraySolution(int number_of_variables, int number_of_objectives, int number_of_constraints) : Solution(number_of_variables, number_of_objectives, number_of_constraints) {
	solution_type_ = "BinaryRealArray";
}
BinaryRealArraySolution::~BinaryRealArraySolution() {
	if (objectives_ != NULL) {
		delete[] objectives_;
		objectives_ = NULL;
	}
	if (variables_ != NULL) {
		for (int i = 0; i < number_of_variables_; i++) {
			delete variables_[i];
			variables_[i] = NULL;
		}
		delete[] variables_;
		variables_ = NULL;
	}
	for (int i = 0; i < (int)sub_solutions.size(); i++) {
		delete sub_solutions[i];
		sub_solutions[i] = NULL;
	}
	sub_solutions.clear();
}
Variable** BinaryRealArraySolution::copy_variables(Variable** vars) {
	Variable** variables = new Variable * [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		variables[i] = vars[i]->__copy__();
	}
	return variables;
}
double BinaryRealArraySolution::get_value(int index) {
	return variables_[index]->get_value();
}
void BinaryRealArraySolution::set_value(int index, double value) {
	variables_[index]->set_value(value);
}
double BinaryRealArraySolution::get_lower_bound(int index) {
	return variables_[index]->get_lower_bound();
}
double BinaryRealArraySolution::get_upper_bound(int index) {
	return variables_[index]->get_upper_bound();
}
int BinaryRealArraySolution::get_number_of_decision_variables() {
	return number_of_variables_;
}
int BinaryRealArraySolution::size() {
	return number_of_variables_;
}
Solution* BinaryRealArraySolution::__copy__() {
	BinaryRealArraySolution* new_solution = new BinaryRealArraySolution();
	new_solution->solution_type_ = solution_type_;
	new_solution->number_of_objectives_ = number_of_objectives_;
	new_solution->number_of_variables_ = number_of_variables_;
	new_solution->objectives_ = new double[number_of_objectives_];
	for (int i = 0; i < number_of_objectives_; i++) {
		new_solution->objectives_[i] = objectives_[i];
	}
	new_solution->variables_ = copy_variables(variables_);
	new_solution->number_of_constraints_ = number_of_constraints_;
	new_solution->number_of_violated_constraints_ = number_of_violated_constraints_;
	new_solution->overall_constraint_violation_degree_ = overall_constraint_violation_degree_;
	new_solution->fitness_ = fitness_;
	new_solution->marked_ = marked_;
	new_solution->location_ = location_;
	new_solution->dominance_ranking_ = dominance_ranking_;
	new_solution->crowding_distance_ = crowding_distance_;
	new_solution->modified_crowding_distance_ = modified_crowding_distance_;
	new_solution->knn_density_ = knn_density_;
	new_solution->hv_contribution_ = hv_contribution_;
	new_solution->distance_to_solution_set_ = distance_to_solution_set_;
	new_solution->survive_time_ = survive_time_;
	for (int i = 0; i < (int)sub_solutions.size(); i++) {
		new_solution->sub_solutions.push_back(sub_solutions[i]->__copy__());
	}
	return new_solution;
}


RealArraySolution::RealArraySolution() :Solution() {
	solution_type_ = "RealArray";
}
RealArraySolution::RealArraySolution(int number_of_objectives) : Solution(number_of_objectives) {
	solution_type_ = "RealArray";
}
RealArraySolution::RealArraySolution(int number_of_variables, int number_of_objectives, int number_of_constraints) : Solution(number_of_variables, number_of_objectives, number_of_constraints) {
	solution_type_ = "RealArray";
}
RealArraySolution::~RealArraySolution() {
	if (objectives_ != NULL) {
		delete[] objectives_;
		objectives_ = NULL;
	}
	if (variables_ != NULL) {
		for (int i = 0; i < number_of_variables_; i++) {
			delete variables_[i];
			variables_[i] = NULL;
		}
		delete[] variables_;
		variables_ = NULL;
	}
	for (int i = 0; i < (int)sub_solutions.size(); i++) {
		delete sub_solutions[i];
		sub_solutions[i] = NULL;
	}
	sub_solutions.clear();
}
Variable** RealArraySolution::copy_variables(Variable** vars) {
	Variable** variables = new Variable * [1];
	variables[0] = vars[0]->__copy__();
	return variables;
}
double RealArraySolution::get_value(int index) {
	return ((RealArray*)(variables_[0]))->array_[index];
}
void RealArraySolution::set_value(int index, double value) {
	((RealArray*)(variables_[0]))->array_[index] = value;
}
double RealArraySolution::get_lower_bound(int index) {
	return ((RealArray*)(variables_[0]))->get_lower_bound(index);
}
double RealArraySolution::get_upper_bound(int index) {
	return ((RealArray*)(variables_[0]))->get_upper_bound(index);
}
int RealArraySolution::get_number_of_decision_variables() {
	return ((RealArray*)(variables_[0]))->get_length();
}
int RealArraySolution::size() {
	return ((RealArray*)(variables_[0]))->get_length();
}
Solution* RealArraySolution::__copy__() {
	RealArraySolution* new_solution = new RealArraySolution();
	new_solution->solution_type_ = solution_type_;
	new_solution->number_of_objectives_ = number_of_objectives_;
	new_solution->number_of_variables_ = number_of_variables_;
	new_solution->objectives_ = new double[number_of_objectives_];
	for (int i = 0; i < number_of_objectives_; i++) {
		new_solution->objectives_[i] = objectives_[i];
	}
	new_solution->variables_ = copy_variables(variables_);
	new_solution->number_of_constraints_ = number_of_constraints_;
	new_solution->number_of_violated_constraints_ = number_of_violated_constraints_;
	new_solution->overall_constraint_violation_degree_ = overall_constraint_violation_degree_;
	new_solution->fitness_ = fitness_;
	new_solution->marked_ = marked_;
	new_solution->location_ = location_;
	new_solution->dominance_ranking_ = dominance_ranking_;
	new_solution->crowding_distance_ = crowding_distance_;
	new_solution->modified_crowding_distance_ = modified_crowding_distance_;
	new_solution->knn_density_ = knn_density_;
	new_solution->hv_contribution_ = hv_contribution_;
	new_solution->distance_to_solution_set_ = distance_to_solution_set_;
	new_solution->survive_time_ = survive_time_;
	for (int i = 0; i < (int)sub_solutions.size(); i++) {
		new_solution->sub_solutions.push_back(sub_solutions[i]->__copy__());
	}
	return new_solution;
}


CompositeSolution::CompositeSolution() :Solution() {
	solution_type_ = "Composite";
}
CompositeSolution::CompositeSolution(int number_of_objectives) : Solution(number_of_objectives) {
	solution_type_ = "Composite";
}
CompositeSolution::CompositeSolution(std::vector<Solution*>solutions) : Solution((int)solutions.size(), solutions[0]->number_of_objectives_, solutions[0]->number_of_constraints_) {
	solution_type_ = "Composite";
	sub_solutions = solutions;
}
CompositeSolution::~CompositeSolution() {
	if (objectives_ != NULL) {
		delete[] objectives_;
		objectives_ = NULL;
	}
	if (variables_ != NULL) {
		for (int i = 0; i < number_of_variables_; i++) {
			delete variables_[i];
			variables_[i] = NULL;
		}
		delete[] variables_;
		variables_ = NULL;
	}
	for (int i = 0; i < sub_solutions.size(); i++) {
		delete sub_solutions[i];
		sub_solutions[i] = NULL;
	}
	sub_solutions.clear();
}
int CompositeSolution::get_number_of_decision_variables() {
	return (int)sub_solutions.size();
}
int CompositeSolution::size() {
	return (int)sub_solutions.size();
}
std::string CompositeSolution::to_string() {
	std::string aux = "";
	for (int i = 0; i < number_of_variables_; i++) {
		std::ostringstream stringStream;
		stringStream << this->sub_solutions[0]->variables_[i]->to_string();
		aux = aux + stringStream.str() + " ";
	}
	aux = aux + " | ";
	for (int i = 0; i < number_of_objectives_; i++) {
		std::ostringstream stringStream;
		stringStream << this->objectives_[i];
		aux = aux + stringStream.str() + " ";
	}
	return aux;
}
Solution* CompositeSolution::__copy__() {
	std::vector<Solution*>new_sub_solutions;
	for (int i = 0; i < sub_solutions.size(); i++) {
		new_sub_solutions.push_back(sub_solutions[i]->__copy__());
	}
	CompositeSolution* new_solution = new CompositeSolution(new_sub_solutions);
	new_solution->solution_type_ = solution_type_;
	new_solution->number_of_objectives_ = number_of_objectives_;
	new_solution->number_of_variables_ = number_of_variables_;
	//new_solution->objectives_ = new double[number_of_objectives_];
	for (int i = 0; i < number_of_objectives_; i++) {
		new_solution->objectives_[i] = objectives_[i];
	}
	new_solution->variables_ = NULL;
	new_solution->number_of_constraints_ = number_of_constraints_;
	new_solution->number_of_violated_constraints_ = number_of_violated_constraints_;
	new_solution->overall_constraint_violation_degree_ = overall_constraint_violation_degree_;
	new_solution->fitness_ = fitness_;
	new_solution->marked_ = marked_;
	new_solution->location_ = location_;
	new_solution->dominance_ranking_ = dominance_ranking_;
	new_solution->crowding_distance_ = crowding_distance_;
	new_solution->modified_crowding_distance_ = modified_crowding_distance_;
	new_solution->knn_density_ = knn_density_;
	new_solution->hv_contribution_ = hv_contribution_;
	new_solution->distance_to_solution_set_ = distance_to_solution_set_;
	new_solution->survive_time_ = survive_time_;
	return new_solution;
}